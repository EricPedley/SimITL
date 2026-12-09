/*
 * simitl-wing: headless runner/test harness for the tailsitter wing SITL.
 *
 * Modes:
 *   simitl-wing idle --wing <as_built.json> [--eeprom name.bin] [--dur 12]
 *     Runs the closed-loop sim with a scripted RC schedule and prints a CSV
 *     of motor outputs, servo outputs, elevon deflections, attitude and
 *     rates.  Used for the M1 mixer-sign verification and sanity flights.
 *
 *   simitl-wing flight --wing <as_built.json> --eeprom E --plan plan.csv [wind]
 *     A whole flight from the ground: the pilot model flies the plan's targets in
 *     TAILSITTER ANGLE and flips the RNN switch (see runFlight).
 *
 *   simitl-wing forces --wing <as_built.json> --grid <grid.csv> --out <out.csv>
 *     Evaluates the aerodynamic force/moment model on a grid of states for
 *     the C++ <-> Python equivalence test.  No Betaflight, no eeprom.
 *
 *     grid.csv columns:
 *       u,v,w,p,q,r,dl,dr,Tl,Tr
 *     body-axis velocity (u fwd, v right, w down) and rates (rad/s) in the
 *     aerospace frame, elevon deflections in deg (positive TE down),
 *     motor thrusts in N.  Output: Fx,Fy,Fz,Mx,My,Mz in the same frame.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <cstdio>
#include <cstring>
#include <csignal>
#include <chrono>
#include <fstream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include <fmt/format.h>

#include "simitl.h"
#include "sim/tailsitter.h"
#include "sim/state.h"
#include "util/vector_math.h"
#include "wingcfg.h"

using namespace SimITL;

static volatile bool running = true;
static void onSigint(int) { running = false; }

// sim body (x=port, y=dorsal, z=nose) -> aero (x fwd, y right, z down)
// basis that makes the aero frame coincide with the world frame:
// basisA = basis * M^T = I  ->  basis = M
static const mat3 M_SIM_TO_AERO = {
  vec3{ 0.0f, 0.0f, 1.0f},
  vec3{-1.0f, 0.0f, 0.0f},
  vec3{ 0.0f,-1.0f, 0.0f},
};

// ---------------------------------------------------------------------------

static int runForces(const std::string& wingPath, const std::string& gridPath,
                     const std::string& outPath) {
  StateInit si{};
  loadWingConfigInto(wingPath, si);

  SimState ss{};
  TailsitterPhysics tp;
  tp.setSimState(&ss);
  tp.initState(si);   // builds strips, inertia; needs no Betaflight

  std::ifstream in(gridPath);
  if (!in.is_open()) {
    fmt::print(stderr, "cannot open grid file {}\n", gridPath);
    return 1;
  }
  std::ofstream out(outPath);
  out << "u,v,w,p,q,r,dl,dr,Tl,Tr,Fx,Fy,Fz,Mx,My,Mz\n";
  out.precision(10);

  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::replace(line.begin(), line.end(), ',', ' ');
    std::istringstream ls(line);
    double u, v, w, p, q, r, dl, dr, Tl, Tr;
    if (!(ls >> u >> v >> w >> p >> q >> r >> dl >> dr >> Tl >> Tr))
      continue;

    vec3 velWorld{(float)u, (float)v, (float)w};
    vec3 omWorld{(float)p, (float)q, (float)r};
    float thrust[2] = {(float)Tr, (float)Tl};   // thrustN[] is {right,left}

    vec3 F, M;
    tp.computeForces(velWorld, omWorld, M_SIM_TO_AERO,
                     (float)dl, (float)dr, thrust, F, M);

    // add the thrust force + moment arms, same as updatePhysics, so the
    // emitted F/M is the total like the python reference produces
    const auto& tsc = ss.stateInit.tailsitter;
    const float motorXAero = tsc.cgX - tsc.motorXAft;
    const vec3 arm[2] = {
      {motorXAero,  tsc.motorY, tsc.motorZ + tsc.cgZ},
      {motorXAero, -tsc.motorY, tsc.motorZ + tsc.cgZ},
    };
    for (int i = 0; i < 2; i++){
      const vec3 fT{thrust[i], 0.0f, 0.0f};
      F = F + fT;
      M = M + cross(arm[i], fT);
    }
    out << u << ',' << v << ',' << w << ',' << p << ',' << q << ',' << r
        << ',' << dl << ',' << dr << ',' << Tl << ',' << Tr
        << ',' << F[0] << ',' << F[1] << ',' << F[2]
        << ',' << M[0] << ',' << M[1] << ',' << M[2] << '\n';
  }
  fmt::print("wrote {}\n", outPath);
  return 0;
}

// ---------------------------------------------------------------------------

// Scripted RC schedule for mixer-sign verification and sanity flight:
//   t < 5.5    disarmed, sticks centred, throttle low (boot grace + cal)
//   5.5-6.5    arm (AUX1 high), throttle still low
//   6.5+       throttle 0.35
//   7.5-8.5    + roll pulse
//   9.0-10.0   + pitch pulse
//   10.5-11.5  + yaw pulse
// The arm switch must be low through boot grace or BF latches
// ARMING_DISABLED_ARM_SWITCH until it toggles low again.
// gThrottle / gPulses let CLI flags retune the schedule for hover-hold
// runs without editing code.
static float gThrottle = 0.35f;
static bool  gPulses = true;
static bool  gProbe = false;
static float gHoldUntil = -1.0f;   // freeze pose until t > this (clean start)
static float gAux2 = 0.0f;         // --aux2: AUX2 (ch6), e.g. 1 = ANGLE mode
static vec3  gKick{0.0f, 0.0f, 0.0f};   // --kick: world rate (rad/s) at release
static bool  gArm = true;
static bool  gLevel = false;       // --level: start in level flight, nose +x
static float gVel = 0.0f;          // --vel: airspeed (m/s) along the nose at release
// --start r00,r01,...,r22,vx,vy,vz,wx,wy,wz,height: replay from a logged
// flight state (body->world rows, world velocity and rates, height)
static std::vector<float> gStart;
static float gThr2 = -2.0f;        // --thr2/--thr2-at: throttle step for speed changes
static float gThr2At = 1e9f;
static int   gLogMs = 25;          // --logms: replay log interval, ms (25 = 40 Hz)          // --noarm: never raise AUX1 (Betaflight
                                   // refuses CLI/MSP config while armed)

static void scheduleRc(float t, StateInput& in) {
  for (int i = 0; i < 4; i++) in.rcData[i] = 0.0f;
  in.rcData[4] = 0.0f;   // aux1
  in.rcData[5] = gAux2;
  in.rcData[6] = 0.0f;
  in.rcData[7] = 0.0f;
  in.rcData[2] = -1.0f;  // throttle low

  if (t >= 5.5f && gArm) in.rcData[4] = 1.0f;   // arm
  if (t >= 6.5f) in.rcData[2] = gThrottle;   // some throttle
  if (t >= gThr2At && gThr2 >= -1.0f) in.rcData[2] = gThr2;
  if (gProbe) {
    // distinctive per-channel values to map the FC channel order
    // ch0=+0.9, ch1=-0.7, ch2=-0.9, ch3=+0.5, ch4=+0.2, ch5=-0.3
    static const float probe[8] = {0.9f, -0.7f, -0.9f, 0.5f, 0.2f, -0.3f, 0.0f, 0.0f};
    for (int i = 0; i < 8; i++) in.rcData[i] = probe[i];
  }
  if (!gPulses) return;
  if (t >= 7.5f && t < 8.5f) in.rcData[0] = 0.5f;   // roll
  if (t >= 9.0f && t < 10.0f) in.rcData[1] = 0.5f;  // pitch
  if (t >= 10.5f && t < 11.5f) in.rcData[3] = 0.5f; // yaw
}

// --frozen: do not integrate; the vehicle hangs at a fixed pose so the BF
// mixer/PID response to sticks and injected rates can be read directly
// without dynamic coupling.  --inj x,y,z injects a constant world-frame
// angular velocity to check rate-loop signs.
static int runIdle(const std::string& wingPath, const std::string& eeprom,
                   float duration, bool verbose, bool frozen,
                   const vec3& injOmega) {
  StateInit si{};
  loadWingConfigInto(wingPath, si);
  if (!eeprom.empty()) {
    std::fill(si.eepromName, si.eepromName + 512, 0);
    memcpy(si.eepromName, eeprom.c_str(), std::min(eeprom.size(), (size_t)511));
    si.eepromName[511] = '\0';
  }

  StateInput in{};
  in.delta = 0.001f;         // 1 ms host-side steps
  in.openLoop = 0;
  in.vbat = 4.2f;
  // Start nose-up (hover pose). mat3 columns are the sim body axes in world
  // coords; sim body is x=port, y=dorsal, z=nose. Put nose up:
  //   col0 (port)   = +x east
  //   col1 (dorsal) = -z       (port x dorsal = nose holds: x0 x (0,0,-1) = +y)
  //   col2 (nose)   = +y up
  // rows of the stored matrix:
  in.rotation[0] = { 1.0f, 0.0f, 0.0f};
  in.rotation[1] = { 0.0f, 0.0f, 1.0f};
  in.rotation[2] = { 0.0f,-1.0f, 0.0f};
  if (gLevel) {   // level flight: nose +x, top up, port -z
    in.rotation[0] = { 0.0f, 0.0f, 1.0f};
    in.rotation[1] = { 0.0f, 1.0f, 0.0f};
    in.rotation[2] = {-1.0f, 0.0f, 0.0f};
    in.position.y = 50.0f;
  }
  in.position = {0.0f, 2.0f, 0.0f};       // 2 m up

  simitl_init(si);

  fmt::print("t,rcR,rcP,rcT,rcY,armed,disFlags,m0,m1,sv0,sv1,sv2,sv3,"
             "elevL,elevR,wx,wy,wz,vx,vy,vz,batt\n");

  const float dt = in.delta;
  float t = 0.0f;
  while (running && t < duration) {
    scheduleRc(t, in);
    const bool holding = frozen || (gHoldUntil >= 0.0f && t < gHoldUntil);
    const bool wasHolding = !frozen && gHoldUntil >= 0.0f && t - dt < gHoldUntil
                            && !holding;
    if (holding) {
      // inject only after boot/cal/arm so gyro calibration sees zero rate
      const bool inj = frozen && (t > 6.5f);
      in.angularVelocity = {inj ? injOmega[0] : 0.0f,
                            inj ? injOmega[1] : 0.0f,
                            inj ? injOmega[2] : 0.0f};
      in.linearVelocity = {0.0f, 0.0f, 0.0f};
    }
    simitl_update(in);
    const StateOutput& o = simitl_get_state();

    if (holding) {
      // keep pose; gyro injection stays
    } else if (wasHolding) {
      // first free step: start from the pose with the --kick disturbance
      in.angularVelocity = {gKick[0], gKick[1], gKick[2]};
      // launch speed along the nose (sim body z = column 2 of the rows)
      in.linearVelocity = {in.rotation[0].z * gVel, in.rotation[1].z * gVel,
                           in.rotation[2].z * gVel};
    } else {
      // feed back orientation + velocities, integrate position host-side
      const quat q{o.orientation.x, o.orientation.y,
                   o.orientation.z, o.orientation.w};
      const mat3 rot = quat_to_mat3(q);
      copy(in.rotation, rot);
      in.angularVelocity = o.angularVelocity;
      in.linearVelocity  = o.linearVelocity;
      in.position.x += o.linearVelocity.x * dt;
      in.position.y += o.linearVelocity.y * dt;
      in.position.z += o.linearVelocity.z * dt;
    }

    if (verbose || (((int)(t * 1000.0f)) % 50) == 0) {
      fmt::print("{:.3f},{:.2f},{:.2f},{:.2f},{:.2f},{},0x{:08x},"
                 "{:.3f},{:.3f},{:.0f},{:.0f},{:.0f},{:.0f},{:.2f},{:.2f},"
                 "{:.2f},{:.2f},{:.2f},{:.3f},{:.3f},{:.3f},{:.2f},"
                 "{:.1f},{:.1f},{:.1f},{:.1f},{:.1f},{:.1f},"
                 "{:.0f},{:.0f},{:.0f},{:.0f},{:.0f},{:.0f},{:.0f},"
                 "{:.0f},{:.0f},{:.0f},{:.0f},"
                 "{:.0f},{:.0f},{:.0f},{:.0f},"
                 "{:.3f},{:.1f}\n",
                 t,
                 in.rcData[0], in.rcData[1], in.rcData[2], in.rcData[3],
                 (int)o.armed, (uint32_t)o.armingDisableFlags,
                 o.motorOutput[0], o.motorOutput[1],
                 o.servoOutput[0], o.servoOutput[1],
                 o.servoOutput[2], o.servoOutput[3],
                 o.elevonDeg[0], o.elevonDeg[1],
                 o.angularVelocity.x, o.angularVelocity.y, o.angularVelocity.z,
                 o.linearVelocity.x, o.linearVelocity.y, o.linearVelocity.z,
                 o.batteryVoltage,
                 o.fcGyro[0], o.fcGyro[1], o.fcGyro[2],
                 o.fcPidSum[0], o.fcPidSum[1], o.fcPidSum[2],
                 o.fcRcCommand[0], o.fcRcCommand[1],
                 o.fcRcCommand[2], o.fcRcCommand[3],
                 o.fcAttitude[0], o.fcAttitude[1], o.fcAttitude[2],
                 o.fcRcData[0], o.fcRcData[1],
                 o.fcRcData[2], o.fcRcData[3],
                 o.fcRcData[4], o.fcRcData[5],
                 o.fcRcData[6], o.fcRcData[7],
                 // height, and the nose's tilt from vertical (deg): sim body
                 // z (nose) in world is column 2 of the row-stored rotation
                 in.position.y,
                 std::acos(std::clamp(in.rotation[1].z, -1.0f, 1.0f)) * 57.2958f);
    }
    t += dt;
  }

  simitl_stop();
  return 0;
}

// --replay <file>: fly the sim on a recorded stick timeline.
// CSV rows: t_seconds,rc0,rc1,...,rc7 with rc in -1..1 in the sim channel
// order (0=roll 1=pitch 2=throttle 3=yaw 4=arm ...).  Replay starts after
// the FC boot grace: sim t=0..5.5 arms like the scripted schedule, then
// sticks come from the file at (t - 5.5) seconds.
static int runReplay(const std::string& wingPath, const std::string& eeprom,
                     const std::string& sticksPath) {
  StateInit si{};
  loadWingConfigInto(wingPath, si);
  if (!eeprom.empty()) {
    std::fill(si.eepromName, si.eepromName + 512, 0);
    memcpy(si.eepromName, eeprom.c_str(), std::min(eeprom.size(), (size_t)511));
    si.eepromName[511] = '\0';
  }

  std::vector<std::array<float, 9>> rows;   // t + rc0..7
  {
    std::ifstream in(sticksPath);
    if (!in.is_open()) {
      fmt::print(stderr, "cannot open sticks file {}\n", sticksPath);
      return 1;
    }
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#' || !isdigit((unsigned char)line[0]))
        continue;
      std::replace(line.begin(), line.end(), ',', ' ');
      std::istringstream ls(line);
      std::array<float, 9> r{};
      if (!(ls >> r[0] >> r[1] >> r[2] >> r[3] >> r[4])) continue;
      for (int i = 5; i < 9; i++) if (!(ls >> r[i])) r[i] = 0.0f;
      rows.push_back(r);
    }
  }
  if (rows.empty()) { fmt::print(stderr, "empty sticks file\n"); return 1; }

  StateInput in{};
  in.delta = 0.001f;
  in.vbat = 4.2f;
  // level cruise start high up, 12 m/s along +x
  in.rotation[0] = { 0.0f, 0.0f, 1.0f};
  in.rotation[1] = { 0.0f, 1.0f, 0.0f};
  in.rotation[2] = {-1.0f, 0.0f, 0.0f};
  in.position = {0.0f, 200.0f, 0.0f};
  const float v0 = (gVel > 0.0f) ? gVel : 12.0f;   // --vel overrides
  in.linearVelocity = {v0, 0.0f, 0.0f};
  Vec3F startVel{v0, 0.0f, 0.0f}, startOmega{0.0f, 0.0f, 0.0f};
  if (!gStart.empty()) {
    const auto& g = gStart;
    for (int i = 0; i < 3; i++) in.rotation[i] = {g[3 * i], g[3 * i + 1], g[3 * i + 2]};
    startVel = {g[9], g[10], g[11]};
    startOmega = {g[12], g[13], g[14]};
    in.position = {0.0f, g[15], 0.0f};
    in.linearVelocity = startVel;
  }

  simitl_init(si);

  fmt::print("t,armed,m0,m1,sv0,sv1,elevL,elevR,wx,wy,wz,vx,vy,vz,posx,posy,posz,"
             "gyro0,gyro1,gyro2,pid0,pid1,pid2,rcCmd0,rcCmd1,rcCmd2,rcCmd3,"
             "r00,r01,r02,r10,r11,r12,r20,r21,r22,rpm0,rpm1,"
             "dbg0,dbg1,dbg2,dbg3,dbg4,dbg5,dbg6,dbg7,tpaSpeed\n");

  const float dt = in.delta;
  float t = 0.0f;
  bool wasArmed = false;
  const float dur = rows.back()[0] + 6.0f;
  long step = 0;
  while (running && t < dur) {
    for (int i = 0; i < 8; i++) in.rcData[i] = 0.0f;
    in.rcData[2] = -1.0f;
    if (t >= 5.5f) {
      // stick time = sim time - boot grace; linear interpolate rows
      const float st = t - 5.5f;
      size_t lo = 0;
      while (lo + 1 < rows.size() && rows[lo + 1][0] < st) lo++;
      size_t hi = std::min(lo + 1, rows.size() - 1);
      const float span = rows[hi][0] - rows[lo][0];
      const float w = (span > 1e-6f)
                      ? (st - rows[lo][0]) / span : 1.0f;
      for (int i = 0; i < 8; i++)
        in.rcData[i] = rows[lo][i + 1] + (rows[hi][i + 1] - rows[lo][i + 1])
                       * std::min(std::max(w, 0.0f), 1.0f);
      in.rcData[4] = 1.0f;   // armed for the whole replay
      if (!wasArmed) in.rcData[2] = -1.0f;  // BF only arms at throttle-low
    }
    // hold the pose through boot so gyro calibration sees a still airframe
    // (and on through --hold, e.g. until the motors have spooled for a hover)
    const float release = std::max(5.5f, gHoldUntil);
    if (t < release) {
      in.angularVelocity = {0.0f, 0.0f, 0.0f};
      in.linearVelocity = {0.0f, 0.0f, 0.0f};
    }
    simitl_update(in);
    const StateOutput& o = simitl_get_state();
    if (o.armed) wasArmed = true;

    const quat q{o.orientation.x, o.orientation.y,
                 o.orientation.z, o.orientation.w};
    const mat3 rot = quat_to_mat3(q);
    copy(in.rotation, rot);
    in.angularVelocity = o.angularVelocity;
    in.linearVelocity  = o.linearVelocity;
    if (t >= release) {
      in.position.x += o.linearVelocity.x * dt;
      in.position.y += o.linearVelocity.y * dt;
      in.position.z += o.linearVelocity.z * dt;
    } else {
      // release into cruise speed (or the --start state) when boot ends
      in.linearVelocity = startVel;
      in.angularVelocity = startOmega;
    }

    if (step++ % gLogMs == 0) {   // every gLogMs steps (1 ms each)
      fmt::print("{:.3f},{},{:.3f},{:.3f},{:.0f},{:.0f},{:.2f},{:.2f},"
                 "{:.3f},{:.3f},{:.3f},{:.2f},{:.2f},{:.2f},"
                 "{:.2f},{:.2f},{:.2f},"
                 "{:.4f},{:.4f},{:.4f},{:.3f},{:.3f},{:.3f},"
                 "{:.0f},{:.0f},{:.0f},{:.0f},"
                 "{:.4f},{:.4f},{:.4f},{:.4f},{:.4f},{:.4f},{:.4f},{:.4f},{:.4f},"
                 "{:.0f},{:.0f},{:.0f},{:.0f},{:.0f},{:.0f},{:.0f},{:.0f},{:.0f},{:.0f},{:.2f}\n",
                 t, (int)o.armed, o.motorOutput[0], o.motorOutput[1],
                 o.servoOutput[0], o.servoOutput[1],
                 o.elevonDeg[0], o.elevonDeg[1],
                 o.angularVelocity.x, o.angularVelocity.y,
                 o.angularVelocity.z,
                 o.linearVelocity.x, o.linearVelocity.y, o.linearVelocity.z,
                 in.position.x, in.position.y, in.position.z,
                 o.fcGyro[0], o.fcGyro[1], o.fcGyro[2],
                 o.fcPidSum[0], o.fcPidSum[1], o.fcPidSum[2],
                 o.fcRcCommand[0], o.fcRcCommand[1],
                 o.fcRcCommand[2], o.fcRcCommand[3],
                 // body->world rows, then per-side rpm
                 in.rotation[0].x, in.rotation[0].y, in.rotation[0].z,
                 in.rotation[1].x, in.rotation[1].y, in.rotation[1].z,
                 in.rotation[2].x, in.rotation[2].y, in.rotation[2].z,
                 o.motorRpm[0], o.motorRpm[1],
                 o.fcDebug[0], o.fcDebug[1], o.fcDebug[2], o.fcDebug[3],
                 o.fcDebug[4], o.fcDebug[5], o.fcDebug[6], o.fcDebug[7],
                 o.fcTpaSpeed);
    }
    t += dt;
  }
  simitl_stop();
  return 0;
}

// ---------------------------------------------------------------------------
// flight: a whole flight from the ground, as the real one goes -- power-up on the
// ground (sitting on the tail, nose up), the pilot arms, takes off and flies in
// TAILSITTER ANGLE, flips the RNN switch (AUX3), and takes over again when it goes
// off or the policy hands back.  Dryden wind (the training env's, wind.h) at the
// airframe's height above the ground.
//
//   simitl-wing flight --wing W --eeprom E --plan plan.csv [--w20 m/s --wind-dir deg
//       --gust-vref m/s --wind-h0 m --seed n --yaw0 deg --logms ms --hand TILT,T --realtime]
// --hand: hand-held 1.5 m up at up to TILT deg from nose-up (wobbling), thrown at plan time T.
// --realtime: paced to the wall clock, for a ground station on a UART's websocket (RC_SOURCE=
// mavlink: the sticks from it too, as ELRS MAVLink mode's RX delivers them).
//
// plan.csv rows "t,x,y,z,rnn" (t from arming, s): the pilot's target position
// (world, y up, the takeoff spot at the origin) and the RNN switch, each held until
// the next row.  The pilot: a human-paced position loop (150 ms reaction, a few
// m/s^2) on the true state, tilt sticks along the airframe's belly and right wing,
// throttle about the hover.

struct Dryden {
  // MIL-F-8785C low-altitude: W20 the wind 20 ft up from direction (c, s) in the
  // world x-z plane; unit u (first order) and v, w (second order) gusts with time
  // constants at height h0, scaled at the current height (ocean/tailsitter wind.h)
  float w20 = 0.0f, c = 1.0f, s = 0.0f, T[3] = {1, 1, 1}, dry[4] = {0, 0, 0, 0}, g[3] = {0, 0, 0};
  std::mt19937 rng;
  std::normal_distribution<float> nd{0.0f, 1.0f};
  static constexpr float FT = 0.3048f, Z0 = 0.15f * 0.3048f;
  static void at(float w20, float h, float& W, float& su, float& sw) {
    h = std::max(h, 3.0f);
    const float hf = h / FT;
    W = w20 * std::log(h / Z0) / std::log(20.0f * FT / Z0);
    sw = 0.1f * w20;
    su = sw / std::pow(0.177f + 0.000823f * hf, 0.4f);
  }
  void init(float w20_, float dirDeg, float vref, float h0, unsigned seed) {
    w20 = w20_;
    c = std::cos(dirDeg * float(M_PI) / 180.0f); s = std::sin(dirDeg * float(M_PI) / 180.0f);
    rng.seed(seed);
    const float h = std::max(h0, 3.0f), hf = h / FT;
    float W, su, sw;
    at(w20, h, W, su, sw);
    const float V = std::max(W, vref);
    const float Lu = h / std::pow(0.177f + 0.000823f * hf, 1.2f);
    T[0] = T[1] = Lu / V;
    T[2] = h / V;
    for (int k = 0; k < 2; k++) {
      dry[2 * k] = nd(rng);
      dry[2 * k + 1] = 0.5f * dry[2 * k] + 0.8660254f * 0.5773503f * nd(rng);
    }
    g[0] = nd(rng);
  }
  void step(float dt) {
    const float au = std::exp(-dt / T[0]);
    g[0] = au * g[0] + std::sqrt(1.0f - au * au) * nd(rng);
    for (int k = 0; k < 2; k++) {
      const float a = std::exp(-dt / T[1 + k]);
      float* y = dry + 2 * k;
      y[1] += (1.0f - a) * (y[0] - y[1]);
      y[0] = a * y[0] + std::sqrt(1.0f - a * a) * nd(rng);
      g[1 + k] = (1.7320508f * y[0] + (1.0f - 1.7320508f) * y[1]) * 0.70710678f;
    }
  }
  Vec3F world(float h) const {
    float W, su, sw;
    at(w20, h, W, su, sw);
    const float u = W + su * g[0], v = su * g[1];
    return Vec3F{c * u - s * v, sw * g[2], s * u + c * v};
  }
};

static float gW20 = 0.0f, gWindDir = 0.0f, gGustVref = 8.0f, gWindH0 = 10.0f, gYaw0 = 0.0f;
static unsigned gSeed = 1;
static float gRollSign = 1.0f;
static float gHandTilt = -1.0f, gHandLaunch = 0.0f;
static bool gRealtime = false;   // --realtime: paced to the wall clock (a ground station on a SITL UART)   // --hand TILT,T: hand-held, thrown at plan time T   // --roll-sign: the roll stick's sense about the nose in TAILSITTER ANGLE
static std::string gPlanPath;

static int runFlight(const std::string& wingPath, const std::string& eeprom) {
  StateInit si{};
  loadWingConfigInto(wingPath, si);
  if (!eeprom.empty()) {
    std::fill(si.eepromName, si.eepromName + 512, 0);
    memcpy(si.eepromName, eeprom.c_str(), std::min(eeprom.size(), (size_t)511));
    si.eepromName[511] = '\0';
  }
  std::vector<std::array<float, 5>> plan;   // t, x, y, z, rnn
  {
    std::ifstream in(gPlanPath);
    if (!in.is_open()) { fmt::print(stderr, "cannot open plan {}\n", gPlanPath); return 1; }
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || !(isdigit((unsigned char)line[0]) || line[0] == '-')) continue;
      std::replace(line.begin(), line.end(), ',', ' ');
      std::istringstream ls(line);
      std::array<float, 5> r{};
      if (ls >> r[0] >> r[1] >> r[2] >> r[3] >> r[4]) plan.push_back(r);
    }
  }
  if (plan.empty()) { fmt::print(stderr, "empty plan\n"); return 1; }

  StateInput in{};
  in.delta = 0.001f;
  in.vbat = 4.2f;
  // on the ground, nose up (sim z = +y), heading yaw0 about the vertical: port along
  // (cos, 0, -sin) yaw0, dorsal along (-sin, 0, -cos) yaw0
  const float cy = std::cos(gYaw0 * float(M_PI) / 180.0f), sy = std::sin(gYaw0 * float(M_PI) / 180.0f);
  in.rotation[0] = { cy, -sy, 0.0f};
  in.rotation[1] = { 0.0f, 0.0f, 1.0f};
  in.rotation[2] = {-sy, -cy, 0.0f};
  in.position = {0.0f, 0.0f, 0.0f};
  const bool hand = gHandTilt >= 0.0f;
  std::mt19937 handRng(gSeed * 7919u + 13u);
  std::normal_distribution<float> handN(0.0f, 1.0f);
  if (hand) {
    // held 1.5 m up, tilted up to gHandTilt deg from nose-up about a random horizontal axis
    std::uniform_real_distribution<float> u01(0.0f, 1.0f);
    const float tilt = gHandTilt * float(M_PI) / 180.0f * u01(handRng), ax = 2.0f * float(M_PI) * u01(handRng);
    const vec3 k{std::cos(ax), 0.0f, std::sin(ax)};
    mat3 R0;
    copy(R0, in.rotation);
    // Rodrigues about world axis k: R = Rk R0
    const float c = std::cos(tilt), s_ = std::sin(tilt);
    mat3 Rk;
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        Rk[i][j] = (i == j ? c : 0.0f) + (1.0f - c) * k[i] * k[j];
    Rk[0][1] += -s_ * k[2]; Rk[0][2] += s_ * k[1];
    Rk[1][0] += s_ * k[2];  Rk[1][2] += -s_ * k[0];
    Rk[2][0] += -s_ * k[1]; Rk[2][1] += s_ * k[0];
    copy(in.rotation, Rk * R0);
    in.position.y = 1.5f;
  }
  const Vec3F groundRot[3] = {in.rotation[0], in.rotation[1], in.rotation[2]};
  vec3 handW{0.0f, 0.0f, 0.0f};                 // the hand's wobble, world rate (rad/s)
  bool held = hand;

  Dryden wind;
  wind.init(gW20, gWindDir, gGustVref, gWindH0, gSeed);

  simitl_init(si);

  fmt::print("t,armed,m0,m1,sv0,sv1,elevL,elevR,wx,wy,wz,vx,vy,vz,posx,posy,posz,"
             "rc0,rc1,rc2,rc3,rc6,r00,r01,r02,r10,r11,r12,r20,r21,r22,rpm0,rpm1,"
             "dbg0,dbg1,dbg2,dbg3,dbg4,dbg5,dbg6,dbg7,windx,windy,windz,ground\n");

  const float dt = in.delta, BOOT = 5.5f, DELAY = 0.15f;
  const int nDelay = int(DELAY / dt);
  std::vector<std::array<float, 6>> seen(nDelay + 1);   // the pilot's view: p, v (delayed)
  size_t seenHead = 0;
  const float dur = plan.back()[0] + BOOT + 2.0f;
  float t = 0.0f, thrI = 0.0f, pI[2] = {0.0f, 0.0f};
  const auto wallStart = std::chrono::steady_clock::now();
  bool onGround = true, wasArmed = false;
  long step = 0;
  while (running && t < dur) {
    // the pilot's (delayed) view of the airframe
    seen[seenHead] = {in.position.x, in.position.y, in.position.z,
                      in.linearVelocity.x, in.linearVelocity.y, in.linearVelocity.z};
    const auto& sv = seen[(seenHead + 1) % seen.size()];
    seenHead = (seenHead + 1) % seen.size();

    for (int i = 0; i < 8; i++) in.rcData[i] = -1.0f;
    in.rcData[0] = in.rcData[1] = in.rcData[3] = 0.0f;
    const float st = t - BOOT;
    if (st >= 0.0f) {
      size_t k = 0;
      while (k + 1 < plan.size() && plan[k + 1][0] <= st) k++;
      const auto& r = plan[k];
      in.rcData[4] = 1.0f;                       // arm
      in.rcData[5] = 1.0f;                       // TAILSITTER ANGLE
      in.rcData[6] = r[4] > 0.5f ? 1.0f : -1.0f; // RNN
      if (wasArmed && r[2] > 0.2f) {
        // the belly and right wing, horizontal (sim body: x port, y dorsal; rows -> world)
        const float bel[2] = {-in.rotation[0].y, -in.rotation[2].y}, rgt[2] = {-in.rotation[0].x, -in.rotation[2].x};
        // (and an integral: the pilot trims out the hover's drift)
        pI[0] = std::clamp(pI[0] + 0.15f * (r[1] - sv[0]) * dt, -6.0f, 6.0f);
        pI[1] = std::clamp(pI[1] + 0.15f * (r[3] - sv[2]) * dt, -6.0f, 6.0f);
        const float ax = 0.5f * (r[1] - sv[0]) - 1.3f * sv[3] + pI[0], az = 0.5f * (r[3] - sv[2]) - 1.3f * sv[5] + pI[1];
        const float an = std::sqrt(ax * ax + az * az), sc = an > 7.0f ? 7.0f / an : 1.0f;
        const float nb = std::sqrt(bel[0] * bel[0] + bel[1] * bel[1]) + 1e-6f;
        const float nr = std::sqrt(rgt[0] * rgt[0] + rgt[1] * rgt[1]) + 1e-6f;
        const float aB = sc * (ax * bel[0] + az * bel[1]) / nb, aR = sc * (ax * rgt[0] + az * rgt[1]) / nr;
        const float lim = 45.0f * float(M_PI) / 180.0f;
        in.rcData[1] = std::clamp(std::atan(aB / 9.81f) / lim, -1.0f, 1.0f);    // pitch: tilt to the belly
        in.rcData[3] = std::clamp(std::atan(aR / 9.81f) / lim, -1.0f, 1.0f);    // yaw: tilt to the right
        // in a wind the pilot turns the wing edge-on to it (the belly across it): roll stick,
        // a rate about the nose
        if (gW20 > 1.0f) {
          const float wx = wind.c, wz = wind.s;                // the mean wind's direction
          const float cr = (bel[0] * wz - bel[1] * wx) / nb;   // belly x wind (about up): sin of the angle
          const float dt_ = (bel[0] * wx + bel[1] * wz) / nb;  // cos
          // belly across the wind: drive the cos to 0, toward the nearer of the two
          const float err = std::atan2(dt_, std::fabs(cr)) * (cr >= 0.0f ? 1.0f : -1.0f);
          in.rcData[0] = std::clamp(gRollSign * 0.6f * err, -0.5f, 0.5f);
        }
        const float ez = r[2] - sv[1];
        thrI = std::clamp(thrI + 0.03f * ez * dt, -0.3f, 0.3f);
        in.rcData[2] = std::clamp(0.42f + thrI + 0.08f * ez - 0.15f * sv[4], -1.0f, 1.0f);
      }
    }
    if (held && st >= gHandLaunch && wasArmed) {
      // thrown: forward along the belly's horizontal direction, a little up
      held = false;
      onGround = false;
      const float bx = -in.rotation[0].y, bz = -in.rotation[2].y, bn = std::sqrt(bx * bx + bz * bz) + 1e-6f;
      in.linearVelocity = {3.0f * bx / bn, 1.0f, 3.0f * bz / bn};
    }
    if (held) {
      // the hand: the position pinned, a slow wobble of the attitude (~0.3 rad/s)
      // (Ornstein-Uhlenbeck, tau 0.5 s, std 0.3 rad/s per axis)
      for (int i = 0; i < 3; i++) handW[i] += -2.0f * handW[i] * dt + 0.6f * handN(handRng) * std::sqrt(dt);
      in.rcData[2] = -1.0f;                     // throttle low until thrown
    }
    wind.step(dt);
    in.wind = (onGround || held) ? Vec3F{0.0f, 0.0f, 0.0f} : wind.world(in.position.y);
    in.contact = (onGround || held) ? 1 : 0;

    simitl_update(in);
    const StateOutput& o = simitl_get_state();
    if (o.armed) wasArmed = true;
    const quat q{o.orientation.x, o.orientation.y, o.orientation.z, o.orientation.w};
    const mat3 rot = quat_to_mat3(q);
    copy(in.rotation, rot);
    in.angularVelocity = o.angularVelocity;
    in.linearVelocity = o.linearVelocity;
    in.position.x += o.linearVelocity.x * dt;
    in.position.y += o.linearVelocity.y * dt;
    in.position.z += o.linearVelocity.z * dt;
    if (held) {
      // in the hand: pinned, wobbling
      in.position = {0.0f, 1.5f, 0.0f};
      in.linearVelocity = {0.0f, 0.0f, 0.0f};
      in.angularVelocity = {handW[0], handW[1], handW[2]};
    } else if (in.position.y <= 0.0f) {
      in.position.y = 0.0f;
      if (in.linearVelocity.y <= 0.0f) {
        onGround = true;
        in.linearVelocity = {0.0f, 0.0f, 0.0f};
        in.angularVelocity = {0.0f, 0.0f, 0.0f};
        for (int i = 0; i < 3; i++) in.rotation[i] = groundRot[i];
      }
    } else {
      onGround = false;
    }

    if (step++ % gLogMs == 0) {
      fmt::print("{:.3f},{},{:.3f},{:.3f},{:.0f},{:.0f},{:.2f},{:.2f},"
                 "{:.3f},{:.3f},{:.3f},{:.2f},{:.2f},{:.2f},{:.2f},{:.2f},{:.2f},"
                 "{:.3f},{:.3f},{:.3f},{:.3f},{:.0f},"
                 "{:.4f},{:.4f},{:.4f},{:.4f},{:.4f},{:.4f},{:.4f},{:.4f},{:.4f},{:.0f},{:.0f},"
                 "{:.0f},{:.0f},{:.0f},{:.0f},{:.0f},{:.0f},{:.0f},{:.0f},{:.2f},{:.2f},{:.2f},{}\n",
                 t, (int)o.armed, o.motorOutput[0], o.motorOutput[1], o.servoOutput[0], o.servoOutput[1],
                 o.elevonDeg[0], o.elevonDeg[1],
                 o.angularVelocity.x, o.angularVelocity.y, o.angularVelocity.z,
                 in.linearVelocity.x, in.linearVelocity.y, in.linearVelocity.z,
                 in.position.x, in.position.y, in.position.z,
                 in.rcData[0], in.rcData[1], in.rcData[2], in.rcData[3], in.rcData[6],
                 in.rotation[0].x, in.rotation[0].y, in.rotation[0].z,
                 in.rotation[1].x, in.rotation[1].y, in.rotation[1].z,
                 in.rotation[2].x, in.rotation[2].y, in.rotation[2].z,
                 o.motorRpm[0], o.motorRpm[1],
                 o.fcDebug[0], o.fcDebug[1], o.fcDebug[2], o.fcDebug[3],
                 o.fcDebug[4], o.fcDebug[5], o.fcDebug[6], o.fcDebug[7],
                 in.wind.x, in.wind.y, in.wind.z, (int)onGround);
    }
    if (gRealtime && step % 10 == 0) {
      std::this_thread::sleep_until(wallStart + std::chrono::microseconds((long long)(t * 1e6)));
    }
    t += dt;
  }
  simitl_stop();
  return 0;
}

// Leave without running static destructors.  SimITL's Sim singleton joins its
// websocket thread in its destructor, and that thread can sit in libwebsockets'
// poll() for up to ~30 s (lws ignores the service timeout, and
// lws_cancel_service() did not reliably wake it), so a 3 s run took 30 s of
// wall time.  Everything this tool produces is on stdout/stderr; flush and go.
static int exitNow(int rc) {
  fflush(stdout);
  fflush(stderr);
  std::_Exit(rc);
}

int main(int argc, char** argv) {
  std::signal(SIGINT, onSigint);

  std::string mode = "idle";
  std::string wingPath;
  std::string eeprom;
  std::string gridPath;
  std::string sticksPath;
  std::string outPath = "forces_out.csv";
  float duration = 10.0f;
  bool verbose = false;
  bool frozen = false;
  vec3 injOmega{0.0f, 0.0f, 0.0f};

  std::vector<std::string> args(argv + 1, argv + argc);
  if (args.empty() || args[0][0] == '-') mode = "idle";
  else { mode = args[0]; args.erase(args.begin()); }

  for (size_t i = 0; i < args.size(); i++) {
    const std::string& a = args[i];
    auto val = [&](const char* name) -> std::string {
      return (i + 1 < args.size()) ? args[++i] : "";
    };
    if (a == "--wing") wingPath = val("wing");
    else if (a == "--eeprom") eeprom = val("eeprom");
    else if (a == "--grid") gridPath = val("grid");
    else if (a == "--sticks") sticksPath = val("sticks");
    else if (a == "--out") outPath = val("out");
    else if (a == "--dur") duration = std::stof(val("dur"));
    else if (a == "-v") verbose = true;
    else if (a == "--frozen") frozen = true;
    else if (a == "--nopulses") gPulses = false;
    else if (a == "--noarm") gArm = false;
    else if (a == "--level") gLevel = true;
    else if (a == "--vel") gVel = std::stof(val("vel"));
    else if (a == "--start") {
      std::string v = val("start");
      std::replace(v.begin(), v.end(), ',', ' ');
      std::istringstream ss(v);
      float x;
      while (ss >> x) gStart.push_back(x);
      if (gStart.size() != 16) { fmt::print(stderr, "--start needs 16 values\n"); return 2; }
    }
    else if (a == "--thr2") gThr2 = std::stof(val("thr2"));
    else if (a == "--logms") gLogMs = std::max(1, std::stoi(val("logms")));
    else if (a == "--thr2-at") gThr2At = std::stof(val("thr2-at"));
    else if (a == "--aux2") gAux2 = std::stof(val("aux2"));
    else if (a == "--kick") {
      std::string s = val("kick");
      sscanf(s.c_str(), "%f,%f,%f", &gKick[0], &gKick[1], &gKick[2]);
    }
    else if (a == "--probe") gProbe = true;
    else if (a == "--plan") gPlanPath = val("plan");
    else if (a == "--w20") gW20 = std::stof(val("w20"));
    else if (a == "--wind-dir") gWindDir = std::stof(val("wind-dir"));
    else if (a == "--gust-vref") gGustVref = std::stof(val("gust-vref"));
    else if (a == "--wind-h0") gWindH0 = std::stof(val("wind-h0"));
    else if (a == "--seed") gSeed = (unsigned)std::stoul(val("seed"));
    else if (a == "--yaw0") gYaw0 = std::stof(val("yaw0"));
    else if (a == "--roll-sign") gRollSign = std::stof(val("roll-sign"));
    else if (a == "--realtime") gRealtime = true;
    else if (a == "--hand") {
      std::string v = val("hand");
      sscanf(v.c_str(), "%f,%f", &gHandTilt, &gHandLaunch);
    }
    else if (a == "--thr") gThrottle = std::stof(val("thr"));
    else if (a == "--hold") gHoldUntil = std::stof(val("hold"));
    else if (a == "--inj") {
      std::string s = val("inj");
      sscanf(s.c_str(), "%f,%f,%f", &injOmega[0], &injOmega[1], &injOmega[2]);
    }
  }

  if (wingPath.empty()) {
    fmt::print(stderr,
      "usage: simitl-wing <idle|forces> --wing as_built.json "
      "[--eeprom wing.bin] [--grid g.csv --out o.csv] [--dur s]\n");
    return 1;
  }

  int rc = 0;
  if (mode == "forces") rc = runForces(wingPath, gridPath, outPath);
  else if (mode == "replay") rc = runReplay(wingPath, eeprom, sticksPath);
  else if (mode == "flight") rc = runFlight(wingPath, eeprom);
  else rc = runIdle(wingPath, eeprom, duration, verbose, frozen, injOmega);
  return exitNow(rc);
}
