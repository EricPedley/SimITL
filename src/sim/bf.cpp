#include <cstdlib>
#include <fmt/format.h>
#include "bf.h"
#include "sitl.h" // access to bf internals
#define TS_INS_X float
#include "flight/ts_ins.h"
#include <array>
#include <string>

namespace SimITL{
  #define USE_QUAT_ORIENTATION

  #ifndef M_PI
  #define M_PI 3.14159265358979
  #endif

  const static auto GYRO_SCALE = 16.4f;
  const static auto RAD2DEG = (180.0f / float(M_PI));
  const static auto ACC_SCALE = (256 / 9.80665f);

  namespace BF {
    extern "C" {
      #include "config/config.h"
      #include "fc/core.h"
      #include "fc/rc.h"
      #include "fc/rc_modes.h"
      #include "fc/rc_controls.h"
      #include "flight/pid.h"
      #include "flight/pid_init.h"
      #include "flight/mixer.h"
      #include "flight/failsafe.h"
      #include "flight/imu.h"
      #include "drivers/dshot.h"
      #include "drivers/motor.h"
      #include "rx/rx.h"
      #include "sensors/gyro.h"
      #include "blackbox/blackbox.h"
      #include "config/feature.h"
    }

    ControllerTelemetry getControllerTelemetry() {
      ControllerTelemetry result;
      for (int i = 0; i < 3; i++) {
        result.gyroDegS[i] = gyro.gyroADCf[i];
        result.setpointDegS[i] = getSetpointRate(i);
        result.rawSetpointDegS[i] = getRawSetpointRate(i);
        result.pidSetpointDegS[i] = pidGetPreviousSetpoint(i);
      }
      for (int i = 0; i < 4; i++) {
        result.motorPwm[i] = motorsPwm[i] / 1000.0f;
      }
#ifdef USE_DSHOT_TELEMETRY
      for (int i = 0; i < 4; i++) {
        result.motorRpm[i] = getDshotRpm(i);
        result.motorErpm[i] = getDshotErpm(i);
      }
      result.dshotTelemetryActive = isDshotTelemetryActive();
#endif
      for (int i = 0; i < 8; i++) {
        result.rcDataUs[i] = rcData[i];
      }
      for (int i = 0; i < 4; i++) {
        result.rcCommand[i] = BF::rcCommand[i];
      }
      result.calibrated = gyroIsCalibrationComplete();
      result.armed = (armingFlags & ARMED) != 0;
      result.crashRecovery = crashRecoveryModeActive();
      result.launchControl = isLaunchControlActive();
      result.flightModeFlags = flightModeFlags;
      result.maxVelocityR = pidRuntime.maxVelocity[0];
      result.itermRotation = pidRuntime.itermRotation;
#ifdef USE_ABSOLUTE_CONTROL   // wing builds (USE_WING) drop absolute control
      result.acGain = pidRuntime.acGain;
#else
      result.acGain = 0.0f;
#endif
      result.acroTrainer = false;
      result.pidEnabled = pidRuntime.pidStabilisationEnabled;
      for (int i = 0; i < 3; i++) {
        result.attitudeDeg[i] = attitude.raw[i] / 10.0f;
      }
      return result;
    }

    void setTelemetryMotorPwm(const std::array<float, 4>& pwm) {
      for (int i = 0; i < 4; i++) {
        motorsPwm[i] = static_cast<int16_t>(std::lroundf(pwm[i] * 1000.0f));
      }
    }

    void configureBridgeArming() {
      for (int i = 0; i < MAX_MODE_ACTIVATION_CONDITION_COUNT; i++) {
        *modeActivationConditionsMutable(i) = {};
      }
      auto* arm = modeActivationConditionsMutable(0);
      arm->modeId = BOXARM;
      arm->auxChannelIndex = 0;
      arm->range.startStep = 32;
      arm->range.endStep = 48;
      rcControlsInit();
      pidConfigMutable()->runaway_takeoff_prevention = 0;
      // Absolute control + iterm rotation inject earth-frame corrections into
      // previousPidSetpoint during max-rate steps, which shows up as phantom
      // roll/pitch setpoints in blackbox logs. Disable them so the logged
      // setpoint is the stick-derived rate reference.
      // (upstream removed absolute control)
      currentPidProfile->iterm_rotation = 0;
      pidInit(currentPidProfile);
#ifdef USE_BLACKBOX
      // The simulated blackbox device writes blackbox.bbl in the cwd (the
      // bridge workdir). If the loaded config has blackbox disabled, enable
      // the serial (file) device so logs are available; re-run blackboxInit
      // so the state machine leaves BLACKBOX_STATE_DISABLED.
      if (blackboxConfig()->device == BLACKBOX_DEVICE_NONE) {
        blackboxConfigMutable()->device = BLACKBOX_DEVICE_SERIAL;
        blackboxInit();
      }
#endif
    }
    
    void resetRcData(){
      //reset rc data to valid data...
      for(int i = 0; i < SIMULATOR_MAX_RC_CHANNELS; i++){
        rcDataCache[i] = 1000U;
      }
    }

    void setRcData(const float (&data)[8])
    {
      // RC_SOURCE=mavlink: the sticks come over a serial RX as on the FC (serialrx_provider =
      // MAVLINK on a UART's websocket: ELRS MAVLink mode's RC_CHANNELS_OVERRIDE), not from the sim
      static int fromSim = -1;
      if (fromSim < 0) {
        const char* e = std::getenv("RC_SOURCE");
        fromSim = (e && std::string(e) == "mavlink") ? 0 : 1;
      }
      if (!fromSim) return;
      uint32_t timeUs = BF::micros_passed & 0xFFFFFFFF;

      std::array<uint16_t, 8> rcData;
      for (int i = 0; i < 8; i++)
      {
        rcDataCache[i] = uint16_t(1500 + data[i] * 500);
      }
      rcDataReceptionTimeUs = timeUs;
      // BF::rxMspFrameReceive(&rcData[0], 8);
      // hack to trick bf into using sim data...
      BF::rxRuntimeState.channelCount = SIMULATOR_MAX_RC_CHANNELS; // SimITL target.h
      BF::rxRuntimeState.rcReadRawFn = BF::rxRcReadData;
      BF::rxRuntimeState.rcFrameStatusFn = BF::rxRcFrameStatus;
      BF::rxRuntimeState.rxProvider = BF::RX_PROVIDER_UDP;
      //BF::rxRuntimeState.rcFrameTimeUsFn = BF::rxRcFrameTimeUs;
      BF::rxRuntimeState.lastRcFrameTimeUs = timeUs;
    }

    void setEepromFileName(const char* filename){
      fmt::print("BF::setEepromFileName {}\n", filename);
      const size_t maxFileSize = 512;
      EEPROM_FILENAME = new char[maxFileSize];
      std::fill(EEPROM_FILENAME, EEPROM_FILENAME + maxFileSize, 0);
      EEPROM_FILENAME[maxFileSize - 1] = '\0';
      memcpy(EEPROM_FILENAME, filename, strnlen(filename, maxFileSize));
    }

    void updateBattery(const SimState& simState){
      BF::setCellCount(simState.stateInit.quadBatCellCount);
      // voltage
      BF::voltageMeter_t* vMeter = BF::getVoltageMeter();
      vMeter->unfiltered      = static_cast<uint16_t>(simState.batteryState.batVoltageSag * 1e2);
      vMeter->displayFiltered = static_cast<uint16_t>(simState.batteryState.batVoltageSag * 1e2);
      vMeter->sagFiltered     = static_cast<uint16_t>(simState.batteryState.batVoltage    * 1e2);
      // ampere
      BF::currentMeter_t* cMeter = BF::getCurrentMeter();
      cMeter->amperage        = static_cast<int32_t>(simState.batteryState.amperage * 1e2);
      cMeter->amperageLatest  = static_cast<int32_t>(simState.batteryState.amperage * 1e2);
      cMeter->mAhDrawn        = static_cast<int32_t>(simState.batteryState.mAhDrawn);
    }

    void updateGyroAcc(const SimState& simState){
      int16_t x, y, z;

      x = int16_t(BF::constrain(int(-simState.acc[2] * ACC_SCALE), -32767, 32767));
      y = int16_t(BF::constrain(int(simState.acc[0] * ACC_SCALE), -32767, 32767));
      z = int16_t(BF::constrain(int(simState.acc[1] * ACC_SCALE), -32767, 32767));
      BF::virtualAccSet(BF::virtualAccDev, x, y, z);

      x = int16_t(BF::constrain(int(-simState.gyro[2] * GYRO_SCALE * RAD2DEG), -32767, 32767));
      y = int16_t(BF::constrain(int( simState.gyro[0] * GYRO_SCALE * RAD2DEG), -32767, 32767));
      z = int16_t(BF::constrain(int(-simState.gyro[1] * GYRO_SCALE * RAD2DEG), -32767, 32767));
      BF::virtualGyroSet(BF::virtualGyroDev, x, y, z);

      BF::imuSetAttitudeQuat(
          simState.rotation[3],
          -simState.rotation[2],
          -simState.rotation[0],
          simState.rotation[1]);
    }

    // the GPS solution (gpsSol, as Betaflight's MSP GPS provider takes it: gps_provider =
    // MSP): with RNN_POLICY=1 a u-blox M10 at 10 Hz from the true motion (ts_ins.h's sensor
    // model: latency, drift, noise; rnnGpsFix below), otherwise the exact position every
    // step.  Geodetic from the sim world as Betaflight's attitude takes it (tailsitter.cpp
    // updateGyro: earth x, y, z = world z, x, y, so north = z, west = x, up = y)
    static int rnnEnabled = -1;
    static void writeGps(const SimState& simState, const float p[3], const float v[3]){
      const float M_PER_E7 = 0.01113195f;
      const float cosLat0 = std::cos(simState.stateInit.gps.lat * 1e-7f * float(M_PI) / 180.0f);
      BF::gpsSetFixState(true);
      BF::gpsSol.numSat = 12;
      BF::gpsSol.llh.lat = simState.stateInit.gps.lat + int32_t(std::lround(p[2] / M_PER_E7));
      BF::gpsSol.llh.lon = simState.stateInit.gps.lon + int32_t(std::lround(-p[0] / (M_PER_E7 * cosLat0)));
      BF::gpsSol.llh.altCm = simState.stateInit.gps.alt + int32_t(std::lround(p[1] * 100.0f));
      BF::gpsSol.velned.velN = int16_t(std::lround(v[2] * 100.0f));
      BF::gpsSol.velned.velE = int16_t(std::lround(-v[0] * 100.0f));
      BF::gpsSol.velned.velD = int16_t(std::lround(-v[1] * 100.0f));
      BF::gpsSol.groundSpeed = uint16_t(std::lround(std::sqrt(v[0] * v[0] + v[2] * v[2]) * 100.0f));
      BF::gpsSol.speed3d = uint16_t(std::lround(std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) * 100.0f));
      BF::gpsSol.groundCourse = uint16_t((int(std::lround(std::atan2(-v[0], v[2]) * 1800.0f / float(M_PI))) + 3600) % 3600);
      BF::gpsSol.time += 100;
      BF::gpsSol.navIntervalMs = 100;
      BF::GPS_update |= BF::GPS_MSP_UPDATE;
    }

    void updateGps(const SimState& simState){
      if (rnnEnabled == 1) return;   // updateRnnPolicy's M10
      const Vec3F& pos = simState.stateInput.position;
      const Vec3F& vel = simState.stateInput.linearVelocity;
      const float p[3] = {pos.x, pos.y, pos.z}, v[3] = {vel.x, vel.y, vel.z};
      writeGps(simState, p, v);
    }

    // Feed the emulated bidirectional DSHOT telemetry: report each motor's
    // physics rpm as eRPM frames so updateDshotTelemetry() (running in the
    // betaflight FILTER task) decodes them like real ESC replies. Works in
    // both 'bf' and 'external' modes since motorsState[].rpm is always the
    // true physics rpm.
    void updateEscTelemetry(const SimState& simState){
#ifdef USE_DSHOT_TELEMETRY
      if (!useDshotTelemetry) {
        return;
      }
      const int polePairs = std::max(1, (int)motorConfig()->motorPoleCount / 2);
      // the tailsitter keeps its per-side state in motorsState[side] (right, left) and
      // drives side s from Betaflight motor motorIndex[s]: report each output's own side
      float rpm[4];
      for (int i = 0; i < 4; i++) rpm[i] = simState.motorsState[i].rpm;
      for (int s = 0; s < 2; s++) {
        const int m = simState.stateInit.tailsitter.motorIndex[s];
        if (m >= 0 && m < 4) rpm[m] = simState.motorsState[s].rpm;
      }
      for (int i = 0; i < 4; i++) {
        sitlDshotTelemetryFeedErpm(i, std::fabs(rpm[i]) * polePairs);
      }
      sitlDshotTelemetryFeedDone();
#else
      (void)simState;
#endif
    }

    // the recurrent policy's state (flight/rnn_policy.h), in the training
    // plant's frames (flap_simulation sim/mpc/plant.py state_from_log): world
    // y up; attitude body (aero: x nose, y right, z belly) -> world; body rates
    void updateRnnPolicy(const SimState& simState){
      if (rnnEnabled < 0) {
        const char* e = std::getenv("RNN_POLICY");
        rnnEnabled = (e && e[0] == '1') ? 1 : 0;
        BF::rnnPolicyEnable = rnnEnabled == 1;
        // RNN_TEST_START=1: engage from the true state (the training env's converged filter)
        const char* t = std::getenv("RNN_TEST_START");
        BF::rnnPolicyTestStart = t && t[0] == '1';
      }
      if (!rnnEnabled) return;
      const StateInput& in = simState.stateInput;
      const Vec3F* r = in.rotation;   // rows: sim body (x port, y dorsal, z nose) -> world
      const float Rs[3][3] = {{r[0].x, r[0].y, r[0].z}, {r[1].x, r[1].y, r[1].z}, {r[2].x, r[2].y, r[2].z}};
      float Ra[3][3];                 // Rsim SIM_TO_AERO^T
      for (int a = 0; a < 3; a++) {
        Ra[a][0] = Rs[a][2];
        Ra[a][1] = -Rs[a][0];
        Ra[a][2] = -Rs[a][1];
      }
      float x[RNN_NX] = {};   // (the PWM filter states, unused by the policy, stay 0)
      x[0] = in.position.x; x[1] = in.position.y; x[2] = in.position.z;
      x[3] = in.linearVelocity.x; x[4] = in.linearVelocity.y; x[5] = in.linearVelocity.z;
      // quaternion (w, x, y, z) of Ra (plant.py rot2q)
      const float tr = Ra[0][0] + Ra[1][1] + Ra[2][2];
      float q[4];
      if (tr > 0.0f) {
        const float s = std::sqrt(tr + 1.0f) * 2.0f;
        q[0] = 0.25f * s; q[1] = (Ra[2][1] - Ra[1][2]) / s; q[2] = (Ra[0][2] - Ra[2][0]) / s; q[3] = (Ra[1][0] - Ra[0][1]) / s;
      } else if (Ra[0][0] > Ra[1][1] && Ra[0][0] > Ra[2][2]) {
        const float s = std::sqrt(1.0f + Ra[0][0] - Ra[1][1] - Ra[2][2]) * 2.0f;
        q[0] = (Ra[2][1] - Ra[1][2]) / s; q[1] = 0.25f * s; q[2] = (Ra[0][1] + Ra[1][0]) / s; q[3] = (Ra[0][2] + Ra[2][0]) / s;
      } else if (Ra[1][1] > Ra[2][2]) {
        const float s = std::sqrt(1.0f + Ra[1][1] - Ra[0][0] - Ra[2][2]) * 2.0f;
        q[0] = (Ra[0][2] - Ra[2][0]) / s; q[1] = (Ra[0][1] + Ra[1][0]) / s; q[2] = 0.25f * s; q[3] = (Ra[1][2] + Ra[2][1]) / s;
      } else {
        const float s = std::sqrt(1.0f + Ra[2][2] - Ra[0][0] - Ra[1][1]) * 2.0f;
        q[0] = (Ra[1][0] - Ra[0][1]) / s; q[1] = (Ra[0][2] + Ra[2][0]) / s; q[2] = (Ra[1][2] + Ra[2][1]) / s; q[3] = 0.25f * s;
      }
      for (int i = 0; i < 4; i++) x[6 + i] = q[i];
      const float wW[3] = {in.angularVelocity.x, in.angularVelocity.y, in.angularVelocity.z};
      for (int i = 0; i < 3; i++) x[10 + i] = Ra[0][i] * wW[0] + Ra[1][i] * wW[1] + Ra[2][i] * wW[2];
      x[13] = simState.elevonDeg[0]; x[14] = simState.elevonDeg[1];
      x[15] = simState.motorsState[0].rpm; x[16] = simState.motorsState[1].rpm;   // right, left
      BF::rnnPolicySetState(x);
      // the GPS: a u-blox M10 at 10 Hz (latency, drift, noise: ts_ins.h's sensor
      // model) from the true motion, every 4 ms, into gpsSol
      static TSSens gpsSim;
      static float xPrev[RNN_NX];
      static uint64_t lastUs = 0;
      static bool started = false;
      if (!started) {
        TSInsParam p;
        ts_ins_default(&p);
        ts_sens_reset(&gpsSim, &p, 12345u, x, x + 3);
        memcpy(xPrev, x, sizeof(xPrev));
        lastUs = BF::micros_passed;
        started = true;
      }
      if (BF::micros_passed - lastUs >= 4000) {
        lastUs += 4000;
        float g[3], a[3], gp[3], gv[3];
        if (ts_sens_step(&gpsSim, xPrev, x, 0.004f, g, a, gp, gv)) writeGps(simState, gp, gv);
        memcpy(xPrev, x, sizeof(xPrev));
      }
    }

    void updateOsd(SimState& simState){
      bool osdChanged = false;
      for (int y = 0; y < VIDEO_LINES; y++) {
        for (int x = 0; x < CHARS_PER_LINE; x++) {
          simState.stateOutput.osd[y * CHARS_PER_LINE + x] = BF::osdScreen[y][x];
        }
      }
    }

    bool update(uint64_t dt, SimState& simState){
      bool schedulerExecuted = false;

      BF::micros_passed += dt;
      
      updateBattery(simState);
      updateGyroAcc(simState);
      updateGps(simState);
      updateEscTelemetry(simState);
      updateRnnPolicy(simState);

      if (BF::sleep_timer > 0) {
        BF::sleep_timer -= dt;
        BF::sleep_timer = std::max(int64_t(0), BF::sleep_timer);
      } else {
        BF::scheduler();
        schedulerExecuted = true;
      }

      updateOsd(simState);

      simState.armed = (BF::armingFlags & BF::ARMED) == BF::ARMED;
      simState.armingDisabledFlags = (int)BF::getArmingDisableFlags();
      simState.stateOutput.armed = simState.armed ? 1U : 0U;
      simState.stateOutput.armingDisableFlags = simState.armingDisabledFlags;
      simState.microsPassed = BF::micros_passed;
      simState.stateOutput.fcMicros = BF::micros_passed;
      simState.motorsState[0].pwm = BF::motorsPwm[0] / 1000.0f;
      simState.motorsState[1].pwm = BF::motorsPwm[1] / 1000.0f;
      simState.motorsState[2].pwm = BF::motorsPwm[2] / 1000.0f;
      simState.motorsState[3].pwm = BF::motorsPwm[3] / 1000.0f;

      for (int i = 0; i < 8; i++) {
        simState.servosPwm[i] = static_cast<float>(BF::servosPwm[i]);
        simState.stateOutput.servoOutput[i] = simState.servosPwm[i];
      }

      // FC-frame gyro rates (deg/s) after alignment + filtering
      for (int i = 0; i < 3; i++) {
        simState.stateOutput.fcGyro[i] = BF::gyro.gyroADCf[i];
        simState.stateOutput.fcPidSum[i] = BF::pidData[i].Sum;
      }
      for (int i = 0; i < 8; i++) {
        simState.stateOutput.fcDebug[i] = BF::debug[i];
      }
#ifdef USE_WING
      simState.stateOutput.fcTpaSpeed = BF::pidRuntime.tpaSpeed.speed;
#endif
      for (int i = 0; i < 4; i++) {
        simState.stateOutput.fcRcCommand[i] = BF::rcCommand[i];
      }
      simState.stateOutput.fcAttitude[0] = BF::attitude.values.roll / 10.0f;
      simState.stateOutput.fcAttitude[1] = BF::attitude.values.pitch / 10.0f;
      simState.stateOutput.fcAttitude[2] = BF::attitude.values.yaw / 10.0f;
      for (int i = 0; i < 8; i++) {
        simState.stateOutput.fcRcData[i] = BF::rcData[i];
      }

      simState.beep = BF::getBeeper() ? 1U : 0U;
      simState.stateOutput.beep = simState.beep;

      return schedulerExecuted;
    }

    void setDebugValue(uint8_t mode, uint8_t index, int16_t value){
      BF_DEBUG_SET(mode, index, value);
    }

    void updateSerial(){
      BF::updateSerialWs();
    }

    void stopSerial()
    {
      BF::stopSerialWs();
    }
  } // namespace bf
} // namespace SimITL