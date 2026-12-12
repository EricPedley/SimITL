#ifndef SIM_PACKETS_H
#define SIM_PACKETS_H

#include <cstdint>

enum CommandType : int32_t {
  None      = 0U,
  Stop      = 1U,
  Repair    = 2U,
  Reset     = 4U,
};

enum MotorStatus : int32_t {
  MotorNone = 0U,
  MotorBurnedOut = 1U,
  MotorDamaged = 2U,
};

enum VehicleType : int32_t {
  VehicleQuad = 0,
  VehicleTailsitter = 1,
};

struct Vec3F{
  float x = 0.0f;
  float y = 0.0f;
  float z = 0.0f;
};

struct Vec4F{
  float x = 1.0f;
  float y = 0.0f;
  float z = 0.0f;
  float w = 1.0f;
};

struct GpsData{
  // 48.420876993590745, 10.711263681338096
  int32_t lat = 484208769;
  int32_t lon = 107112636;
  int32_t alt = 0;
};

/**
 * Parameters for the tailsitter flying-wing physics model.
 *
 * Geometry uses the airfoil_model.py convention: chordwise positions are
 * metres aft of the root leading edge (aft positive), spanwise positions are
 * metres from the centreline.  The flight dynamics internal body frame is the
 * aerospace frame (x forward/nose, y right/starboard, z down); the frame
 * handedness conversion to SimITL's world happens inside TailsitterPhysics.
 */
struct TailsitterInit {
  // mass and full inertia tensor about the CG, aerospace body frame
  // (x fwd, y right, z down). inertia = {Ixx, Iyy, Izz, Ixy, Ixz, Iyz}
  float mass = 0.0f;
  float inertia[6] = {};
  // CG location, m aft of the root leading edge, on the centreline
  float cgX = 0.0f;
  float cgZ = 0.0f;              // CG height above the root chord plane, m (up)

  // wing planform (see airfoil_model.py)
  float span = 0.0f;
  float rootChord = 0.0f;
  float tipChord = 0.0f;
  float rootHalfWidth = 0.0f;    // semi-width of the constant-chord centre strip
  float leSweepDeg = 0.0f;       // leading edge sweep of the tapered panel
  float sweepC4Deg = 0.0f;       // quarter-chord sweep, for sweep theory
  float twistTipDeg = 0.0f;      // geometric twist at the tip, 0 at the root;
                                 // nose-up positive (washout < 0)
  float twistExponent = 1.0f;    // twist(t) = twistTipDeg * t^n over the taper
                                 // (1 = linear; >1 concentrates it outboard)
  float camberBlendExponent = 1.0f; // root->tip camber blend weight t^n
  float thicknessRatioRoot = 0.0f;
  float thicknessRatioTip = 0.0f;
  // Birnbaum-Glauert camber coefficients, root and tip
  float camberA1Root = 0.0f;
  float camberA2Root = 0.0f;
  float camberA1Tip = 0.0f;
  float camberA2Tip = 0.0f;
  // Optional break section between root and tip, a fraction breakT along
  // the tapered span; the outer panel runs from it to the tip with its own
  // sweeps.  hasBreak = 0: the straight line from root to tip.
  int32_t hasBreak = 0;
  float breakT = 0.5f;
  float breakChord = 0.0f;
  float thicknessRatioBreak = 0.0f;
  float camberA1Break = 0.0f;
  float camberA2Break = 0.0f;
  float leSweepOuterDeg = 0.0f;
  float sweepC4OuterDeg = 0.0f;
  // Section incidence at the root and the break (twistTipDeg is the tip's),
  // nose-up positive, blended root -> break -> tip on the t^twistExponent
  // scale; and the leading-edge heights of the break and tip sections above
  // the root chord plane, m (up), which give each panel its dihedral.
  float twistRootDeg = 0.0f;
  float twistBreakDeg = 0.0f;
  float zBreak = 0.0f;
  float zTip = 0.0f;

  // elevons (per side, symmetric)
  // the hinge, straight in plan: its chord fraction at the elevon's
  // inboard end and at its outboard end
  float xHinge = 0.0f;
  float xHingeOuter = 0.0f;
  float elevonInboardY = 0.0f;   // m from centreline
  float elevonOutboardY = 0.0f;  // m from centreline
  float elevonMaxDeg = 0.0f;     // geometric travel limit (linkage delta_max)
  // hinge axes/points in aerospace body frame, for the renderer
  // (physics only needs the scalar deflection per side)
  Vec3F hingePointL {};
  Vec3F hingeAxisL {};
  Vec3F hingePointR {};
  Vec3F hingeAxisR {};

  // propulsion: two tractor props ahead of the leading edge
  float motorY = 0.0f;           // spanwise station, m
  float motorXAft = 0.0f;        // prop disk chordwise station (aft of root LE,
                                 // negative = ahead of the wing)
  float motorZ = 0.0f;           // vertical offset of prop axis vs chord plane
  int32_t motorSpinDir[2] = {1, -1}; // spin direction about +x_a, {right, left}
  int32_t motorIndex[2] = {0, 1};    // Betaflight motor output, {right, left}
  float yawAuthorityScale = 1.0f;  // scales the two motors' thrust split, to fly a slower yaw
  float thrustScale = 1.0f;      // multiplies prop thrust (unmeasured static
                                 // thrust correction, see FLIGHT_SIM_PLAN)

  // section / aero constants (airfoil_model.py values)
  float clMaxBase = 0.80f;
  float clMaxCamberGain = 8.0f;
  float clMaxTcGain = 1.5f;
  float clMaxTcRef = 0.085f;
  float clMaxReGain = 0.12f;
  float clMaxReRef = 40000.0f;
  float clMaxCeiling = 1.35f;
  float flapEffectiveness = 0.65f;
  float flapStallDeg = 15.0f;
  float flapSaturationDeg = 30.0f;
  // share of the flap's lift kept through the section stall (a Cl_max
  // shift), faded out over this many degrees past it
  float flapClmaxKeep = 0.6f;
  float flapPostFadeDeg = 15.0f;
  float slipstreamDevelopment = 0.5f;
  float slipstreamWidthFactor = 1.0f;
  float propDiameter = 0.051f;
  float propStoppedCd = 0.15f;   // drag of a stopped prop on its disk area
                                 // (blended out as it spins up)
  float cd0 = 0.02f;             // section profile drag in the attached range
  float flapDragK = 0.9f;        // elevon deflection drag: dCd = K cf/c sin^2(delta)
  float cdInduced = 0.0f;        // extra Cl^2 term; 0 -> 1/(pi*AR*e), e=0.85
  float cdmaxViterna = 0.0f;     // flat-plate drag ceiling; 0 -> 1.11+0.018*AR
  int32_t numStrips = 33;        // spanwise strips, odd recommended
  // Propeller as thrust and power coefficients quadratic in advance ratio
  // J = V/(n D): T = rho D^4 (c0 n^2 + c1 n V/D + c2 V^2/D^2), and Q likewise
  // with the cp's times D/(2 pi), n in rev/s.  hasPropCoeffs = 0: the
  // StateInit propThrustFactor model instead.
  int32_t hasPropCoeffs = 0;
  float propCt[3] = {};
  float propCp[3] = {};
  float avionicsCurrent = 0.0f;  // A drawn at the battery by FC, receiver,
                                 // servos (0.47 A fitted to flight logs)
  // Battery as an open-circuit voltage less a resistive sag, fitted to the
  // flight logs (flap_simulation sim/battery_fit.py): the loaded (terminal)
  // voltage is OCV(mAh drawn) - R0 I - Vp, with dVp/dt = (R1 I - Vp) / tau
  // the slower polarization.  batR0 = 0: the old maxVoltageSag model.
  static constexpr int MAX_OCV_POINTS = 24;
  float batR0 = 0.0f;            // ohm, per cell
  float batR1 = 0.0f;            // ohm, per cell
  float batTau = 1.0f;           // s
  int32_t batOcvN = 0;           // 0: the built-in curve over capacity
  float batOcvMah[MAX_OCV_POINTS] = {};  // mAh drawn from full, increasing
  float batOcvV[MAX_OCV_POINTS] = {};    // open-circuit V per cell
  float parasiteCdA = 0.0f;      // drag area of the non-wing parts (booms,
                                 // motors, props, pod), m^2, at the CG
  // The airframe moving along its span (sideslip): cross-flow drag area of the
  // side the body and the wing's cut tips present (projected area x a bluff-
  // body Cd), m^2, at bodySideX m fwd of the CG and bodySideZ m below it; the
  // strips' spanwise flow gets only skin friction (sim/wing_jax.py
  // body_side_forces).  0: none.
  float bodySideCdA = 0.0f;
  float bodySideX = 0.0f;
  float bodySideZ = 0.0f;
  // Vertical fins / winglets as flat plates in the body x-z plane: normal
  // (side) force from the flow they see, attached lift slope plus cross-flow
  // drag, and profile drag; no interference with the wing lattice and no
  // prop wash.  Position is the plate's centre of pressure about the CG, aero
  // axes (x forward, y right, z down: a dorsal fin has z < 0, tip fins
  // y = +-semi-span).  numFins = 0: none.
  int32_t numFins = 0;
  float finX[4] = {};            // m, forward of the CG (aft: negative)
  float finY[4] = {};            // m, right of the CG (left: negative)
  float finZ[4] = {};            // m, below the CG (above: negative)
  float finArea[4] = {};         // m^2, one side of the plate
  float finAspect[4] = {1.0f, 1.0f, 1.0f, 1.0f}; // height^2 / area
  // Blended winglets: the wing carried on past its tip along a curve in the
  // y-z plane, as stations the strips loft through linearly in u, the
  // curve's length from the tip (station 0 is the tip).  Right wing,
  // mirrored: y out from the centreline, z up from the root chord plane, le
  // aft of the root LE, m.  wingletStations = 0: none.
  static constexpr int MAX_WINGLET_STATIONS = 12;
  int32_t wingletStations = 0;
  int32_t wingletStrips = 6;     // per side, even in u
  float wingletU[MAX_WINGLET_STATIONS] = {};
  float wingletY[MAX_WINGLET_STATIONS] = {};
  float wingletZ[MAX_WINGLET_STATIONS] = {};
  float wingletLe[MAX_WINGLET_STATIONS] = {};
  float wingletChord[MAX_WINGLET_STATIONS] = {};
  float wingletTc[MAX_WINGLET_STATIONS] = {};
  float wingletA1[MAX_WINGLET_STATIONS] = {};
  float wingletA2[MAX_WINGLET_STATIONS] = {};
  float wingletTwistDeg[MAX_WINGLET_STATIONS] = {};
  float liftCutoffSweepDeg = 45.0f; // c/4 sweep past which a panel's lift
                                 // fades to zero (+-5 deg ramp), drag kept
  float cd0FormFactor = 0.0f;    // 1: each strip's cd0 scales with its
                                 // thickness ratio, cd0 FF(t/c)/FF(cd0TcRef),
                                 // FF = 1 + 2.7 t/c + 100 (t/c)^4 (Torenbeek);
                                 // 0: cd0 everywhere
  float cd0TcRef = 0.10f;        // thickness ratio cd0 is quoted at

  // servo model: pwm microseconds -> elevon deflection
  // deflection_deg = (pwm - centerUs) * servoSign * degPerUs, lagged and
  // slew-rate limited. servoIndex = BF smix target index per side.
  int32_t servoIndex[2] = {2, 3};   // {left, right} BF servo table indices
  float servoCenterUs = 1500.0f;
  float servoDegPerUs = 0.1f;       // deg of elevon travel per microsecond
  float servoSign[2] = {1.0f, 1.0f};// elevon deflection sign vs pwm, {left,right}
  float servoTauSec = 0.02f;        // first-order lag time constant
  float servoRateDps = 600.0f;      // slew rate limit, deg/s
  float servoMinUs = 500.0f;        // output clamps
  float servoMaxUs = 2500.0f;

  // flight controller board alignment (degrees about aircraft z axis, matches
  // align_board_yaw in the Betaflight config)
  float fcYawDeg = 180.0f;
};

// initial quad settings.
struct StateInit{
  int32_t vehicleType = 0;  // VehicleType

  // tailsitter / flying-wing parameters, used when
  // vehicleType == VehicleTailsitter
  TailsitterInit tailsitter {};
  float motorKV[4]    = {}; // KV
  float motorR[4]     = {}; // resistance
  float motorI0[4]    = {}; // idle current
  float motorRth   = 0.0f; // thermal resistance (deg C per Watt)
  float motorCth   = 0.0f; // thermal heat capacity (joules per deg C)
  float motorMaxT  = 0.0f; // max temp in C when motor windings short out

  uint8_t propBladeCount = 0U;
  float propMaxRpm = 0.0f;
  float propAFactor = 0.0f;
  float propTorqueFactor = 0.0f;
  float propInertia = 0.0f;
  Vec3F propThrustFactor {};
  float propHarmonic1Amp = 0.0f;
  float propHarmonic2Amp = 0.0f;

  Vec3F frameDragArea {};
  float frameDragConstant = 0.0f;

  float quadMass = 0.0f;
  Vec3F quadInvInertia {};
  float maxVoltageSag = 0.0f;
  uint8_t quadBatCellCount = 1;
  //charged up capacity, can be lower or higher than quadBatCapacity
  float quadBatCapacityCharged  = 0.0f;
  //battery capacacity rating
  float quadBatCapacity = 0.0f;
  //motor position in meters
  Vec3F quadMotorPos[4] {};

  // motor direction 1(CW) or -1(CCW) 
  float quadMotorDir[4] = {}; 

  // prop wash starts at this speed in m/s
  float minPropWashSpeed = 1.0f; 
  // prop wash reacheas peak at this speed in m/s
  float maxPropWashSpeed = 18.0f;
  // max prop wash angle of attack (0.0 = 180 degrees in reverse trust dir)
  // > 0.0 means propwash in trust dir is concentrated more towards reverse trust dir ( less than 180 deg)
  // < 0.0 prop was angle of attack is greater than 180 degrees so even angles in thrust dir have an effect
  float propWashAngleOfAttack = 0.5f;
  // multiplier for the final prop wash effect
  float propWashFactor = 1.0f;

  float ambientTemp = 0.0f;

  GpsData gps {};

  //eeprom file name
  uint8_t eepromName[512] = {};
};

//runtime quad parameters - simulation input
struct StateInput{
  float delta = 0.0f;

  // Normalised RC channel values in the range -1.0 to 1.0.
  float rcData[8] {};

  // Open-loop motor PWM override [-1.0, 1.0].
  // When openLoop is non-zero, these values are fed directly to the physics
  // engine, bypassing the Betaflight PID controller.
  float motorPwm[4] = {-1.0f, -1.0f, -1.0f, -1.0f};

  Vec3F position {};
  Vec3F rotation[3] {};

  Vec3F angularVelocity {};
  Vec3F linearVelocity {};

  // length is amplitude per axis
  Vec3F motorImbalance[4] {};

  float gyroBaseNoiseAmp = 0.0f;
  float gyrobaseNoiseFreq = 0.0f;

  float frameHarmonic1Amp = 0.0f;
  float frameHarmonic1Freq = 0.0f;

  float frameHarmonic2Amp = 0.0f;
  float frameHarmonic2Freq = 0.0f;

  float propDamage[4] {};
  float groundEffect[4] {};

  // charged battery voltage
  float vbat = 0.0f;

  // 1 true 0 false
  uint8_t contact = 0;

  // 1: bypass Betaflight PID and use motorPwm[] directly
  uint8_t openLoop = 0;

  // the air's velocity, world (m/s): the tailsitter's aerodynamics and prop inflow see the
  // motion relative to it (the quad physics ignores it)
  Vec3F wind {};

  // 1: keep the quad fixed in space (linear velocity forced to zero each
  // physics step) without bypassing the controller. Used to isolate rate
  // control experiments from ballistic descent and velocity-driven aero
  // moments.
  uint8_t pinVelocity = 0;
};

//simulation output for game
struct StateOutput{
  Vec4F orientation{};
  Vec3F angularVelocity {};
  Vec3F linearVelocity {};

  // motor output signal -1.0 to 1.0
  float motorOutput[4] {};

  // rpm
  float motorRpm[4] {};
  // motor torque
  float motorTorque[4] {};
  // propeller Torque
  float propellerTorque[4] {};
  // net torque
  float netTorque[4] {};
  // thrust in Nm
  float thrust[4] {};
  // amp draw in A
  float motorCurrent[4] {};
  // temperature in deg C
  float motorT[4] {};
  // status
  int32_t motorStatus[4] {};

  // battery voltage in V
  float batteryVoltage;

  // servo outputs in microseconds (BF servo table indices 0..7)
  float servoOutput[8] {};

  // actual elevon deflection in degrees after servo dynamics, {left, right}
  float elevonDeg[2] {};

  // betaflight armed state and disable-flag bitmask (armingDisableFlags_e)
  uint8_t armed = 0U;
  int32_t armingDisableFlags = 0;

  // gyro as seen by the flight controller, deg/s, in FC axes
  // (after board alignment) - diagnostic for axis/sign checks
  float fcGyro[3] {};

  // pidData[FD_*].Sum - roll, pitch, yaw controller outputs
  float fcPidSum[3] {};

  // BF rcCommand roll/pitch/throttle/yaw in native units (deg/s for rates)
  float fcRcCommand[4] {};

  // BF estimated attitude roll/pitch/yaw in degrees (attitude.values/10)
  float fcAttitude[3] {};

  // BF debug[0..7] (debug_mode: e.g. INDI) and the fixed-wing TPA speed estimate (m/s)
  float fcDebug[8] {};
  float fcTpaSpeed = 0.0f;

  // BF rcData channels 0..7 in us after channel mapping
  float fcRcData[8] {};

  // beeper on (1) / off (0)
  uint8_t beep = 0U;

  uint8_t osd[16*30] {};

  // FC clock (us since boot): the blackbox "time" field, so a host log can
  // share its timebase
  uint64_t fcMicros = 0;

  // tailsitter aero diagnostics (aero frame: x forward, y right, z down)
  float airspeed = 0.0f;          // m/s at the CG
  float alphaDeg = 0.0f;
  float betaDeg = 0.0f;
  float aeroForce[3] {};          // N, strip aerodynamics only
  float aeroMoment[3] {};         // N m about the CG, strip aerodynamics only
  float propMoment[3] {};         // N m: thrust arms, reaction torque, gyro
  float elevonMoment[3] {};       // N m: part of aeroMoment due to the
                                  // elevons (aeroMoment minus the same flow
                                  // with both elevons at 0)
  float thrustN[2] {};            // per side {right, left}
  int32_t stalledStrips[2] {};    // strips past stall or in reversed flow,
                                  // {left (y<0), right}
  int32_t numStrips = 0;
};

#endif