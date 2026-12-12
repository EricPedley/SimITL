#pragma once

/**
 * \file wingcfg.h
 * \brief Header-only loader for the tailsitter wing JSON config
 *        (the as_built.json produced by sim/as_built.py).
 *
 * The JSON mirrors the TailsitterInit packet fields plus the shared
 * motor/prop/battery StateInit fields.
 */

#include <string>
#include <filesystem>
#include <algorithm>
#include <cstdlib>
#include <stdexcept>
#include <fmt/format.h>

#include "network/packets.h"
#include "json.h"

inline void loadWingConfigInto(const std::string& path, StateInit& s) {
  auto j = json::parseFile(path);

  s.vehicleType = VehicleTailsitter;

  auto& ts = s.tailsitter;
  ts.mass             = (float)j.get("mass").asNumber(0.08);
  ts.cgX              = (float)j.get("cgX").asNumber(0.0);
  ts.cgZ              = (float)j.get("cgZ").asNumber(0.0);

  if (j.has("inertia")) {
    auto I = j.get("inertia");
    ts.inertia[0] = (float)I.get("xx").asNumber(0.0);
    ts.inertia[1] = (float)I.get("yy").asNumber(0.0);
    ts.inertia[2] = (float)I.get("zz").asNumber(0.0);
    ts.inertia[3] = (float)I.get("xy").asNumber(0.0);
    ts.inertia[4] = (float)I.get("xz").asNumber(0.0);
    ts.inertia[5] = (float)I.get("yz").asNumber(0.0);
  }

  ts.span             = (float)j.get("span").asNumber(0.33);
  ts.rootChord        = (float)j.get("rootChord").asNumber(0.15);
  ts.tipChord         = (float)j.get("tipChord").asNumber(0.08);
  ts.rootHalfWidth    = (float)j.get("rootHalfWidth").asNumber(0.005);
  ts.leSweepDeg       = (float)j.get("leSweepDeg").asNumber(0.0);
  ts.sweepC4Deg       = (float)j.get("quarterChordSweepDeg").asNumber(0.0);
  ts.twistTipDeg      = (float)j.get("twistTipDeg").asNumber(0.0);
  ts.twistExponent    = (float)j.get("twistExponent").asNumber(1.0);
  ts.camberBlendExponent = (float)j.get("camberBlendExponent").asNumber(1.0);
  ts.thicknessRatioRoot = (float)j.get("thicknessRatioRoot").asNumber(0.09);
  ts.thicknessRatioTip  = (float)j.get("thicknessRatioTip").asNumber(0.09);
  ts.twistRootDeg     = (float)j.get("twistRootDeg").asNumber(0.0);
  ts.zTip             = (float)j.get("tipZ").asNumber(0.0);
  // straight-line defaults for a wing without a break (see sim/wing_config.py Params)
  ts.twistBreakDeg    = ts.twistRootDeg + (ts.twistTipDeg - ts.twistRootDeg) * powf(0.5f, ts.twistExponent);
  ts.zBreak           = 0.5f * ts.zTip;

  if (j.has("camber")) {
    auto c = j.get("camber");
    ts.camberA1Root = (float)c.get("a1Root").asNumber(0.0);
    ts.camberA2Root = (float)c.get("a2Root").asNumber(0.0);
    ts.camberA1Tip  = (float)c.get("a1Tip").asNumber(ts.camberA1Root);
    ts.camberA2Tip  = (float)c.get("a2Tip").asNumber(ts.camberA2Root);
  }

  if (j.has("break")) {
    auto b = j.get("break");
    ts.hasBreak = 1;
    ts.breakT              = (float)b.get("t").asNumber(0.5);
    const float tb = ts.breakT;
    const float tbb = powf(tb, ts.camberBlendExponent);
    ts.breakChord          = (float)b.get("chord").asNumber(ts.rootChord + (ts.tipChord - ts.rootChord) * tb);
    ts.thicknessRatioBreak = (float)b.get("thicknessRatio").asNumber(
        ts.thicknessRatioRoot + (ts.thicknessRatioTip - ts.thicknessRatioRoot) * tb);
    ts.camberA1Break       = (float)b.get("a1").asNumber(ts.camberA1Root + (ts.camberA1Tip - ts.camberA1Root) * tbb);
    ts.camberA2Break       = (float)b.get("a2").asNumber(ts.camberA2Root + (ts.camberA2Tip - ts.camberA2Root) * tbb);
    ts.leSweepOuterDeg     = (float)b.get("leSweepOuterDeg").asNumber(ts.leSweepDeg);
    ts.sweepC4OuterDeg     = (float)b.get("quarterChordSweepOuterDeg").asNumber(ts.sweepC4Deg);
    ts.twistBreakDeg       = (float)b.get("twistDeg").asNumber(
        ts.twistRootDeg + (ts.twistTipDeg - ts.twistRootDeg) * powf(tb, ts.twistExponent));
    ts.zBreak              = (float)b.get("z").asNumber(0.0);
  }

  ts.xHinge           = (float)j.get("xHinge").asNumber(0.78);
  ts.xHingeOuter      = (float)j.get("xHingeOuter").asNumber(ts.xHinge);
  ts.elevonInboardY   = (float)j.get("elevonInboardY").asNumber(0.0);
  ts.elevonOutboardY  = (float)j.get("elevonOutboardY").asNumber(0.15);
  ts.elevonMaxDeg     = (float)j.get("elevonMaxDeg").asNumber(30.0);

  if (j.has("hinge")) {
    auto h = j.get("hinge");
    ts.hingePointL = h.get("pointL").asVec3();
    ts.hingeAxisL  = h.get("axisL").asVec3();
    ts.hingePointR = h.get("pointR").asVec3();
    ts.hingeAxisR  = h.get("axisR").asVec3();
  }

  ts.motorY           = (float)j.get("motorY").asNumber(0.036);
  ts.motorXAft        = (float)j.get("motorXAft").asNumber(-0.04);
  ts.motorZ           = (float)j.get("motorZ").asNumber(0.0);
  if (j.has("motorSpinDir")) {
    auto d = j.get("motorSpinDir");
    // prop spin direction about +x_a, per side
    ts.motorSpinDir[0] = (int32_t)d.get("right").asNumber(1.0);
    ts.motorSpinDir[1] = (int32_t)d.get("left").asNumber(-1.0);
  }
  ts.yawAuthorityScale = (float)j.get("yawAuthorityScale").asNumber(ts.yawAuthorityScale);
  ts.thrustScale      = (float)j.get("thrustScale").asNumber(1.0);
  ts.avionicsCurrent  = (float)j.get("avionicsCurrent").asNumber(0.0);

  if (j.has("aero")) {
    auto a = j.get("aero");
    ts.clMaxBase      = (float)a.get("clMaxBase").asNumber(ts.clMaxBase);
    ts.clMaxCamberGain= (float)a.get("clMaxCamberGain").asNumber(ts.clMaxCamberGain);
    ts.clMaxTcGain    = (float)a.get("clMaxTcGain").asNumber(ts.clMaxTcGain);
    ts.clMaxTcRef     = (float)a.get("clMaxTcRef").asNumber(ts.clMaxTcRef);
    ts.clMaxReGain    = (float)a.get("clMaxReGain").asNumber(ts.clMaxReGain);
    ts.clMaxReRef     = (float)a.get("clMaxReRef").asNumber(ts.clMaxReRef);
    ts.clMaxCeiling   = (float)a.get("clMaxCeiling").asNumber(ts.clMaxCeiling);
    ts.flapEffectiveness = (float)a.get("flapEffectiveness").asNumber(ts.flapEffectiveness);
    ts.flapStallDeg   = (float)a.get("flapStallDeg").asNumber(ts.flapStallDeg);
    ts.flapSaturationDeg = (float)a.get("flapSaturationDeg").asNumber(ts.flapSaturationDeg);
    ts.flapClmaxKeep  = (float)a.get("flapClmaxKeep").asNumber(ts.flapClmaxKeep);
    ts.flapPostFadeDeg = (float)a.get("flapPostFadeDeg").asNumber(ts.flapPostFadeDeg);
    ts.slipstreamDevelopment = (float)a.get("slipstreamDevelopment").asNumber(ts.slipstreamDevelopment);
    ts.slipstreamWidthFactor = (float)a.get("slipstreamWidthFactor").asNumber(ts.slipstreamWidthFactor);
    ts.cd0            = (float)a.get("cd0").asNumber(ts.cd0);
    ts.cd0FormFactor  = (float)a.get("cd0FormFactor").asNumber(ts.cd0FormFactor);
    ts.cd0TcRef       = (float)a.get("cd0TcRef").asNumber(ts.cd0TcRef);
    ts.flapDragK      = (float)a.get("flapDragK").asNumber(ts.flapDragK);
    ts.cdInduced      = (float)a.get("cdInduced").asNumber(ts.cdInduced);
    ts.cdmaxViterna   = (float)a.get("cdmaxViterna").asNumber(ts.cdmaxViterna);
    ts.numStrips      = a.get("numStrips").asInt(ts.numStrips);
    ts.liftCutoffSweepDeg = (float)a.get("liftCutoffSweepDeg").asNumber(ts.liftCutoffSweepDeg);
    ts.parasiteCdA    = (float)a.get("parasiteCdA").asNumber(ts.parasiteCdA);
    ts.bodySideCdA    = (float)a.get("bodySideCdA").asNumber(ts.bodySideCdA);
    ts.bodySideX      = (float)a.get("bodySideX").asNumber(ts.bodySideX);
    ts.bodySideZ      = (float)a.get("bodySideZ").asNumber(ts.bodySideZ);
  }
  // "fins": {"<name>": {"x": m fwd of CG, "y": m right of CG, "z": m below
  //                     CG, "area": m^2, "aspect": h^2/S}, ...}  (at most four)
  if (j.has("fins")) {
    ts.numFins = 0;
    for (auto& m : j.get("fins").members) {
      if (ts.numFins >= 4) break;
      const int i = ts.numFins++;
      ts.finX[i]      = (float)m.second.get("x").asNumber(0.0);
      ts.finY[i]      = (float)m.second.get("y").asNumber(0.0);
      ts.finZ[i]      = (float)m.second.get("z").asNumber(0.0);
      ts.finArea[i]   = (float)m.second.get("area").asNumber(0.0);
      ts.finAspect[i] = (float)m.second.get("aspect").asNumber(1.0);
    }
  }
  // "winglet": {"numStrips": n, "stations": {"0": {"u", "y", "z", "le",
  //             "chord", "tc", "a1", "a2", "twistDeg"}, "1": ...}}, in order
  //             (an object: the parser has no arrays; sim/wing_config.py)
  if (j.has("winglet")) {
    auto wl = j.get("winglet");
    ts.wingletStrips = wl.get("numStrips").asInt(6);
    ts.wingletStations = 0;
    if (wl.has("stations")) {
      for (auto& m : wl.get("stations").members) {
        const auto& st = m.second;
        if (ts.wingletStations >= TailsitterInit::MAX_WINGLET_STATIONS) break;
        const int i = ts.wingletStations++;
        ts.wingletU[i]        = (float)st.get("u").asNumber(0.0);
        ts.wingletY[i]        = (float)st.get("y").asNumber(0.0);
        ts.wingletZ[i]        = (float)st.get("z").asNumber(0.0);
        ts.wingletLe[i]       = (float)st.get("le").asNumber(0.0);
        ts.wingletChord[i]    = (float)st.get("chord").asNumber(0.0);
        ts.wingletTc[i]       = (float)st.get("tc").asNumber(0.1);
        ts.wingletA1[i]       = (float)st.get("a1").asNumber(0.0);
        ts.wingletA2[i]       = (float)st.get("a2").asNumber(0.0);
        ts.wingletTwistDeg[i] = (float)st.get("twistDeg").asNumber(0.0);
      }
    }
    if (ts.wingletStations < 2) ts.wingletStations = 0;
  }
  ts.propDiameter     = (float)j.get("propDiameter").asNumber(ts.propDiameter);
  ts.propStoppedCd    = (float)j.get("propStoppedCd").asNumber(ts.propStoppedCd);

  if (j.has("servo")) {
    auto sv = j.get("servo");
    ts.servoIndex[0]  = sv.get("indexL").asInt(ts.servoIndex[0]);
    ts.servoIndex[1]  = sv.get("indexR").asInt(ts.servoIndex[1]);
    ts.servoCenterUs  = (float)sv.get("centerUs").asNumber(ts.servoCenterUs);
    ts.servoDegPerUs  = (float)sv.get("degPerUs").asNumber(ts.servoDegPerUs);
    ts.servoSign[0]   = (float)sv.get("signL").asNumber(ts.servoSign[0]);
    ts.servoSign[1]   = (float)sv.get("signR").asNumber(ts.servoSign[1]);
    ts.servoTauSec    = (float)sv.get("tauSec").asNumber(ts.servoTauSec);
    ts.servoRateDps   = (float)sv.get("rateDps").asNumber(ts.servoRateDps);
    ts.servoMinUs     = (float)sv.get("minUs").asNumber(ts.servoMinUs);
    ts.servoMaxUs     = (float)sv.get("maxUs").asNumber(ts.servoMaxUs);
  }

  if (j.has("motorIndex")) {
    auto mi = j.get("motorIndex");
    ts.motorIndex[0] = mi.get("right").asInt(ts.motorIndex[0]);
    ts.motorIndex[1] = mi.get("left").asInt(ts.motorIndex[1]);
  }

  ts.fcYawDeg         = (float)j.get("fcYawDeg").asNumber(ts.fcYawDeg);

  // ---- shared propulsion / battery fields --------------------------------
  if (j.has("motor")) {
    auto m = j.get("motor");
    const float kv = (float)m.get("kv").asNumber(21000.0);
    s.motorKV[0] = kv;  s.motorKV[1] = kv;
    s.motorKV[2] = kv;  s.motorKV[3] = kv;
    const float r = (float)m.get("r").asNumber(0.07);
    s.motorR[0] = r; s.motorR[1] = r; s.motorR[2] = r; s.motorR[3] = r;
    const float i0 = (float)m.get("i0").asNumber(0.8);
    s.motorI0[0] = i0; s.motorI0[1] = i0; s.motorI0[2] = i0; s.motorI0[3] = i0;
    s.motorRth  = (float)m.get("rth").asNumber(35.0);
    s.motorCth  = (float)m.get("cth").asNumber(2.5);
    s.motorMaxT = (float)m.get("maxT").asNumber(180.0);
  }

  if (j.has("propeller")) {
    auto p = j.get("propeller");
    s.propBladeCount   = (uint8_t)p.get("bladeCount").asInt(3);
    s.propMaxRpm       = (float)p.get("maxRpm").asNumber(30000.0);
    s.propAFactor      = (float)p.get("aFactor").asNumber(5.3e-10);
    s.propTorqueFactor = (float)p.get("torqueFactor").asNumber(6.6e-3);
    s.propInertia      = (float)p.get("inertia").asNumber(1.15e-7);
    s.propThrustFactor = p.get("thrustFactor").asVec3();
    if (p.has("ct") && p.has("cp")) {   // {x, y, z} = c0, c1, c2 (no arrays here)
      ts.hasPropCoeffs = 1;
      const Vec3F ct = p.get("ct").asVec3(), cp = p.get("cp").asVec3();
      ts.propCt[0] = ct.x; ts.propCt[1] = ct.y; ts.propCt[2] = ct.z;
      ts.propCp[0] = cp.x; ts.propCp[1] = cp.y; ts.propCp[2] = cp.z;
    }
  }

  if (j.has("battery")) {
    auto b = j.get("battery");
    s.maxVoltageSag        = (float)b.get("maxVoltageSag").asNumber(0.3);
    s.quadBatCellCount     = (uint8_t)b.get("cellCount").asInt(1);
    s.quadBatCapacityCharged = (float)b.get("capacityCharged").asNumber(480.0);
    s.quadBatCapacity        = (float)b.get("capacity").asNumber(480.0);
    // the resistive model (sim/battery_fit.py): "internalResistance",
    // "polarizationResistance", "polarizationTau", and "ocv": {"0": {"mAh",
    // "v"}, "1": ...} (an object: the parser has no arrays), per cell
    ts.batR0  = (float)b.get("internalResistance").asNumber(0.0);
    ts.batR1  = (float)b.get("polarizationResistance").asNumber(0.0);
    ts.batTau = (float)b.get("polarizationTau").asNumber(1.0);
    ts.batOcvN = 0;
    if (b.has("ocv")) {
      for (auto& m : b.get("ocv").members) {
        const int i = std::atoi(m.first.c_str());
        if (i < 0 || i >= TailsitterInit::MAX_OCV_POINTS) continue;
        ts.batOcvMah[i] = (float)m.second.get("mAh").asNumber(0.0);
        ts.batOcvV[i]   = (float)m.second.get("v").asNumber(0.0);
        ts.batOcvN = std::max(ts.batOcvN, i + 1);
      }
    }
  }

  s.ambientTemp = (float)j.get("ambientTemp").asNumber(25.0);

  // eeprom name
  std::string eeprom = j.get("eepromName").asString();
  if (!eeprom.empty()) {
    std::fill(s.eepromName, s.eepromName + 512, 0);
    memcpy(s.eepromName, eeprom.c_str(),
           std::min(eeprom.size(), (size_t)511));
    s.eepromName[511] = '\0';
  }
}
