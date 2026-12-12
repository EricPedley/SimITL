#include "tailsitter.h"
#include <fmt/format.h>
#include <cassert>

namespace SimITL{
  #ifndef M_PI
  #define M_PI 3.14159265358979
  #endif

  const auto TS_RHO = 1.225f;   // kg/m^3
  const auto TS_MU  = 1.81e-5f; // Pa.s
  // a strip's hinge chord fraction is held inside these, so neither side of
  // the hinge loses its lattice panels (sim/wing_jax.XH_MIN, XH_MAX)
  const auto TS_XH_MIN = 0.05f, TS_XH_MAX = 0.95f;
  const auto TS_G   = 9.81f;    // m/s^2

  // sim body (x=port, y=dorsal, z=nose) <-> aerospace (x fwd, y right, z down):
  //   x_a = z_s,  y_a = -x_s,  z_a = -y_s
  static const mat3 SIM_TO_AERO = {
    vec3{ 0.0f, 0.0f, 1.0f},
    vec3{-1.0f, 0.0f, 0.0f},
    vec3{ 0.0f,-1.0f, 0.0f},
  };
  // aero -> sim is the transpose

  static void matInv(const float m[9], float inv[9]){
    const float det =
        m[0]*(m[4]*m[8] - m[5]*m[7])
      - m[1]*(m[3]*m[8] - m[5]*m[6])
      + m[2]*(m[3]*m[7] - m[4]*m[6]);
    const float id = 1.0f / det;
    inv[0] =  (m[4]*m[8] - m[5]*m[7]) * id;
    inv[1] = -(m[1]*m[8] - m[2]*m[7]) * id;
    inv[2] =  (m[1]*m[5] - m[2]*m[4]) * id;
    inv[3] = -(m[3]*m[8] - m[5]*m[6]) * id;
    inv[4] =  (m[0]*m[8] - m[2]*m[6]) * id;
    inv[5] = -(m[0]*m[5] - m[2]*m[3]) * id;
    inv[6] =  (m[3]*m[7] - m[4]*m[6]) * id;
    inv[7] = -(m[0]*m[7] - m[1]*m[6]) * id;
    inv[8] =  (m[0]*m[4] - m[1]*m[3]) * id;
  }

  static vec3 matVec(const float m[9], const vec3& v){
    return {m[0]*v[0] + m[1]*v[1] + m[2]*v[2],
            m[3]*v[0] + m[4]*v[1] + m[5]*v[2],
            m[6]*v[0] + m[7]*v[1] + m[8]*v[2]};
  }

  bool TailsitterPhysics::checkSimState(){
    return mSimState != nullptr;
  }

  void TailsitterPhysics::setSimState(SimState* state){
    mSimState = state;
  }

  void TailsitterPhysics::initState(const StateInit& state){
    memcpy((void*)&(mSimState->stateInit), (const void*)(&state), sizeof(StateInit));

    mSimState->batteryState.batVoltage = 0.1f;
    mSimState->batteryState.batVoltageSag = 0.1f;
    mSimState->batteryState.batCapacity = mSimState->stateInit.quadBatCapacityCharged;

    const auto& ts = mSimState->stateInit.tailsitter;

    // inertia tensor (row-major): {Ixx,Iyy,Izz,Ixy,Ixz,Iyz}
    mInertia[0] = ts.inertia[0]; mInertia[1] = -ts.inertia[3]; mInertia[2] = -ts.inertia[4];
    mInertia[3] = -ts.inertia[3]; mInertia[4] = ts.inertia[1]; mInertia[5] = -ts.inertia[5];
    mInertia[6] = -ts.inertia[4]; mInertia[7] = -ts.inertia[5]; mInertia[8] = ts.inertia[2];
    matInv(mInertia, mInvInertia);

    // wing area / aspect ratio, same construction as airfoil_model.planform
    const float semi = 0.5f * ts.span;
    const float f0 = clamp(ts.rootHalfWidth / semi, 0.0f, 1.0f);
    const float spanRoot = f0 * semi;
    const float spanTaper = semi - spanRoot;
    const float areaRoot = ts.rootChord * spanRoot;
    const float areaTaper = ts.hasBreak
      ? 0.5f * (ts.rootChord + ts.breakChord) * ts.breakT * spanTaper
        + 0.5f * (ts.breakChord + ts.tipChord) * (1.0f - ts.breakT) * spanTaper
      : 0.5f * (ts.rootChord + ts.tipChord) * spanTaper;
    mWingArea = 2.0f * (areaRoot + areaTaper);
    mAspectRatio = (mWingArea > 1e-9f) ? ts.span * ts.span / mWingArea : 4.0f;
    mCdmax = (ts.cdmaxViterna > 0.0f) ? ts.cdmaxViterna
                                    : std::min(1.11f + 0.018f * mAspectRatio, 2.0f);

    mServoDeg[0] = 0.0f;
    mServoDeg[1] = 0.0f;

    buildStrips();
  }

  // piecewise linear in u through (0, root), (ub, brk), (1, tip)
  // fraction of a strip of width dy centred at ay inside [lo, hi]: the elevon's
  // ends and the wash's edges fall inside strips (sim/wing_jax.py span_cover)
  static float spanCover(float ay, float dy, float lo, float hi){
    const float y0 = ay - 0.5f * dy;
    return clamp((hi - y0) / dy, 0.0f, 1.0f) - clamp((lo - y0) / dy, 0.0f, 1.0f);
  }

  static void stripFrame(float lam, float gam, float side, vec3& sHat, vec3& zDown, vec3& cFlat);

  static float piecewise(float u, float ub, float root, float brk, float tip){
    if (u > ub) return brk + (tip - brk) * (u - ub) / std::max(1.0f - ub, 1e-9f);
    return root + (brk - root) * u / std::max(ub, 1e-9f);
  }

  void TailsitterPhysics::buildStrips(){
    const auto& ts = mSimState->stateInit.tailsitter;
    mStrips.clear();

    const int n = std::max(3, ts.numStrips | 1); // odd: a strip on centreline
    const float semi = 0.5f * ts.span;
    const float f0 = clamp(ts.rootHalfWidth / semi, 0.0f, 1.0f);
    const float sweep = ts.leSweepDeg * float(M_PI) / 180.0f;
    const float dy = ts.span / n;
    // The hinge: straight in plan from xHinge of the chord at the elevon's
    // inboard end to xHingeOuter at its outboard end (sim/wing_jax.strips).
    // Each strip's elevon is what lies behind it there; a strip off the
    // elevon takes the nearer end's fraction (it only places its lattice's
    // panel edge).
    float hxIn, tanH;
    {
      float cIn, leIn, cOut, leOut, z;
      loft(ts.elevonInboardY, cIn, leIn, z);
      loft(ts.elevonOutboardY, cOut, leOut, z);
      hxIn = leIn + ts.xHinge * cIn;
      tanH = (leOut + ts.xHingeOuter * cOut - hxIn)
           / std::max(ts.elevonOutboardY - ts.elevonInboardY, 1e-9f);
    }
    const float hingeSweep = atanf(tanH);

    for (int i = 0; i < n; i++){
      Strip s{};
      s.y = -semi + (i + 0.5f) * dy;
      s.dy = dy;
      const float f = fabsf(s.y) / semi;
      // taper fraction: 0 across the centre strip, linear to the tip
      const float t = clamp((f - f0) / std::max(1.0f - f0, 1e-9f), 0.0f, 1.0f);
      const float tc = powf(t, ts.camberBlendExponent);
      const float sweepC4 = ts.sweepC4Deg * float(M_PI) / 180.0f;
      if (!ts.hasBreak){
        s.chord = ts.rootChord + (ts.tipChord - ts.rootChord) * t;
        s.tc = ts.thicknessRatioRoot + (ts.thicknessRatioTip - ts.thicknessRatioRoot) * t;
        s.leX = tanf(sweep) * std::max(fabsf(s.y) - ts.rootHalfWidth, 0.0f);
        // camber and twist blend root->tip by t^n: n = 1 is linear, larger
        // concentrates the tip's section and washout outboard
        s.a1 = ts.camberA1Root + (ts.camberA1Tip - ts.camberA1Root) * tc;
        s.a2 = ts.camberA2Root + (ts.camberA2Tip - ts.camberA2Root) * tc;
        s.lam = sweepC4;
      } else {
        // two tapered panels, root -> break -> tip, each linear; camber
        // blends by t^n with the break at breakT^n on that scale
        const float tb = ts.breakT;
        const float tbb = powf(tb, ts.camberBlendExponent);
        const bool outer = t > tb;
        s.chord = piecewise(t, tb, ts.rootChord, ts.breakChord, ts.tipChord);
        s.tc = piecewise(t, tb, ts.thicknessRatioRoot, ts.thicknessRatioBreak, ts.thicknessRatioTip);
        const float yt = std::max(fabsf(s.y) - ts.rootHalfWidth, 0.0f);
        const float yb = tb * (semi - ts.rootHalfWidth);
        s.leX = tanf(sweep) * std::min(yt, yb)
              + tanf(ts.leSweepOuterDeg * float(M_PI) / 180.0f) * std::max(yt - yb, 0.0f);
        s.a1 = piecewise(tc, tbb, ts.camberA1Root, ts.camberA1Break, ts.camberA1Tip);
        s.a2 = piecewise(tc, tbb, ts.camberA2Root, ts.camberA2Break, ts.camberA2Tip);
        s.lam = outer ? ts.sweepC4OuterDeg * float(M_PI) / 180.0f : sweepC4;
      }
      s.lamHinge = hingeSweep;
      {
        const float ah = clamp(fabsf(s.y), ts.elevonInboardY, ts.elevonOutboardY);
        float c, le, z;
        loft(ah, c, le, z);
        s.xh = clamp((hxIn + tanH * (ah - ts.elevonInboardY) - le) / std::max(c, 1e-9f),
                     TS_XH_MIN, TS_XH_MAX);
      }
      if (fabsf(s.y) <= ts.rootHalfWidth) s.lam = 0.0f;
      // incidence root -> break -> tip on the t^n scale (with no break, the
      // break defaults onto that line, so this is the plain t^n twist), and
      // the leading-edge height and dihedral, root -> break -> tip in t
      {
        const float tb = ts.hasBreak ? ts.breakT : 0.5f;
        const float tw = piecewise(powf(t, ts.twistExponent), powf(tb, ts.twistExponent),
                                   ts.twistRootDeg, ts.twistBreakDeg, ts.twistTipDeg);
        s.twist = tw * float(M_PI) / 180.0f;
        s.zUp = piecewise(t, tb, 0.0f, ts.zBreak, ts.zTip);
        const float semiT = semi - ts.rootHalfWidth;
        const float yb = tb * semiT;
        s.gam = (t > tb) ? atan2f(ts.zTip - ts.zBreak, std::max(semiT - yb, 1e-9f))
                         : atan2f(ts.zBreak, std::max(yb, 1e-9f));
        if (fabsf(s.y) <= ts.rootHalfWidth) s.gam = 0.0f;
      }
      // a panel swept past the cutoff is drag and mass, not wing: lift,
      // circulation and moment fade to zero over +-5 deg (wing_jax.lift_scale)
      s.lift = clamp((ts.liftCutoffSweepDeg + 5.0f - fabsf(s.lam) * 180.0f / float(M_PI))
                     / 10.0f, 0.0f, 1.0f);
      s.xLift = s.leX + 0.25f * s.chord;
      if (fabsf(s.y) <= ts.rootHalfWidth){
        // the centre strip lifts only where its chord overlaps the first
        // lifting section outboard (wing_jax.strips): the root while the
        // inner panel lifts, the break once it is past the cutoff -- a nose
        // or pod ahead of the wing is body, not wing
        const float rc = ts.rootChord;
        const float lfIn = clamp((ts.liftCutoffSweepDeg + 5.0f - fabsf(ts.sweepC4Deg)) / 10.0f,
                                 0.0f, 1.0f);
        const float tb = ts.hasBreak ? ts.breakT : 0.5f;
        const float bc = ts.hasBreak ? ts.breakChord
                                     : ts.rootChord + (ts.tipChord - ts.rootChord) * tb;
        const float bLe = tanf(sweep) * tb * (semi - ts.rootHalfWidth);
        const float lap = clamp(std::min(rc, bLe + bc) - std::max(0.0f, bLe), 0.0f, rc);
        s.lift = lfIn + (1.0f - lfIn) * lap / std::max(rc, 1e-9f);
        s.xLift = (lfIn * 0.25f * rc + (1.0f - lfIn) * (std::max(0.0f, bLe) + 0.25f * lap))
                / std::max(s.lift, 1e-9f);
      }
      const float ay = fabsf(s.y);
      s.flapFrac = spanCover(ay, dy, ts.elevonInboardY, ts.elevonOutboardY);
      s.flapSide = (s.flapFrac > 0.0f) ? (s.y < 0.0f ? 0 : 1) : -1;
      const float side = (s.y > 0.0f) ? 1.0f : -1.0f;
      stripFrame(s.lam, s.gam, side, s.sHat, s.zDown, s.cFlat);
      s.ds = s.dy / cosf(s.gam);
      {
        const float tl = tanf(s.lam), tg = tanf(s.gam);
        s.kLen = sqrtf(1.0f + tl * tl + tg * tg) * cosf(s.gam);
      }
      s.wing = true;
      s.side = side;
      mStrips.push_back(s);
    }
    // the winglets' strips, right then left, inboard to outboard: frames
    // from the curve, so a fin at 90 deg needs no tangent of its dihedral
    if (ts.wingletStations >= 2){
      const int m = std::max(1, ts.wingletStrips);
      const float L = ts.wingletU[ts.wingletStations - 1];
      for (float side : {1.0f, -1.0f}){
        for (int k = 0; k < m; k++){
          Strip s{};
          s.u0 = L * k / m; s.u1 = L * (k + 1) / m; s.uc = 0.5f * (s.u0 + s.u1);
          s.side = side;
          float g[8];
          wingletLoft(s.uc, g);
          s.chord = g[0]; s.leX = g[1]; s.y = side * g[2]; s.zUp = g[3];
          s.tc = g[4]; s.a1 = g[5]; s.a2 = g[6]; s.twist = g[7];
          double p0[3], p1[3];
          wingletPoint(s.u0, side, 0.25, p0);
          wingletPoint(s.u1, side, 0.25, p1);
          const vec3 d{float(p1[0] - p0[0]), float(p1[1] - p0[1]), float(p1[2] - p0[2])};
          const float nd = sqrtf(dot(d, d));
          s.sHat = d * (1.0f / nd);
          const float hyz = sqrtf(s.sHat[1] * s.sHat[1] + s.sHat[2] * s.sHat[2]);
          s.zDown = vec3{0.0f, -s.sHat[2], s.sHat[1]} * (side / hyz);
          s.cFlat = cross(s.sHat, s.zDown) * side;
          s.ds = sqrtf(d[1] * d[1] + d[2] * d[2]);
          s.kLen = nd / s.ds;
          s.dy = fabsf(d[1]);
          s.lam = atan2f(-s.sHat[0], hyz);
          s.lamHinge = s.lam;
          s.xh = ts.xHinge;
          s.gam = atan2f(-d[2], fabsf(d[1]));
          s.lift = clamp((ts.liftCutoffSweepDeg + 5.0f - fabsf(s.lam) * 180.0f / float(M_PI))
                         / 10.0f, 0.0f, 1.0f);
          s.xLift = s.leX + 0.25f * s.chord;
          s.flapFrac = 0.0f;
          s.flapSide = -1;
          s.wing = false;
          mStrips.push_back(s);
        }
      }
    }
    buildLattice();
  }

  // the right winglet at u, linear between its stations: chord, le, y, z,
  // tc, a1, a2, twist (rad)
  void TailsitterPhysics::wingletLoft(float u, float out[8]) const {
    const auto& ts = mSimState->stateInit.tailsitter;
    const int ns = ts.wingletStations;
    const float* col[8] = {ts.wingletChord, ts.wingletLe, ts.wingletY, ts.wingletZ,
                           ts.wingletTc, ts.wingletA1, ts.wingletA2, ts.wingletTwistDeg};
    int i = 0;
    while (i < ns - 2 && u > ts.wingletU[i + 1]) i++;
    const float du = ts.wingletU[i + 1] - ts.wingletU[i];
    const float f = clamp(du > 0.0f ? (u - ts.wingletU[i]) / du : 0.0f, 0.0f, 1.0f);
    for (int k = 0; k < 8; k++) out[k] = col[k][i] + (col[k][i + 1] - col[k][i]) * f;
    out[7] *= float(M_PI) / 180.0f;
  }

  // aero point about the CG, xi along the winglet's chord at u
  void TailsitterPhysics::wingletPoint(float u, float side, double xi, double out[3]) const {
    const auto& ts = mSimState->stateInit.tailsitter;
    float g[8];
    wingletLoft(u, g);
    out[0] = ts.cgX - (g[1] + xi * g[0]);
    out[1] = side * g[2];
    out[2] = ts.cgZ - g[3];
  }

  // (chord, leading edge m aft of the root LE, LE height m up) at |y| = ay,
  // lofted the way buildStrips lofts the strips
  void TailsitterPhysics::loft(float ay, float& chord, float& le, float& zUp) const {
    const auto& ts = mSimState->stateInit.tailsitter;
    const float semi = 0.5f * ts.span;
    const float f0 = clamp(ts.rootHalfWidth / semi, 0.0f, 1.0f);
    const float t = clamp((ay / semi - f0) / std::max(1.0f - f0, 1e-9f), 0.0f, 1.0f);
    const float sweep = ts.leSweepDeg * float(M_PI) / 180.0f;
    const float yt = std::max(ay - ts.rootHalfWidth, 0.0f);
    if (!ts.hasBreak){
      chord = ts.rootChord + (ts.tipChord - ts.rootChord) * t;
      le = tanf(sweep) * yt;
    } else {
      const float yb = ts.breakT * (semi - ts.rootHalfWidth);
      chord = piecewise(t, ts.breakT, ts.rootChord, ts.breakChord, ts.tipChord);
      le = tanf(sweep) * std::min(yt, yb)
         + tanf(ts.leSweepOuterDeg * float(M_PI) / 180.0f) * std::max(yt - yb, 0.0f);
    }
    zUp = piecewise(t, ts.hasBreak ? ts.breakT : 0.5f, 0.0f, ts.zBreak, ts.zTip);
  }

  // velocity at p from a unit vortex segment a -> b (Biot-Savart, right-hand
  // rule), zero on the segment's line
  static void segmentVel(const double p[3], const double a[3], const double b[3], double out[3]){
    const double r1[3] = {p[0] - a[0], p[1] - a[1], p[2] - a[2]};
    const double r2[3] = {p[0] - b[0], p[1] - b[1], p[2] - b[2]};
    const double r0[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    const double cx[3] = {r1[1] * r2[2] - r1[2] * r2[1], r1[2] * r2[0] - r1[0] * r2[2],
                          r1[0] * r2[1] - r1[1] * r2[0]};
    const double c2 = cx[0] * cx[0] + cx[1] * cx[1] + cx[2] * cx[2];
    const double n1 = sqrt(r1[0] * r1[0] + r1[1] * r1[1] + r1[2] * r1[2]);
    const double n2 = sqrt(r2[0] * r2[0] + r2[1] * r2[1] + r2[2] * r2[2]);
    out[0] = out[1] = out[2] = 0.0;
    if (c2 < 1e-14 || n1 < 1e-9 || n2 < 1e-9) return;
    double k = 0.0;
    for (int i = 0; i < 3; i++) k += r0[i] * (r1[i] / n1 - r2[i] / n2);
    k /= 4.0 * M_PI * c2;
    for (int i = 0; i < 3; i++) out[i] = cx[i] * k;
  }

  // The strip's untwisted section frame: s-hat along the c/4 line outboard,
  // the normal (down) perpendicular to it and to body x, the chord both
  static void stripFrame(float lam, float gam, float side, vec3& sHat, vec3& zDown, vec3& cFlat){
    const float tl = tanf(lam), tg = tanf(gam);
    sHat = vec3{-tl, side, -tg} * (1.0f / sqrtf(1.0f + tl * tl + tg * tg));
    const float nyz = sqrtf(sHat[1] * sHat[1] + sHat[2] * sHat[2]);
    zDown = vec3{0.0f, -sHat[2], sHat[1]} * (side / nyz);
    cFlat = cross(sHat, zDown) * side;
  }

  // The vortex lattice (sim/wing_jax.py _lattice): VLM_CHORD horseshoes per
  // strip, the elevon hinge a panel edge, bound legs at the panel quarter
  // chord, flow tangency at three quarters, legs trailing along -x.  The
  // influence matrix (on each strip's untwisted normal) depends only on the
  // planform, so it is inverted here, once, in double precision; a physics
  // step is then matrix-vector products.
  void TailsitterPhysics::buildLattice(){
    const auto& ts = mSimState->stateInit.tailsitter;
    const int n = (int)mStrips.size();
    const int N = n * VLM_CHORD;
    // each strip's chord stations, the hinge a panel edge: bound legs and
    // flow-tangency points
    auto stations = [](double xh, double* xb, double* xc){
      double edges[VLM_CHORD + 1];
      for (int k = 0; k <= VLM_FRONT; k++) edges[k] = xh * k / double(VLM_FRONT);
      for (int k = 1; k <= VLM_AFT; k++)
        edges[VLM_FRONT + k] = xh + (1.0 - xh) * k / double(VLM_AFT);
      for (int k = 0; k < VLM_CHORD; k++){
        const double d = edges[k + 1] - edges[k];
        xb[k] = edges[k] + 0.25 * d;
        xc[k] = edges[k] + 0.75 * d;
      }
    };
    double xb[VLM_CHORD], xc[VLM_CHORD];
    auto pt = [&](float y, double xi, double out[3]){
      float c, le, z;
      loft(fabsf(y), c, le, z);
      out[0] = ts.cgX - (le + xi * c);
      out[1] = y;
      out[2] = ts.cgZ - z;
    };
    std::vector<double> A(3 * N), B(3 * N), P(3 * N), Na(3 * N), TEa(3 * N), TEb(3 * N);
    mVlmP.assign(N, vec3{0, 0, 0});
    mVlmSlope.assign(N, 0.0f);
    mVlmFlap.assign(N, 0);
    for (int i = 0; i < n; i++){
      const Strip& s = mStrips[i];
      stations(s.xh, xb, xc);
      for (int k = 0; k < VLM_CHORD; k++){
        const int j = i * VLM_CHORD + k;
        if (s.wing){
          pt(s.y - 0.5f * s.dy, xb[k], &A[3 * j]);
          pt(s.y + 0.5f * s.dy, xb[k], &B[3 * j]);
          pt(s.y, xc[k], &P[3 * j]);
          pt(s.y - 0.5f * s.dy, 1.0, &TEa[3 * j]);
          pt(s.y + 0.5f * s.dy, 1.0, &TEb[3 * j]);
        } else {
          // bound legs run +y on both halves: the right winglet's inboard
          // edge to its outboard, the left's the other way
          const float ua = s.side > 0.0f ? s.u0 : s.u1, ub = s.side > 0.0f ? s.u1 : s.u0;
          wingletPoint(ua, s.side, xb[k], &A[3 * j]);
          wingletPoint(ub, s.side, xb[k], &B[3 * j]);
          wingletPoint(s.uc, s.side, xc[k], &P[3 * j]);
          wingletPoint(ua, s.side, 1.0, &TEa[3 * j]);
          wingletPoint(ub, s.side, 1.0, &TEb[3 * j]);
        }
        for (int c = 0; c < 3; c++) Na[3 * j + c] = s.zDown[c];
        mVlmP[j] = vec3{float(P[3 * j]), float(P[3 * j + 1]), float(P[3 * j + 2])};
        // slope of the drawn camber line (airfoil_model.camber_line)
        const double th = acos(std::min(1.0, std::max(-1.0, 1.0 - 2.0 * xc[k])));
        mVlmSlope[j] = float(atan(s.a1 * cos(th) + s.a2 * cos(2.0 * th) + s.a2 / 3.0));
        mVlmFlap[j] = k >= VLM_FRONT;
      }
    }
    // influence: normal velocity at point i per unit circulation on j
    std::vector<double> aic(size_t(N) * N), inv(size_t(N) * N, 0.0);
    const double far = 1000.0;
    for (int i = 0; i < N; i++){
      for (int j = 0; j < N; j++){
        const double* a = &A[3 * j];
        const double* b = &B[3 * j];
        const double af[3] = {a[0] - far, a[1], a[2]}, bf[3] = {b[0] - far, b[1], b[2]};
        double v1[3], v2[3], v3[3];
        segmentVel(&P[3 * i], af, a, v1);
        segmentVel(&P[3 * i], a, b, v2);
        segmentVel(&P[3 * i], b, bf, v3);
        double dn = 0.0;
        for (int c = 0; c < 3; c++) dn += (v1[c] + v2[c] + v3[c]) * Na[3 * i + c];
        aic[size_t(i) * N + j] = dn;
      }
      inv[size_t(i) * N + i] = 1.0;
    }
    // Gauss-Jordan with partial pivoting
    for (int c = 0; c < N; c++){
      int piv = c;
      for (int r = c + 1; r < N; r++)
        if (fabs(aic[size_t(r) * N + c]) > fabs(aic[size_t(piv) * N + c])) piv = r;
      if (piv != c)
        for (int k = 0; k < N; k++){
          std::swap(aic[size_t(c) * N + k], aic[size_t(piv) * N + k]);
          std::swap(inv[size_t(c) * N + k], inv[size_t(piv) * N + k]);
        }
      const double d = aic[size_t(c) * N + c];
      for (int k = 0; k < N; k++){ aic[size_t(c) * N + k] /= d; inv[size_t(c) * N + k] /= d; }
      for (int r = 0; r < N; r++){
        if (r == c) continue;
        const double f = aic[size_t(r) * N + c];
        if (f == 0.0) continue;
        for (int k = 0; k < N; k++){
          aic[size_t(r) * N + k] -= f * aic[size_t(c) * N + k];
          inv[size_t(r) * N + k] -= f * inv[size_t(c) * N + k];
        }
      }
    }
    mVlmInv = inv;
    // G = inv E (strip sums of columns), H = E^T G
    std::vector<double> G(size_t(N) * n, 0.0);
    for (int r = 0; r < N; r++)
      for (int c = 0; c < N; c++) G[size_t(r) * n + c / VLM_CHORD] += inv[size_t(r) * N + c];
    mVlmG = G;
    mVlmH.assign(size_t(n) * n, 0.0);
    for (int s = 0; s < n; s++)
      for (int k = 0; k < VLM_CHORD; k++)
        for (int c = 0; c < n; c++)
          mVlmH[size_t(s) * n + c] += G[size_t(s * VLM_CHORD + k) * n + c];
    // 2D reference rows, per strip: w with a2d^T w = 1,
    // a2d_ij = 1 / (2 pi (xc_i - xb_j))
    mVlmW2d.assign(size_t(n) * VLM_CHORD, 0.0f);
    for (int si = 0; si < n; si++){
      stations(mStrips[si].xh, xb, xc);
      double m[VLM_CHORD][VLM_CHORD + 1];
      for (int i = 0; i < VLM_CHORD; i++){
        for (int j = 0; j < VLM_CHORD; j++) m[i][j] = 1.0 / (2.0 * M_PI * (xc[j] - xb[i]));
        m[i][VLM_CHORD] = 1.0;
      }
      for (int c = 0; c < VLM_CHORD; c++){
        int piv = c;
        for (int r = c + 1; r < VLM_CHORD; r++) if (fabs(m[r][c]) > fabs(m[piv][c])) piv = r;
        for (int k = 0; k <= VLM_CHORD; k++) std::swap(m[c][k], m[piv][k]);
        for (int r = 0; r < VLM_CHORD; r++){
          if (r == c) continue;
          const double f = m[r][c] / m[c][c];
          for (int k = 0; k <= VLM_CHORD; k++) m[r][k] -= f * m[c][k];
        }
      }
      for (int i = 0; i < VLM_CHORD; i++)
        mVlmW2d[size_t(si) * VLM_CHORD + i] = float(m[i][VLM_CHORD] / m[i][i]);
    }
    // the trailing legs' run over the wing: in from the TE at the a edge,
    // out to the TE at the b edge
    mVlmLa.assign(N, vec3{0, 0, 0}); mVlmMa = mVlmLa; mVlmLb = mVlmLa; mVlmMb = mVlmLa;
    for (int j = 0; j < N; j++){
      for (int c = 0; c < 3; c++){
        mVlmLa[j][c] = float(A[3 * j + c] - TEa[3 * j + c]);
        mVlmMa[j][c] = float(0.5 * (A[3 * j + c] + TEa[3 * j + c]));
        mVlmLb[j][c] = float(TEb[3 * j + c] - B[3 * j + c]);
        mVlmMb[j][c] = float(0.5 * (B[3 * j + c] + TEb[3 * j + c]));
      }
    }
  }



  void TailsitterPhysics::updateCommands(CommandType commands){
    switch (commands){
    case CommandType::Repair: repair(); break;
    case CommandType::Reset:  reset();  break;
    default: break;
    }
  }

  void TailsitterPhysics::updateState(const StateInput& state){
    memcpy((void*)&(mSimState->stateInput), (const void*)(&state), sizeof(StateInput));
  }

  float TailsitterPhysics::motorPwm(int side) const {
    const int idx = clamp(mSimState->stateInit.tailsitter.motorIndex[side], 0, 3);
    return mSimState->motorsState[idx].pwm;
  }

  // Body-frame vector (sim axes: x=port, y=dorsal, z=nose) -> what the
  // physical sensor on the flight controller reads, expressed so that bf.cpp's
  // sensor remap (written for the quad's left-handed Unity frame) passes it
  // through unchanged.
  //
  // Betaflight's body frame is x forward, y left, z up (roll right, pitch
  // nose-down, yaw nose-left positive), i.e. (nose, port, dorsal).  The board
  // is mounted rotated fcYawDeg about z; Betaflight's align_board_yaw undoes
  // that, so the raw reading is the body vector rotated by -fcYawDeg.
  // bf.cpp then reads gyro as (-g[2], g[0], -g[1]) and acc as
  // (-a[2], a[0], a[1]), which is inverted here.
  static vec3 bodyToBoard(const vec3& sim, float fcYawDeg){
    const float c = cosf(fcYawDeg * float(M_PI) / 180.0f);
    const float s = sinf(fcYawDeg * float(M_PI) / 180.0f);
    const float x = sim[2], y = sim[0], z = sim[1];   // Betaflight body axes
    return vec3{c * x + s * y, -s * x + c * y, z};
  }

  void TailsitterPhysics::updateGyro(double dt){
    mat3 basis;
    copy(basis, mSimState->stateInput.rotation);
    const float yawDeg = mSimState->stateInit.tailsitter.fcYawDeg;

    // Attitude for Betaflight: body (x fwd, y left, z up) -> earth (z up).
    // Body axes are (nose, port, dorsal) = sim (z, x, y); take earth axes as
    // world (z, x, y).  Both are the same cyclic permutation of the sim
    // frames, so Betaflight's quaternion is the sim one with its vector part
    // permuted (x, y, z) -> (z, x, y).  bf.cpp hands Betaflight
    // (w, -r[2], -r[0], r[1]) (written for the quad's frame), so store the
    // pre-inverted form.  Board alignment does not apply: this is body
    // attitude, not a sensor reading.  Betaflight's simulator build also
    // negates two rMat entries for the quad's frame; the patched imu.c skips
    // that for fixed-wing mixers so this quaternion arrives as a proper
    // rotation (sim/test_control_signs.py checks the attitude it reports).
    const quat qs = mat3_to_quat(basis);            // (x, y, z, w), body->world
    mSimState->rotation = quat{-qs[0], qs[1], -qs[2], qs[3]};

    vec3 angularVelocity;
    copy(angularVelocity, mSimState->stateInput.angularVelocity);
    const vec3 gb = bodyToBoard(xform_inv(basis, angularVelocity), yawDeg);
    mSimState->gyro = vec3{gb[1], -gb[2], -gb[0]};

    // accelerometers read specific force, a - g: +1 g up when at rest
    const vec3 gravity{0.0f, -TS_G, 0.0f};
    const vec3 ab = bodyToBoard(
        xform_inv(basis, mSimState->acceleration - gravity), yawDeg);
    mSimState->acc = vec3{ab[1], ab[2], -ab[0]};
  }

  // --- propulsion ------------------------------------------------------------

  float TailsitterPhysics::inducedVelocity(float thrustN, float vInf,
                                           float diskArea) const {
    // T = 2 rho A (v_inf + w) w  ->  w = -v/2 + sqrt((v/2)^2 + T/(2 rho A))
    const float halfV = 0.5f * vInf;
    return -halfV + sqrtf(halfV * halfV +
                          std::max(thrustN, 0.0f) / (2.0f * TS_RHO * diskArea));
  }

  float TailsitterPhysics::clMaxFor(const Strip& s, float re) const {
    const auto& ts = mSimState->stateInit.tailsitter;
    // camber_max sampled like airfoil_model.py (41-point scan of camber_line)
    float camber = 0.0f;
    for (int k = 0; k < 41; k++){
      const float x = k / 40.0f;
      const float c = clamp(1.0f - 2.0f * x, -1.0f + 1e-9f, 1.0f - 1e-9f);
      const float th = acosf(c);
      const float ct = cosf(th);
      const float z = s.a1 * sinf(th) * sinf(th) / 4.0f
                    + s.a2 * (-ct * ct * ct / 3.0f + ct / 2.0f - 1.0f / 6.0f)
                    + s.a2 * x / 3.0f;
      camber = std::max(camber, fabsf(z));
    }
    float cl = ts.clMaxBase
             + ts.clMaxCamberGain * camber
             + ts.clMaxTcGain * (s.tc - ts.clMaxTcRef)
             + ts.clMaxReGain * logf(std::max(re, 1e3f) / ts.clMaxReRef);
    return clamp(cl, 0.2f, ts.clMaxCeiling);
  }

  void TailsitterPhysics::sectionClCdCm(const Strip& s, float alphaEffRad,
                                        float& cl, float& cd, float& cm) const {
    const auto& ts = mSimState->stateInit.tailsitter;
    // local Reynolds for the Cl_max correlation
    // (caller folds local q into forces; Re needs |v|, passed via alpha path)
    // alpha_s: effective incidence at which the attached slope reaches Cl_max
    const float clMax = s.clMax;
    const float slope = 2.0f * float(M_PI);
    const float aS = clMax / slope;
    const float ae = alphaEffRad;
    const float sgn = (ae >= 0.0f) ? 1.0f : -1.0f;
    const float aAbs = fabsf(ae);
    // profile drag grows with thickness (cd0FormFactor = 1)
    auto ff = [](float tc){ return 1.0f + 2.7f * tc + 100.0f * tc * tc * tc * tc; };
    const float cd0 = ts.cd0 * (1.0f + ts.cd0FormFactor * (ff(s.tc) / ff(ts.cd0TcRef) - 1.0f));

    // no Cl^2/(pi A e) term: induced drag comes from the lifting line (each
    // strip's lift is tilted back by its induced angle)
    if (aAbs <= aS){
      cl = slope * ae;
      cd = cd0;
    } else {
      // flat-plate post-stall: attached Cl_s continued as a scaled sin(2a),
      // Cd blended from its stall value to CDmax at 90 deg and back down.
      const float clS = clMax;                    // CL at stall (signed below)
      const float cdS = cd0;
      // Viterna-Corrigan: flat-plate 1/2 Cdmax sin 2a plus a term that
      // matches cl_s at the stall angle and decays (cl used to be
      // cl_s sin 2a / sin 2a_s, peaking ~3x cl_s at 45 deg)
      const float a2 = (clS - mCdmax * sinf(aS) * cosf(aS)) * sinf(aS)
                     / (cosf(aS) * cosf(aS));
      cl = sgn * (0.5f * mCdmax * sinf(2.0f * aAbs)
                  + a2 * cosf(aAbs) * cosf(aAbs) / std::max(sinf(aAbs), 1e-6f));
      const float s2 = sinf(aAbs) * sinf(aAbs);
      const float s2s = sinf(aS) * sinf(aS);
      cd = cdS + (mCdmax - cdS) * (s2 - s2s) / std::max(1.0f - s2s, 1e-6f);
      cd = std::max(cd, 0.0f);
    }
    // thin-airfoil Cm about c/4, held constant through stall
    cm = 0.25f * float(M_PI) * (s.a2 - s.a1);
  }

  // y = M x for a row-major rows x cols matrix.  Four rows at a time: each
  // row keeps its own sum in the same order as a plain loop (so the result
  // is bit-identical), but the four independent add chains overlap instead
  // of each addition waiting on the one before.
  static void matvecRows(const double* M, const double* x, int rows, int cols,
                         double* y){
    int r = 0;
    for (; r + 4 <= rows; r += 4){
      const double* m0 = M + size_t(r) * cols;
      const double* m1 = m0 + cols;
      const double* m2 = m1 + cols;
      const double* m3 = m2 + cols;
      double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
      for (int c = 0; c < cols; c++){
        const double xc = x[c];
        a0 += m0[c] * xc; a1 += m1[c] * xc; a2 += m2[c] * xc; a3 += m3[c] * xc;
      }
      y[r] = a0; y[r + 1] = a1; y[r + 2] = a2; y[r + 3] = a3;
    }
    for (; r < rows; r++){
      const double* m = M + size_t(r) * cols;
      double a = 0.0;
      for (int c = 0; c < cols; c++) a += m[c] * x[c];
      y[r] = a;
    }
  }

  void TailsitterPhysics::computeForces(const vec3& velWorld,
                                        const vec3& omegaWorld,
                                        const mat3& basis,
                                        float elevonDegL, float elevonDegR,
                                        const float thrustN[2],
                                        vec3& outForceAero,
                                        vec3& outMomentAero) const {
    const auto& ts = mSimState->stateInit.tailsitter;
    // the share of the flap's Cl_max shift a section keeps: 1 to its stall,
    // 0 flapPostFadeDeg past it (sim/wing_jax.py flap_fade)
    const double fadeRad = double(ts.flapPostFadeDeg) * M_PI / 180.0;
    auto flapFade = [fadeRad](double aC, double aS){
      return std::min(std::max(1.0 - (fabs(aC) - aS) / fadeRad, 0.0), 1.0);
    };

    // aero axes in world = sim basis * M^T
    const mat3 basisA = basis * transpose(SIM_TO_AERO);

    const vec3 vA = xform_inv(basisA, velWorld);   // aero body-frame velocity
    const vec3 wA = xform_inv(basisA, omegaWorld); // aero body-frame rates p,q,r

    const float diskArea = 0.25f * float(M_PI) * ts.propDiameter * ts.propDiameter;
    const float halfWash = 0.5f * ts.slipstreamWidthFactor * ts.propDiameter;
    const float elevonDefl[2] = {elevonDegL, elevonDegR};

    // --- pass 1: per-strip flow and section parameters ----------------------
    struct StripFlow {
      vec3 cHat, sHat, nHat, zDown, cFlat;
      float vs, v2, vn, alpha, shift, kf, flapM, flapCd, clMax, wash, dEff, aQ;
      bool reversed;
    };
    const size_t n = mStrips.size();
    std::vector<StripFlow> st(n);
    for (size_t k = 0; k < n; k++){
      const Strip& s = mStrips[k];
      StripFlow& q = st[k];
      // strip quarter-chord point relative to CG, aerospace frame
      const vec3 r{ts.cgX - (s.leX + 0.25f * s.chord), s.y, ts.cgZ - s.zUp};
      vec3 v = vA + cross(wA, r);

      // slipstream: strips inside the wash of either prop get the induced
      // axial increment on their forward component
      const float ay = fabsf(s.y);
      q.wash = 0.0f;
      const float washFrac = s.wing ? spanCover(ay, s.dy, ts.motorY - halfWash, ts.motorY + halfWash)
                                    : 0.0f;    // no prop wash on a winglet
      if (washFrac > 0.0f){
        const int mi = (s.y > 0.0f) ? 0 : 1; // {right, left}
        const float w = inducedVelocity(thrustN[mi], v[0], diskArea);
        q.wash = washFrac * ts.slipstreamDevelopment * 2.0f * w;
        v[0] += q.wash;
      }

      // Simple sweep theory: the section sees the flow perpendicular to the
      // strip's swept quarter-chord line (c-hat, z); flow along that line
      // (s-hat) only adds skin friction.  The sweep is mirrored left/right,
      // so sideslip loads the two halves differently -- the swept wing's
      // roll-from-sideslip and weak directional stiffness.  The centre
      // section (|y| < rootHalfWidth) is unswept.
      const float lam = s.lam;
      // s-hat along the c/4 line, outboard, raised by the panel's dihedral;
      // the untwisted section normal (down) perpendicular to it and to body
      // x, the chord perpendicular to both (stripFrame, or the winglet's
      // curve).  Flat: (cos lam, +-sin lam, 0) and straight down.  Dihedral
      // tilts the normal outboard, so sideslip loads the two halves unequally
      // in roll.  Geometric twist turns the section about s-hat: chord
      // forward and up for nose-up incidence, normal (down) turned with it.
      q.sHat = s.sHat;
      const vec3 zDown = s.zDown;
      const vec3 cFlat = s.cFlat;
      q.zDown = zDown;
      q.cFlat = cFlat;
      const float ct = cosf(s.twist), stw = sinf(s.twist);
      q.cHat = cFlat * ct - zDown * stw;                   // chordwise, forward
      q.nHat = cFlat * stw + zDown * ct;                   // section normal, down
      const float un = dot(v, q.cHat);
      const float wn = dot(v, q.nHat);
      q.vs = dot(v, q.sHat);
      q.v2 = un * un + wn * wn;
      q.vn = sqrtf(q.v2);

      // Flow from the trailing edge (un < 0): mirror the section.  The
      // force then acts at 3/4 chord (the quarter chord of the reversed
      // section), camber is ignored (flat plate), and the elevon is a
      // leading-edge flap: thin-airfoil dCl/d(delta) = -2 (th - sin th) for
      // a flap of (1 - xHinge) chord at the front -- weak and of opposite
      // sign to the trailing-edge flap.
      q.reversed = un < 0.0f;
      q.alpha = q.reversed ? atan2f(wn, -un) : atan2f(wn, un);
      // Pitch rate turns the onset flow along the chord: a cambered flow,
      // which thin-airfoil theory answers with the lift of the 3/4-chord
      // angle (aQ past the c/4 one) and a Cm_c/4 of -pi/4 aQ -- the tailless
      // wing's pitch damping.  The lattice sees it in its right-hand side,
      // but the stall clip replaces each strip's 2D input with the section's
      // angle, so the section carries it (sim/wing_jax._frame)
      q.aQ = q.reversed ? 0.0f
           : dot(cross(wA, vec3{-0.5f * s.chord, 0.0f, 0.0f}), q.nHat) / std::max(q.vn, 0.5f);

      float deltaRad = 0.0f;
      float flapLiftSlope = 0.0f;
      float flapMomentSlope = 0.0f;
      float eff = 0.0f;
      if (s.flapSide >= 0){
        const float deg = elevonDefl[s.flapSide];
        // effective over actual deflection: full to the stall, each degree
        // past it worth exp(-excess / width), so the moment keeps growing
        const float wid = ts.flapSaturationDeg - ts.flapStallDeg;
        const float excess = std::max(fabsf(deg) - ts.flapStallDeg, 0.0f);
        const float lost = excess - wid * (1.0f - expf(-excess / wid));
        eff = s.flapFrac * ts.flapEffectiveness
            * (1.0f - lost / std::max(fabsf(deg), ts.flapStallDeg));
        deltaRad = deg * float(M_PI) / 180.0f;
        if (!q.reversed){
          const float th = acosf(clamp(1.0f - 2.0f * s.xh,
                                       -1.0f + 1e-9f, 1.0f - 1e-9f));
          flapLiftSlope = 2.0f * (float(M_PI) - th + sinf(th)) * eff;
          flapMomentSlope = 0.25f * (sinf(2.0f * th) - 2.0f * sinf(th)) * eff;
        } else {
          const float th = acosf(clamp(1.0f - 2.0f * (1.0f - s.xh),
                                       -1.0f + 1e-9f, 1.0f - 1e-9f));
          flapLiftSlope = -2.0f * (th - sinf(th)) * eff;
        }
      }
      // The section is the flow normal to the c/4 line; the elevon turns
      // about its own hinge.  Turned delta about a hinge swept lamHinge, its
      // surface takes delta cos(lamHinge) out of the onset flow, which in
      // the section's frame (speed V cos lam) is an angle
      // delta cos(lamHinge) / cos(lam) (sim/wing_jax.flow).
      float hingeScale = 1.0f;
      if (s.flapSide >= 0){
        hingeScale = cosf(s.lamHinge) / cosf(lam);
        flapLiftSlope *= hingeScale;
        flapMomentSlope *= hingeScale;
      }
      // the elevon's turn of its panels in the lattice, through the same
      // effectiveness and hinge-sweep factors
      q.dEff = (s.flapSide >= 0) ? eff * hingeScale * deltaRad : 0.0f;
      // zero-lift angle against the drawn chord line (LE to TE)
      const float alphaL0 = q.reversed ? 0.0f : -0.5f * s.a1 + s.a2 / 3.0f;
      // elevon as an equivalent incidence shift, so stall carries over
      q.shift = flapLiftSlope * deltaRad / (2.0f * float(M_PI)) - alphaL0 + q.aQ;
      // the flap's share that shifts the lift curve (Cl_max) rather than
      // the incidence (airfoil_model.FLAP_CLMAX_KEEP)
      q.kf = q.reversed ? 0.0f
           : ts.flapClmaxKeep * flapLiftSlope * deltaRad / (2.0f * float(M_PI));
      q.flapM = flapMomentSlope * deltaRad;
      // profile drag of a deflected plain flap, either direction (the
      // separated hinge region); a reversed-flow section gets none
      const float sd = sinf(deltaRad);
      q.flapCd = (s.flapSide >= 0 && !q.reversed)
               ? s.flapFrac * ts.flapDragK * (1.0f - s.xh) * sd * sd : 0.0f;
      const float re = TS_RHO * q.vn * s.chord / TS_MU;
      q.clMax = clMaxFor(s, re);
    }

    // --- pass 2: vortex lattice ------------------------------------------------
    // Right-hand side: the onset flow (body motion, rotation, prop wash)
    // through each panel turned by twist, camber slope and the effective
    // elevon.  The lattice gives each strip's circulation and so its
    // effective angle; stalled, reversed and non-lifting strips are
    // "decambered" until they carry what their section can, and the section
    // sees its geometric angle less the induced angle that leaves.  Step
    // for step sim/wing_jax.py flow().
    const int N = int(n) * VLM_CHORD;
    std::vector<double> rhs(N), gfull(N, 0.0), gam0(n, 0.0), a2d(n, 0.0), vfl(n),
                        g2a(n), aS(n), dal(n, 0.0), tmp(n);
    std::vector<float> aInd(n, 0.0f);
    for (size_t i = 0; i < n; i++){
      const Strip& s = mStrips[i];
      const StripFlow& q = st[i];
      vfl[i] = std::max(q.vn, 0.5f);
      g2a[i] = double(s.kLen) / (M_PI * vfl[i] * s.chord);
      aS[i] = q.clMax / (2.0 * M_PI);
      for (int k = 0; k < VLM_CHORD; k++){
        const int j = int(i) * VLM_CHORD + k;
        vec3 pv = vA + cross(wA, mVlmP[j]);
        pv[0] += q.wash;
        const double th = double(s.twist) - mVlmSlope[j] + (mVlmFlap[j] ? q.dEff : 0.0f);
        const vec3 nrm = q.cFlat * float(sin(th)) + q.zDown * float(cos(th));
        rhs[j] = double(pv[0]) * nrm[0] + double(pv[1]) * nrm[1] + double(pv[2]) * nrm[2];
      }
    }
    matvecRows(mVlmInv.data(), rhs.data(), N, N, gfull.data());
    for (int r = 0; r < N; r++) gam0[r / VLM_CHORD] += gfull[r];
    for (size_t i = 0; i < n; i++){
      double acc = 0.0;
      for (int k = 0; k < VLM_CHORD; k++) acc += rhs[i * VLM_CHORD + k] * mVlmW2d[i * VLM_CHORD + k];
      a2d[i] = acc / (M_PI * vfl[i]);
    }
    // Stall: clip each strip's 2D input at its section's stall angle (all
    // of it when reversed; the share it keeps past the lift cutoff or on a
    // nose) and let the lattice carry the rest -- the lifting line's
    // "stall-level downwash", forward, no iteration (sim/wing_jax.py)
    for (size_t i = 0; i < n; i++){
      const double aC = double(st[i].alpha) + st[i].shift - st[i].kf;
      const double kept = st[i].reversed ? 0.0
                        : mStrips[i].lift * (std::min(std::max(aC, -aS[i]), aS[i])
                                             + st[i].kf * flapFade(aC, aS[i]));
      dal[i] = a2d[i] - kept;
      tmp[i] = vfl[i] * dal[i];
    }
    std::vector<double> htmp(n);
    matvecRows(mVlmH.data(), tmp.data(), int(n), int(n), htmp.data());
    for (size_t i = 0; i < n; i++){
      const double acc = htmp[i];
      const double a3d = (gam0[i] - acc) * g2a[i];
      // induced angle: what the 3D flow takes off the capped 2D angle
      aInd[i] = st[i].reversed ? 0.0f : float((a2d[i] - dal[i]) - a3d);
    }
    // every panel's circulation, stall correction included (trailing legs)
    {
      std::vector<double> gtmp(N);
      matvecRows(mVlmG.data(), tmp.data(), N, int(n), gtmp.data());
      for (int r = 0; r < N; r++) gfull[r] -= gtmp[r];
    }

    // --- pass 3: forces, lift perpendicular to the downwashed inflow --------
    vec3 F{0.0f, 0.0f, 0.0f};
    vec3 M{0.0f, 0.0f, 0.0f};
    mStalled[0] = mStalled[1] = 0;
    for (size_t k = 0; k < n; k++){
      const Strip& s = mStrips[k];
      const StripFlow& q = st[k];
      const float aFlow = q.alpha - aInd[k];
      const float aC = aFlow + q.shift - q.kf;
      const float aSk = q.clMax / (2.0f * float(M_PI));
      if (q.reversed || fabsf(aC) > aSk)
        mStalled[s.y < 0.0f ? 0 : 1]++;
      Strip sc = s;
      sc.clMax = q.clMax;
      float cl, cd, cm;
      sectionClCdCm(sc, aC, cl, cd, cm);
      cl += 2.0f * float(M_PI) * q.kf * float(flapFade(aC, aSk));
      cl *= s.lift;
      cd += q.flapCd;
      cm = q.reversed ? 0.0f : (cm + q.flapM - 0.25f * float(M_PI) * q.aQ) * s.lift;
      const float qd = 0.5f * TS_RHO * q.v2;
      const float dA = s.chord * s.ds;                  // along the panel
      // lift perpendicular to the relative wind (-cos a, -sin a in the
      // section plane): (+sin a, -cos a), mirrored for reversed flow; drag
      // along the wind.  (The model used to have -sin a in the lift term,
      // tilting lift back by 2 alpha.)
      const float sa = sinf(aFlow), ca = cosf(aFlow);
      const float xs = q.reversed ? -1.0f : 1.0f;
      const vec3 fDir = q.cHat * (sa * xs) + q.nHat * (-ca);
      const vec3 dDir = q.cHat * (-ca * xs) + q.nHat * (-sa);
      // spanwise skin friction: half the profile drag coefficient
      const vec3 fSpan = q.sHat * (-0.5f * TS_RHO * fabsf(q.vs) * q.vs * 0.5f * ts.cd0 * dA);
      const vec3 fLift = fDir * (qd * dA * cl);
      const vec3 fDrag = dDir * (qd * dA * cd) + fSpan;
      const vec3 fStrip = fLift + fDrag;
      const float xa = q.reversed ? 0.75f : 0.25f;
      const vec3 rf{ts.cgX - (s.leX + xa * s.chord), s.y, ts.cgZ - s.zUp};
      F = F + fStrip;
      // lift at the lifting part's quarter chord, drag on the whole section
      const vec3 rl{q.reversed ? rf[0] : ts.cgX - s.xLift, rf[1], rf[2]};
      M = M + cross(rl, fLift) + cross(rf, fDrag);
      M[1] += qd * s.chord * dA * cm; // nose-up positive, aero y
    }

    // Kutta-Joukowski on the trailing legs' run over the wing: the air
    // crossing them in sideslip or yaw makes force where the circulation
    // steps from strip to strip (sim/wing_jax.py)
    for (size_t i = 0; i < n; i++){
      for (int k = 0; k < VLM_CHORD; k++){
        const int j = int(i) * VLM_CHORD + k;
        vec3 air = (vA + cross(wA, mVlmP[j])) * -1.0f;
        air[0] -= st[i].wash;
        const vec3 fa = cross(air, mVlmLa[j] * float(gfull[j])) * TS_RHO;
        const vec3 fb = cross(air, mVlmLb[j] * float(gfull[j])) * TS_RHO;
        F = F + fa + fb;
        M = M + cross(mVlmMa[j], fa) + cross(mVlmMb[j], fb);
      }
    }

    // parasitic drag of the non-wing parts, at the CG against the airspeed
    {
      const float sp = sqrtf(dot(vA, vA));
      F = F - vA * (0.5f * TS_RHO * sp * ts.parasiteCdA);
    }

    // the airframe moving along its span: cross-flow drag on the bluff side the
    // body and the wing's cut tips present (sim/wing_jax.py body_side_forces)
    if (ts.bodySideCdA > 0.0f) {
      const vec3 r{ts.bodySideX, 0.0f, ts.bodySideZ};
      const float vy = (vA + cross(wA, r))[1];
      const vec3 f{0.0f, -0.5f * TS_RHO * fabsf(vy) * vy * ts.bodySideCdA, 0.0f};
      F = F + f;
      M = M + cross(r, f);
    }

    // vertical fins: flat plates in the x-z plane (sim/wing_jax.py fin_forces)
    for (int i = 0; i < std::min<int>(ts.numFins, 4); i++){
      const vec3 r{ts.finX[i], ts.finY[i], ts.finZ[i]};
      const vec3 v = vA + cross(wA, r);
      const float ar = ts.finAspect[i];
      const float a = 2.0f * float(M_PI) * ar / (2.0f + sqrtf(ar * ar + 4.0f));
      const float b = atan2f(v[1], fabsf(v[0]) + 1e-6f);
      const float sb = sinf(b), cb = cosf(b);
      const float cn = a * sb * cb + 1.2f * sb * fabsf(sb);
      const float qS = 0.5f * TS_RHO * (v[0] * v[0] + v[1] * v[1]) * ts.finArea[i];
      // both faces' skin friction, along the chord
      const vec3 f{-0.5f * TS_RHO * fabsf(v[0]) * v[0] * 2.0f * ts.cd0 * ts.finArea[i],
                   -qS * cn, 0.0f};
      F = F + f;
      M = M + cross(r, f);
    }

    outForceAero = F;
    outMomentAero = M;
  }

  // --- servo dynamics ----------------------------------------------------------

  void TailsitterPhysics::updateServos(double dt){
    const auto& ts = mSimState->stateInit.tailsitter;
    for (int side = 0; side < 2; side++){
      const int idx = clamp(ts.servoIndex[side], 0, 7);
      const float us = clamp(mSimState->servosPwm[idx],
                             ts.servoMinUs, ts.servoMaxUs);
      float cmd = (us - ts.servoCenterUs) * ts.servoSign[side]
                * ts.servoDegPerUs;
      cmd = clamp(cmd, -ts.elevonMaxDeg, ts.elevonMaxDeg);

      // first-order lag combined with a slew-rate limit
      const float tau = std::max(ts.servoTauSec, 1e-4f);
      float rate = (cmd - mServoDeg[side]) / tau;
      const float rMax = ts.servoRateDps;
      rate = clamp(rate, -rMax, rMax);
      mServoDeg[side] += rate * static_cast<float>(dt);
      mServoDeg[side] = clamp(mServoDeg[side], -ts.elevonMaxDeg, ts.elevonMaxDeg);

      mSimState->elevonDeg[side] = mServoDeg[side];
      mSimState->stateOutput.elevonDeg[side] = mServoDeg[side];
    }
  }

  // --- motor model, same equations as Physics (quad) ---------------------------

  static float tsMotorTorque(float volts, float rpm, float kV, float R, float I0){
    const float minKV = std::max(kV, 0.0001f);
    const float backEmfV = rpm / minKV;
    float current = (volts - backEmfV) / std::max(R, 0.0001f);
    const float nmPerA = 8.3f / minKV;
    float torque = current * nmPerA;
    const float friction = I0 * nmPerA;
    if (rpm > 1.0f)      torque -= friction;
    else if (rpm < -1.0f) torque += friction;
    else {
      if (torque > friction) torque -= friction;
      else if (torque < -friction) torque += friction;
      else torque = 0.0f;
    }
    return torque;
  }

  static float tsMotorCurrent(float torque, float kV){
    return torque * kV / 8.3f;
  }

  float TailsitterPhysics::calculateMotors(double dt){
    const auto& ts = mSimState->stateInit.tailsitter;
    const auto& init = mSimState->stateInit;

    mat3 rotation;
    copy(rotation, mSimState->stateInput.rotation);
    const mat3 basisA = rotation * transpose(SIM_TO_AERO);

    vec3 linVel;
    copy(linVel, mSimState->stateInput.linearVelocity);
    vec3 angVel;
    copy(angVel, mSimState->stateInput.angularVelocity);
    vec3 windW;
    copy(windW, mSimState->stateInput.wind);
    const vec3 vA = xform_inv(basisA, linVel - windW);   // the airflow's
    const vec3 wA = xform_inv(basisA, angVel);

    // prop disk stations, aerospace frame {right, left}
    const float motorXAero = ts.cgX - ts.motorXAft; // x_a forward from CG
    const vec3 motorArm[2] = {
      {motorXAero,  ts.motorY, ts.motorZ + ts.cgZ},
      {motorXAero, -ts.motorY, ts.motorZ + ts.cgZ},
    };

    float resTorqueX = 0.0f;

    for (int i = 0; i < 2; i++){
      // per-side state lives in motorsState[side]; the command comes from
      // whichever Betaflight motor output drives this side
      MotorState& m = mSimState->motorsState[i];
      const float pwm = motorPwm(i);

      // axial inflow at the prop disk
      const vec3 vLoc = vA + cross(wA, motorArm[i]);
      const float vel = vLoc[0];

      float vbat = std::max(1.0f, mSimState->batteryState.batVoltageSag);

      // ESC transport delay + PWM lowpass, as the closed-loop quad path
      m.pwmHistory.push_back(pwm);
      constexpr float escDelay = 0.002f;
      size_t delaySamples = static_cast<size_t>(escDelay / std::max(dt, 0.000001));
      if (delaySamples < 1) delaySamples = 1;
      float delayedPwm = pwm;
      while (m.pwmHistory.size() > delaySamples){
        delayedPwm = m.pwmHistory.front();
        m.pwmHistory.pop_front();
      }
      float volts = 0.0f;
      if (mSimState->stateInput.openLoop == 1){
        volts = m.pwmLowPassFilter.update(pwm, dt, 500.0f) * vbat;
      } else {
        volts = m.pwmLowPassFilter.update(delayedPwm, dt, 100.0f) * vbat;
      }
      if (!mSimState->armed && mSimState->stateInput.openLoop == 0){
        volts = 0.0f;
      }

      const float kV = init.motorKV[i];
      const float R  = init.motorR[i];
      const float I0 = init.motorI0[i];

      const float mTorque = tsMotorTorque(volts, m.rpm, kV, R, I0);
      // winding current: the torque-producing part plus the no-load current
      // the friction torque costs (tsMotorTorque subtracts it from torque)
      const float current = tsMotorCurrent(mTorque, kV)
                          + (fabsf(m.rpm) > 1.0f ? (m.rpm > 0.0f ? I0 : -I0) : 0.0f);

      // prop axial force: same quadratic form as Physics::propThrust, i.e.
      // T = a rpm^2 + b rpm with b falling linearly with inflow (thrust
      // coefficient linear in advance ratio).  Not clamped at zero: above
      // its pitch speed the prop brakes, and its torque reverses so the
      // airflow drives it (windmilling).
      float thrust, pTorque, kPropC = 0.0f;
      float a = 0.0f, b = 0.0f;
      if (ts.hasPropCoeffs){
        // C_T(J), C_P(J) quadratics, expanded so a stopped prop (n -> 0)
        // stays finite: its c2 V^2 term is the stopped/windmilling prop's
        // drag, and past the zero-thrust J the prop brakes and is driven
        const float D = ts.propDiameter;
        const float n = m.rpm / 60.0f;
        const float vd = vel / D;
        const float D4 = D * D * D * D;
        thrust = TS_RHO * D4 * (ts.propCt[0] * n * n + ts.propCt[1] * n * vd
                                + ts.propCt[2] * vd * vd) * ts.thrustScale;
        const float qk = TS_RHO * D4 * D / (2.0f * float(M_PI)) * ts.thrustScale;
        pTorque = qk * (ts.propCp[0] * n * n + ts.propCp[1] * n * vd + ts.propCp[2] * vd * vd);
        kPropC = qk * (2.0f * ts.propCp[0] * n + ts.propCp[1] * vd) / 60.0f;   // dQ/drpm
      } else {
        const float propF = init.propThrustFactor.x * vel * vel +
                            init.propThrustFactor.y * vel +
                            init.propThrustFactor.z;
        const float maxRpm = std::max(init.propMaxRpm, 0.01f);
        a = init.propAFactor;
        b = (propF - a * maxRpm * maxRpm) / maxRpm;
        const float tLin = (b * m.rpm + a * m.rpm * m.rpm) * ts.thrustScale;
        pTorque = tLin * init.propTorqueFactor;

        // That form gives no force at rpm 0 whatever the airspeed.  A stopped
        // prop is a drag plate: blend in its drag, full at rpm 0 and gone by
        // the rpm where the linear thrust crosses zero.
        thrust = tLin;
        const float rpmZero = (a > 0.0f) ? -b / a : 0.0f;
        if (vel > 0.0f && rpmZero > 0.0f){
          const float f = clamp(1.0f - m.rpm / rpmZero, 0.0f, 1.0f);
          const float diskArea = 0.25f * float(M_PI) * ts.propDiameter * ts.propDiameter;
          thrust -= 0.5f * TS_RHO * vel * vel * diskArea * ts.propStoppedCd * f * f;
        }
      }

      // rpm step, implicit in the motor's back-EMF and the prop load (the
      // old clamp to the no-load rpm also blocked windmilling past it)
      const float netTorque = mTorque - pTorque;
      const float J = std::max(init.propInertia, 1e-8f);
      const float rpmPerNms = 60.0f / (2.0f * float(M_PI)) / J;   // rpm/s per N m
      const float kMotor = 8.3f / (std::max(kV, 0.0001f) * std::max(kV, 0.0001f)
                                   * std::max(R, 0.0001f));
      const float kProp = ts.hasPropCoeffs ? kPropC
                        : (b + 2.0f * a * m.rpm) * ts.thrustScale * init.propTorqueFactor;
      const float k = std::max(kMotor + kProp, 0.0f);              // -d(net)/d(rpm)
      const float h = static_cast<float>(dt);
      m.rpm += netTorque * rpmPerNms * h / (1.0f + rpmPerNms * k * h);

      m.current = current;
      m.mTorque = mTorque;
      m.pTorque = pTorque;
      m.netTorque = netTorque;
      m.thrust = thrust;

      // airframe reaction torque about x_a: -(spin dir) * motor torque
      resTorqueX += -static_cast<float>(ts.motorSpinDir[i]) * mTorque;
    }

    return resTorqueX;
  }

  // --- battery, same model as Physics -------------------------------------------

  void TailsitterPhysics::updateBat(double dt){
    const auto& init = mSimState->stateInit;
    auto& bat = mSimState->batteryState;
    const double capFull = std::max(init.quadBatCapacity, 1.0f);
    const auto& ts = init.tailsitter;
    if (ts.batOcvN >= 2) {
      // the fitted curve, over mAh drawn from full
      const float q = static_cast<float>(capFull - bat.batCapacity);
      int k = 0;
      while (k < ts.batOcvN - 2 && q > ts.batOcvMah[k + 1]) k++;
      const float q0 = ts.batOcvMah[k], q1 = ts.batOcvMah[k + 1];
      const float f = clamp((q - q0) / std::max(q1 - q0, 1e-6f), 0.0f, 1.0f);
      bat.batVoltage = (ts.batOcvV[k] + f * (ts.batOcvV[k + 1] - ts.batOcvV[k]))
          * init.quadBatCellCount;
    } else {
      bat.batVoltage = mBatVoltageCurve.sample(
          1.0f - static_cast<float>(bat.batCapacity / capFull))
          * init.quadBatCellCount;
    }
    bat.batVoltage = std::max(bat.batVoltage, 0.1f);

    const float pwmSum = mSimState->motorsState[0].pwm
                       + mSimState->motorsState[1].pwm;
    const float powerFactor = std::max(0.0f, pwmSum / 2.0f);
    const float powerFactor2 = powerFactor * powerFactor;
    const float chargeFactorInv = 1.0f - static_cast<float>(bat.batCapacity) /
        std::max(init.quadBatCapacityCharged, 1.0f);
    float vSag;
    if (ts.batR0 > 0.0f) {
      // resistive: on the current drawn last step (the motors' current
      // depends on this voltage; at the physics rate the lag is nothing)
      const float cells = static_cast<float>(init.quadBatCellCount);
      const float I = static_cast<float>(bat.amperage);
      const float a = 1.0f - expf(-static_cast<float>(dt) / std::max(ts.batTau, 1e-3f));
      bat.batVp += (ts.batR1 * cells * I - bat.batVp) * a;
      vSag = ts.batR0 * cells * I + bat.batVp;
    } else {
      vSag = init.maxVoltageSag * powerFactor2
          + init.maxVoltageSag * chargeFactorInv * chargeFactorInv * powerFactor2;
    }
    bat.batVoltageSag = clamp(bat.batVoltage - vSag, 0.0f, 100.0f);

    float batteryCurrent = 0.0f;
    for (int i = 0; i < 2; i++){
      batteryCurrent += fabsf(mSimState->motorsState[i].current)
                      * clamp(motorPwm(i), 0.0f, 1.0f);
    }
    batteryCurrent += mSimState->stateInit.tailsitter.avionicsCurrent;
    double currentmAs = batteryCurrent / 3.6;
    const double mAMin = std::min(0.2, 0.5 /
        std::max(bat.batVoltageSag, 0.01f));
    currentmAs = std::max(currentmAs, mAMin);
    bat.amperage = currentmAs * 3.6;
    bat.batCapacity -= currentmAs * dt;
    bat.mAhDrawn = init.quadBatCapacityCharged - bat.batCapacity;
  }

  // --- main step ----------------------------------------------------------------

  void TailsitterPhysics::updateRotation(double dt, StateInput& state){
    // world-frame quaternion integration, identical to Physics::updateRotation
    vec3 angularVelocity;
    copy(angularVelocity, state.angularVelocity);

    mat3 rotation;
    copy(rotation, state.rotation);
    quat q = mat3_to_quat(rotation);

    quat qw = {angularVelocity[0], angularVelocity[1], angularVelocity[2], 0.0f};
    quat qdot = quat_multiply(qw, q);
    const float hdt = 0.5f * static_cast<float>(dt);
    q[0] += qdot[0] * hdt;
    q[1] += qdot[1] * hdt;
    q[2] += qdot[2] * hdt;
    q[3] += qdot[3] * hdt;
    q = quat_normalize(q);

    mat3 nr = quat_to_mat3(q);
    copy(state.rotation, nr);
  }

  void TailsitterPhysics::updatePhysics(double dt){
    const auto& ts = mSimState->stateInit.tailsitter;
    StateInput& state = mSimState->stateInput;

    updateServos(dt);
    const float torqueX = calculateMotors(dt);

    mat3 basis;
    copy(basis, state.rotation);
    const mat3 basisA = basis * transpose(SIM_TO_AERO);

    vec3 vW; copy(vW, state.linearVelocity);
    vec3 wW; copy(wW, state.angularVelocity);
    vec3 windW; copy(windW, state.wind);
    const vec3 vAir = vW - windW;                  // the motion through the air

    const float tMean = 0.5f * (mSimState->motorsState[0].thrust + mSimState->motorsState[1].thrust);
    const float tSplit = 0.5f * ts.yawAuthorityScale
                       * (mSimState->motorsState[0].thrust - mSimState->motorsState[1].thrust);
    const float thrust[2] = {tMean + tSplit, tMean - tSplit};

    vec3 fAero, mAero;
    computeForces(vAir, wW, basis, mServoDeg[0], mServoDeg[1], thrust,
                  fAero, mAero);
    const vec3 fStripSum = fAero, mStripSum = mAero;

    // thrust force along +x_a plus its moment arms
    const float motorXAero = ts.cgX - ts.motorXAft;
    const vec3 motorArm[2] = {
      {motorXAero,  ts.motorY, ts.motorZ + ts.cgZ},
      {motorXAero, -ts.motorY, ts.motorZ + ts.cgZ},
    };
    for (int i = 0; i < 2; i++){
      const vec3 fT{thrust[i], 0.0f, 0.0f};
      fAero = fAero + fT;
      mAero = mAero + cross(motorArm[i], fT);
    }
    // motor reaction torque (props counter-rotating cancels in hover)
    mAero[0] += torqueX;
    // rotor spin gyroscopic: -(w x L), L = J * dir * rpm along +x_a
    const float jProp = std::max(mSimState->stateInit.propInertia, 0.0f);
    const vec3 wA = xform_inv(basisA, wW);
    for (int i = 0; i < 2; i++){
      const float l = jProp * static_cast<float>(ts.motorSpinDir[i])
                    * (mSimState->motorsState[i].rpm * 2.0f * float(M_PI) / 60.0f);
      const vec3 lvec{l, 0.0f, 0.0f};
      mAero = mAero - cross(wA, lvec);
    }

    // forces to world, integrate velocity
    // diagnostics: airflow at the CG and the moment split
    {
      StateOutput& so = mSimState->stateOutput;
      const vec3 vAc = xform_inv(basisA, vAir);
      const float V = length(vAc);
      so.airspeed = V;
      so.alphaDeg = atan2f(vAc[2], vAc[0]) * 180.0f / float(M_PI);
      so.betaDeg = (V > 1e-3f) ? asinf(clamp(vAc[1] / V, -1.0f, 1.0f)) * 180.0f / float(M_PI) : 0.0f;
      for (int k = 0; k < 3; k++){
        so.aeroForce[k] = fStripSum[k];
        so.aeroMoment[k] = mStripSum[k];
        so.propMoment[k] = mAero[k] - mStripSum[k];
      }
      // the elevons' share: the same flow with both elevons neutral
      if (mDiagnostics){
        const int32_t stalled[2] = {mStalled[0], mStalled[1]};
        vec3 fBare, mBare;
        computeForces(vAir, wW, basis, 0.0f, 0.0f, thrust, fBare, mBare);
        mStalled[0] = stalled[0];
        mStalled[1] = stalled[1];
        for (int k = 0; k < 3; k++) so.elevonMoment[k] = mStripSum[k] - mBare[k];
      }
      so.thrustN[0] = thrust[0];
      so.thrustN[1] = thrust[1];
      so.stalledStrips[0] = mStalled[0];
      so.stalledStrips[1] = mStalled[1];
      so.numStrips = static_cast<int32_t>(mStrips.size());
    }

    vec3 fW = xform(basisA, fAero);
    const vec3 grav{0.0f, -TS_G * std::max(ts.mass, 1e-3f), 0.0f};
    fW = fW + grav;

    vec3 acc = fW / std::max(ts.mass, 1e-3f);
    // on the ground (StateInput.contact, set by the host): held at rest until the
    // forces lift it, the accelerometer reading the ground's reaction
    if (state.contact && acc[1] <= 0.0f) {
      acc = vec3{0.0f, 0.0f, 0.0f};
      vW = vec3{0.0f, 0.0f, 0.0f};
    }
    mSimState->acceleration = acc;
    vec3 linVel = vW + acc * static_cast<float>(dt);
    copy(state.linearVelocity, linVel);

    // moments in aero body frame, integrate omega
    const vec3 wAx = xform_inv(basisA, wW);
    const vec3 iw = matVec(mInertia, wAx);
    const vec3 gyroT = cross(wAx, iw);
    const vec3 wDot = matVec(mInvInertia, mAero - gyroT);
    vec3 wNewA = wAx + wDot * static_cast<float>(dt);
    wNewA = clamp(wNewA, -100.0f, 100.0f);
    vec3 wNewW = xform(basisA, wNewA);
    copy(state.angularVelocity, wNewW);

    updateRotation(dt, state);

    updateBat(dt);

    // outputs
    mat3 basisOut;
    copy(basisOut, state.rotation);
    quat orientation = mat3_to_quat(basisOut);
    mSimState->stateOutput.orientation.w = orientation[3];
    mSimState->stateOutput.orientation.x = orientation[0];
    mSimState->stateOutput.orientation.y = orientation[1];
    mSimState->stateOutput.orientation.z = orientation[2];
    mSimState->stateOutput.angularVelocity = state.angularVelocity;
    mSimState->stateOutput.linearVelocity = state.linearVelocity;

    for (int i = 0; i < 2; i++){
      const MotorState& m = mSimState->motorsState[i];
      mSimState->stateOutput.motorOutput[i] = motorPwm(i);   // per side, like rpm
      mSimState->stateOutput.motorRpm[i] = m.rpm;
      mSimState->stateOutput.motorTorque[i] = m.mTorque;
      mSimState->stateOutput.propellerTorque[i] = m.pTorque;
      mSimState->stateOutput.netTorque[i] = m.netTorque;
      mSimState->stateOutput.thrust[i] = m.thrust;
      mSimState->stateOutput.motorCurrent[i] = m.current;
      mSimState->stateOutput.motorT[i] = m.temp;
      mSimState->stateOutput.motorStatus[i] = m.status;
    }
    // the loaded (terminal) voltage: what the motors and the FC's meter see
    mSimState->stateOutput.batteryVoltage = mSimState->batteryState.batVoltageSag;
  }

  void TailsitterPhysics::repair(){
    mSimState->batteryState.batCapacity =
        mSimState->stateInit.quadBatCapacityCharged;
    for (int i = 0; i < 2; i++){
      mSimState->motorsState[i].temp = mSimState->stateInit.ambientTemp;
      mSimState->motorsState[i].status = MotorStatus::MotorNone;
    }
  }

  void TailsitterPhysics::reset(){
    mSimState->acceleration = {0.0f, 0.0f, 0.0f};
    mSimState->stateInput.linearVelocity = {0.0f, 0.0f, 0.0f};
    mSimState->stateInput.angularVelocity = {0.0f, 0.0f, 0.0f};
  }

}
