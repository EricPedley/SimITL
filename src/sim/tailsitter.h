#ifndef TAILSITTER_PHYSICS_H
#define TAILSITTER_PHYSICS_H

#include <cstring>
#include <vector>

#include "state.h"
#include "util/SampleCurve.h"
#include "util/LowPassFilter.h"

namespace SimITL{

  /**
   * 6-DOF physics for the dual-motor tailsitter flying wing.
   *
   * Internal aerodynamics work in an aerospace body frame
   *   x_a = forward (nose), y_a = right wing tip, z_a = down,
   * which relates to SimITL's sim body frame by a fixed permutation
   *   x_s = -y_a  (port),  y_s = -z_a  (dorsal),  z_s = +x_a  (nose).
   * That permutation plus the bf.cpp sensor remapping
   *   (sensor = (-gyro[2], +gyro[0], -gyro[1])) and the configured
   * align_board_yaw = 180 makes Betaflight's internal body axes coincide
   * with the aerospace axes, so BF roll/pitch/yaw mean the right things.
   *
   * The strip model, section coefficients and all constants are shared with
   * sim/wing_jax.py in the parent repo (the design optimizer's model); the two
   * implementations are checked against each other over a state grid (see
   * sim/test_wing_equiv.py).
   */
  class TailsitterPhysics{
    public:
      TailsitterPhysics() = default;
      ~TailsitterPhysics() = default;

      bool checkSimState();
      void setSimState(SimState* state);
      void initState(const StateInit& state);
      void updateCommands(CommandType commands);
      void updateState(const StateInput& state);
      void updateGyro(double dt);
      void updatePhysics(double dt);
      // The diagnostic outputs (the elevons' share of the moment needs a
      // second force evaluation) are read once per simitl_update, so the
      // sim computes them on its last substep only.
      void setDiagnostics(bool on){ mDiagnostics = on; }

      // Force/moment evaluation in the aerospace body frame, exposed for the
      // equivalence test against the Python reference. F in N, M in N.m.
      // Does not touch integration state.
      void computeForces(const vec3& velWorld, const vec3& omegaWorld,
                         const mat3& basis,
                         float elevonDegL, float elevonDegR,
                         const float thrustN[2],
                         vec3& outForceAero, vec3& outMomentAero) const;

    private:
      struct Strip {
        float y;        // spanwise centre, m (aerospace y, +right)
        float dy;       // strip width, m
        float chord;    // local chord, m
        float leX;      // local LE, m aft of root LE
        float a1, a2;   // camber coefficients
        float tc;       // thickness ratio
        int   flapSide; // -1 none, 0 left elevon, 1 right elevon
        float flapFrac; // share of the strip's width on the elevon
        float twist;    // section incidence vs the root, rad, nose-up +
        float lam;      // quarter-chord sweep of the strip's panel, rad
        float lamHinge; // hinge-line sweep, rad
        float xh;       // hinge chord fraction at the strip
        float gam;      // dihedral of the strip's panel, rad, tips up +
        float zUp;      // leading-edge height above the root chord plane, m
        float lift;     // fraction of its lift kept (0 past the sweep cutoff)
        float xLift;    // where its lift acts, m aft of the root LE
        float clMax;    // from the correlation (evaluated lazily per Re)
        // the untwisted section frame (s-hat along the c/4 line outboard,
        // the normal down, the chord), the width across the span in the y-z
        // plane, and the bound leg's length over that (lifting line)
        vec3 sHat, zDown, cFlat;
        float ds, kLen;
        bool wing;      // on the wing, not a winglet (wash and elevon only here)
        float u0, u1, uc, side;   // a winglet strip's edges and centre in u
      };

      void buildStrips();
      void buildLattice();
      void loft(float ay, float& chord, float& le, float& zUp) const;
      void wingletLoft(float u, float out[8]) const;   // chord le y z tc a1 a2 twist
      void wingletPoint(float u, float side, double xi, double out[3]) const;
      float inducedVelocity(float thrustN, float vInf, float diskArea) const;
      float clMaxFor(const Strip& s, float re) const;
      void sectionClCdCm(const Strip& s, float alphaEffRad,
                         float& cl, float& cd, float& cm) const;
      void updateServos(double dt);
      float calculateMotors(double dt);
      float motorPwm(int side) const;  // BF command for {right, left}
      void updateBat(double dt);
      void updateRotation(double dt, StateInput& state);
      void repair();
      void reset();

      SimState* mSimState = nullptr;
      std::vector<Strip> mStrips;
      // Vortex lattice (see sim/wing_jax.py): VLM_CHORD panels per strip,
      // geometry only, built once in buildLattice.  Points in aero axes
      // about the CG.
      static constexpr int VLM_FRONT = 3, VLM_AFT = 2, VLM_CHORD = VLM_FRONT + VLM_AFT;
      // (double: the products run over N = 165 terms, and float rounding
      // there is ~1e-5 of the force -- cheap to avoid)
      std::vector<double> mVlmInv;    // N x N inverse influence (row-major)
      std::vector<double> mVlmG;      // N x n: inverse times the strip-sum
      std::vector<double> mVlmH;      // n x n: strip sums of mVlmG
      std::vector<vec3> mVlmP;        // flow-tangency points
      std::vector<float> mVlmSlope;   // camber-line slope angle at each point
      std::vector<char> mVlmFlap;     // panel is on the elevon
      std::vector<vec3> mVlmLa, mVlmMa, mVlmLb, mVlmMb;  // legs over the wing
      std::vector<float> mVlmW2d;     // 2D circulation rows (unit chord), per strip
      float mAspectRatio = 4.0f;
      float mWingArea = 0.0f;
      float mCdmax = 1.5f;

      // inertia tensor, aerospace body frame (flat array, row-major)
      float mInertia[9] = {};
      float mInvInertia[9] = {};

      // servo dynamic state, deg of elevon deflection {left, right}
      float mServoDeg[2] = {0.0f, 0.0f};
      // written by computeForces for the diagnostics output
      mutable int32_t mStalled[2] = {0, 0};
      bool mDiagnostics = true;

      SampleCurve mBatVoltageCurve{{
        {-0.06, 4.4  }, //allows overcharge
        {0.0,   4.2  },
        {0.01,  4.05 },
        {0.04,  3.97 },
        {0.50,  3.85 },
        {0.60,  3.7  },
        {0.85,  3.63 },
        {1.0,   3.49 },
        {1.01,  3.4  },
        {1.03,  3.3  },
        {1.06,  3.0  },
        {1.08,  0.0  }
      }};
  };
}

#endif // TAILSITTER_PHYSICS_H
