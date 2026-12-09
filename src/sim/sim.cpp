#include "sim.h"

#include <chrono>
#include <cstdint>
#include <stdio.h>
#include <cmath>
#include <stdexcept>

namespace SimITL{

  // 20kHz scheduler, is enough to run PID at 8khz
  const int64_t FREQUENCY = 8e3;//20e3;
  const int64_t DELTA = 1e6 / FREQUENCY;

  Sim& Sim::getInstance() {
    static Sim simulator;
    return simulator;
  }

  Sim::Sim()
  {
    mPhysics.setSimState(&mSimState);
    mTailsitter.setSimState(&mSimState);
  }

  Sim::~Sim() {
    running = false;          // signal the wsThread to exit
    if(wsThread.joinable()) {
      wsThread.join();      // wait for it (it sleeps 10ms per iteration)
    }
  }

  std::chrono::system_clock::time_point start;

  void wsUpdateThread(Sim * sim){
    sim->wsThreadRunning = true;
    while (sim->running) {
      BF::updateSerial();
      std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    sim->wsThreadRunning = false;
    fmt::print("wsThread end!!\n");
  }

  void Sim::init(const StateInit& stateInit) {
    initImpl(stateInit, true);
  }

  void Sim::initHeadless(const StateInit& stateInit) {
    initImpl(stateInit, false);
  }

  void Sim::setMotorOverride(const std::array<float, 4>& pwm) {
    for (float value : pwm) {
      if (!std::isfinite(value) || value < 0.0f || value > 1.0f) {
        throw std::invalid_argument("Motor PWM must be finite and in [0,1]");
      }
    }
    motorOverride = pwm;
  }

  void Sim::clearMotorOverride() {
    motorOverride.reset();
  }

  void Sim::initImpl(const StateInit& stateInit, bool serialThread) {
    running = true;
    motorOverride.reset();

    if(serialThread && !wsThreadRunning){
      fmt::print("Starting ws update thread\n");
      wsThread = std::thread(wsUpdateThread, this);
    }

    if (stateInit.vehicleType == VehicleTailsitter) {
      mTailsitter.initState(stateInit);
    } else {
      mPhysics.initState(stateInit);
    }

    //reset rc data to valid data...
    BF::resetRcData();

    fmt::print("Initializing betaflight\n");
    BF::setEepromFileName((const char *)stateInit.eepromName);
    BF::initPhase1();   // (upstream split init() into phases)
    BF::initPhase2();
    BF::initPhase3();

    start = hr_clock::now();
  }

  void Sim::reinitPhysics(const StateInit& stateInit){
    if (stateInit.vehicleType == VehicleTailsitter) {
      mTailsitter.initState(stateInit);
    } else {
      mPhysics.initState(stateInit);
    }
  }

  void Sim::update(const StateInput& stateInput){
    if(!mPhysics.checkSimState()){
      return; // no SimState, no sim!
    }

    int64_t stateUpdateDelta = static_cast<int64_t>(stateInput.delta * 1000000.0);

    if(stateUpdateDelta > static_cast<int64_t>(100000)){
      stateUpdateDelta = static_cast<int64_t>(100000);
    }
    if(stateUpdateDelta < static_cast<int64_t>(0)){
      stateUpdateDelta = static_cast<int64_t>(1);
    }
    
    total_delta += stateUpdateDelta;

    if (!stateInput.openLoop) {
        // In closed-loop mode, feed RC data to Betaflight for PID processing.
        BF::setRcData(stateInput.rcData);
    }

    if (mSimState.stateInit.vehicleType == VehicleTailsitter) {
      mTailsitter.updateState(stateInput);
    } else {
      mPhysics.updateState(stateInput);
    }

    //rc data is updated independently
    simStep();
  }

  const StateOutput& Sim::getStateUpdate() const{
    return mSimState.stateOutput;
  }

  void Sim::command(const CommandType cmd){
    if (mSimState.stateInit.vehicleType == VehicleTailsitter) {
      mTailsitter.updateCommands(cmd);
    } else {
      mPhysics.updateCommands(cmd);
    }
  };

  void Sim::simStep() {
    for (auto k = 0u; (total_delta - DELTA) >= 0; k++) {
      total_delta -= DELTA;
      const double dt = static_cast<double>(DELTA) / 1e6f;

      const bool isTailsitter =
          mSimState.stateInit.vehicleType == VehicleTailsitter;

      if (isTailsitter) {
        mTailsitter.updateGyro(dt);
      } else {
        mPhysics.updateGyro(dt);
      }

      if (mSimState.stateInput.openLoop) {
          // Open-loop: drive motors directly from input, bypassing Betaflight PID
          for (int i = 0; i < 4; i++) {
              mSimState.motorsState[i].pwm = mSimState.stateInput.motorPwm[i];
          }
      } else {
          // Closed-loop: run Betaflight PID to compute motor outputs from RC
          BF::update(DELTA, mSimState);
          if (motorOverride) {
              mSimState.armed = true;
              for (int i = 0; i < 4; i++) {
                  mSimState.motorsState[i].pwm = (*motorOverride)[i];
              }
              BF::setTelemetryMotorPwm(*motorOverride);
          }
      }

      if (isTailsitter) {
        mTailsitter.setDiagnostics(total_delta < DELTA);   // last substep
        mTailsitter.updatePhysics(dt);
      } else {
        mPhysics.updatePhysics(dt);
      }
    }
  }

  void Sim::stop(){
    // stopping the ws coms kind of corrupts managed memory of the engine under linux...
    /*
    running = false;

    BF::stopSerial();

    if(wsThread.joinable()){
      wsThread.join();
    }
    */
  }

}