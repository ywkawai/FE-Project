/*
 * @par Description
 * The user-defined part of the model (mod_user_base and mod_experiment of
 * model/atm_nonhydro3d): the initial state of an experiment, and the operations
 * added to the time integration.
 *
 * Each test case has a file user.cpp, which defines a class derived from UserBase
 * and the function MakeUser, and is linked to the programs (USER_SRC of the
 * Makefile; src/user/user.cpp by default):
 *
 *   class User : public UserBase {
 *   public:
 *       explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)) {}
 *       void MkInit(const std::string& conf, AtmosComponent& atmos) override { ... }
 *   };
 *   std::unique_ptr<UserBase> ScaleDG::MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }
 *
 * Differences from the Fortran version:
 *  - The initial state is set by MkInit directly, without Experiment.
 *  - The tracers are registered in RegisterTracers (Fortran: in setup).
 *  - The history items are registered in RegisterOutput, which only the time
 *    integration calls.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <memory>
#include <string>

#include "atmos/atmos_component.hpp"
#include "ocean/ocean_component.hpp"

namespace ScaleDG {

class UserBase {
public:
    explicit UserBase(bool user_do) : user_do_(user_do) {}
    virtual ~UserBase() = default;
    UserBase(const UserBase&) = delete;
    UserBase& operator=(const UserBase&) = delete;

    //! USER_do of PARAM_USER: whether the operations of the time integration are done.
    bool UserDo() const noexcept { return user_do_; }

    //! Both programs, before the atmosphere is made: registers the tracers with
    //! FElib::common::TracerRegist (TRACER_regist in Fortran USER_setup).
    virtual void RegisterTracers() {}

    //! Preprocess: sets the initial state. The specific heats are those of the
    //! dry air and the other variables, including the tracers, are zero. The values must be set on the device.
    //! @throws std::logic_error if it is not overridden.
    virtual void MkInit(const std::string& conf, AtmosComponent& atmos);
    //! Preprocess, only with the ocean (PARAM_OCEAN): sets its initial state after MkInit (Fortran mkinit_ocn).
    //! All the variables are zero. The values must be set on the device.
    virtual void MkInitOcean(const std::string&, OceanComponent&) {}

    //! Time integration, once after the setup of the atmosphere: sets the variables of the processes, such
    //! as the surface temperature (Fortran setup_vars). The restart data are not read yet.
    virtual void SetupVars(AtmosComponent&) {}
    //! Time integration, once after SetupVars: registers the history items.
    virtual void RegisterOutput(AtmosComponent&) {}
    //! Each step, before the update of the atmosphere.
    virtual void UpdatePre(AtmosComponent&) {}
    //! Each step, after the update of the atmosphere.
    virtual void Update(AtmosComponent&) {}
    //! Each step in which the atmosphere is updated (and after the restart data are read), before the
    //! history of the atmosphere. The tendencies of the physics (AtmosVars::PhyTends, TracerTends) are
    //! zero; those added here are used until the next call. The output interval of the history items put
    //! here must be a multiple of the time step of the atmosphere.
    virtual void CalcTendency(AtmosComponent&) {}

protected:
    //! Reads PARAM_USER with the only key USER_do (default: false).
    static bool ReadUserDo(const std::string& conf);

private:
    bool user_do_;
};

//! Makes the user part of the test case. Defined in the file user.cpp linked to the programs.
std::unique_ptr<UserBase> MakeUser(const std::string& conf);

}  // namespace ScaleDG
