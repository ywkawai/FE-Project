/*
 * @par Description
 * The user-defined part of the time integration (mod_user of
 * test/case/inertia_gravity_wave of model/atm_nonhydro3d): with USER_do of
 * PARAM_USER, the history item PRES_diff.
 *
 * TODO: a base class (mod_user_base) and one file for each test case.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

#include "atmos/atmos_component.hpp"

namespace ScaleDG {

class User {
public:
    //! Reads PARAM_USER and registers the history item. Call it after AtmosComponent is made.
    explicit User(const std::string& conf);
    //! Called before the history of the atmosphere (Fortran USER_calc_tendency).
    void CalcTendency(AtmosComponent& atmos);

private:
    int hist_id_pres_diff_ = -1;
};

}  // namespace ScaleDG
