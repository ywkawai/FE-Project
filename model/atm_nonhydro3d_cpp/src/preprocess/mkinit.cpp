/*
 * @par Description
 * See mkinit.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "preprocess/mkinit.hpp"

namespace ScaleDG {

bool MkInit(const std::string& conf, AtmosComponent& atmos, UserBase& user)
{
    std::string initname = "NONE";
    FElib::common::ReadNamelist(conf, "PARAM_MKINIT", {{"initname", initname}}, "MKINIT_setup");
    if (initname == "NONE") return false;
    atmos.Vars().CalcSpecificHeat();  // the dry air; the other variables are zero
    user.MkInit(conf, atmos);
    return true;
}

}  // namespace ScaleDG
