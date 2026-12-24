/*
 * @par Description
 * See user.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "user/user.hpp"

namespace ScaleDG {

using FElib::data::MeshField3D;
using FElib::file::FileHistoryMeshField;

User::User(const std::string& conf)
{
    bool USER_do = false;
    FElib::common::ReadNamelist(conf, "PARAM_USER", {{"USER_do", USER_do}}, "USER_setup");
    if (USER_do) hist_id_pres_diff_ = FileHistoryMeshField::Reg("PRES_diff", "perturbation of PRES", "Pa", "XYZ");
}

void User::CalcTendency(AtmosComponent& atmos)
{
    if (hist_id_pres_diff_ <= 0 || !FileHistoryMeshField::Query(hist_id_pres_diff_)) return;
    MeshField3D pres_diff("PRES_diff", "Pa", atmos.Mesh().Mesh());
    atmos.Vars().CalcDiagVar("PRES_diff", pres_diff);
    atmos.Hist().Put(hist_id_pres_diff_, pres_diff);
}

}  // namespace ScaleDG
