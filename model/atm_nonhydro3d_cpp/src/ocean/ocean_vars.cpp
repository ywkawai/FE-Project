/*
 * @par Description
 * See ocean_vars.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "ocean/ocean_vars.hpp"

#include <stdexcept>
#include <vector>

#include "utility/parallel_for.hpp"

namespace ScaleDG {

using namespace FElib;
using data::VariableInfo;
using std::size_t;

namespace {

using V = OceanVars;

// PRGVAR_VARINFO
std::vector<VariableInfo> PrgInfo()
{
    return {{V::THERM, "OCEAN_THERM", "ocean temperature", "K", 1, "XYZ_O", "sea_water_temperature"},
            {V::SALT, "OCEAN_SALT", "ocean salinity", "PSU", 1, "XYZ_O", "sea_water_salinity"},
            {V::WVEL, "OCEAN_WVEL", "ocean w-velocity", "m/s", 1, "XYZ_O", "vertical_sea_water_velocity"},
            {V::UVEL, "OCEAN_UVEL", "ocean u-velocity", "m/s", 1, "XYZ_O", "eastward_sea_water_velocity"},
            {V::VVEL, "OCEAN_VVEL", "ocean v-velocity", "m/s", 1, "XYZ_O", "northward_sea_water_velocity"}};
}

// AUXVAR2D_VARINFO
std::vector<VariableInfo> Aux2DInfo()
{
    return {{V::SFC_TEMP, "OCEAN_SFC_TEMP", "ocean surface temperature", "K", 1, "XY_O", "sea_surface_temperature"},
            {V::SFC_ALB_IR_dir, "OCEAN_SFC_ALB_IR_DIR", "ocean surface albedo IR (direct)", "1", 1, "XY_O",
             "sea_surface_albedo_ir_dir"},
            {V::SFC_ALB_IR_dif, "OCEAN_SFC_ALB_IR_DIF", "ocean surface albedo IR (diffuse)", "1", 1, "XY_O",
             "sea_surface_albedo_ir_dif"},
            {V::SFC_ALB_NIR_dir, "OCEAN_SFC_ALB_NIR_DIR", "ocean surface albedo NIR (direct)", "1", 1, "XY_O",
             "sea_surface_albedo_nir_dir"},
            {V::SFC_ALB_NIR_dif, "OCEAN_SFC_ALB_NIR_DIF", "ocean surface albedo NIR (diffuse)", "1", 1, "XY_O",
             "sea_surface_albedo_nir_dif"},
            {V::SFC_ALB_VIS_dir, "OCEAN_SFC_ALB_VIS_DIR", "ocean surface albedo VIS (direct)", "1", 1, "XY_O",
             "sea_surface_albedo_vis_dir"},
            {V::SFC_ALB_VIS_dif, "OCEAN_SFC_ALB_VIS_DIF", "ocean surface albedo VIS (diffuse)", "1", 1, "XY_O",
             "sea_surface_albedo_vis_dif"}};
}

// The fields below are not output: they have no names in Fortran.
std::vector<VariableInfo> AtmInfo()
{
    return {{V::ATM_SFC_DENS, "ATM_SFC_DENS", "", "kg/m3", 2, "XY_O", ""},
            {V::ATM_SFC_PRES, "ATM_SFC_PRES", "", "Pa", 2, "XY_O", ""},
            {V::ATM_TEMP, "ATM_TEMP", "", "K", 2, "XY_O", ""},
            {V::ATM_W, "ATM_W", "", "m/s", 2, "XY_O", ""},
            {V::ATM_U, "ATM_U", "", "m/s", 2, "XY_O", ""},
            {V::ATM_V, "ATM_V", "", "m/s", 2, "XY_O", ""},
            {V::ATM_QV, "ATM_QV", "", "kg/kg", 2, "XY_O", ""},
            {V::ATM_SW_dn, "ATM_SW_dn", "", "W/m2", 2, "XY_O", ""},
            {V::ATM_LW_dn, "ATM_LW_dn", "", "W/m2", 2, "XY_O", ""},
            {V::ATM_ZLEV, "ATM_ZLEV", "", "m", 2, "XY_O", ""}};
}
std::vector<VariableInfo> SflxInfo()
{
    return {{V::SFLX_MW, "SFLX_MW", "", "kg/m/s2", 2, "XY_O", ""},
            {V::SFLX_MU, "SFLX_MU", "", "kg/m/s2", 2, "XY_O", ""},
            {V::SFLX_MV, "SFLX_MV", "", "kg/m/s2", 2, "XY_O", ""},
            {V::SFLX_SH, "SFLX_SH", "", "W/m2", 2, "XY_O", ""},
            {V::SFLX_LH, "SFLX_LH", "", "W/m2", 2, "XY_O", ""},
            {V::SFLX_QV, "SFLX_QV", "", "kg/m2/s", 2, "XY_O", ""}};
}

constexpr int kDimXYZ = mesh::MeshBase3D::kDimTypeID_XYZ;
constexpr int kDimXY = mesh::MeshBase3D::kDimTypeID_XY;

}  // namespace

OceanVars::OceanVars(const OceanMesh& mesh, const std::string& conf, file::FileRestartMeshField& restart)
    : mesh_(&mesh),
      prg_(mesh.Mesh(), PrgInfo()),
      aux2d_(mesh.Mesh().Mesh2D(), Aux2DInfo()),
      atm_(mesh.Mesh().Mesh2D(), AtmInfo()),
      sflx_(mesh.Mesh().Mesh2D(), SflxInfo()),
      rhoh_("RHOH_p", "J/m3/s", mesh.Mesh()),
      restart_(restart, "OCEAN", kPrgNum + kAux2DNum, mesh.Mesh(), "_O")
{
    if (common::Namelist::FromFile(conf).HasGroup("PARAM_OCEAN_VARS_RESTART")) {
        throw std::invalid_argument("PARAM_OCEAN_VARS_RESTART is not supported (use PARAM_RESTART)");
    }
}

void OceanVars::SetSfcTemp()
{
    const auto elem = mesh_->Elem().DeviceData();
    const size_t top = static_cast<size_t>(mesh_->Elem().Nnode_v()) - 1;
    for (int n = 0; n < mesh_->Mesh().LocalMeshNum(); ++n) {
        const auto& lc = mesh_->Mesh().LocalMesh(n);
        const size_t ne2d = static_cast<size_t>(lc.Ne2D()), ke_top = static_cast<size_t>(lc.Ne()) - ne2d;
        const auto hslice = elem.Hslice;
        const auto therm = prg_[THERM].Local(n).DeviceData().val;
        const auto sfc_temp = aux2d_[SFC_TEMP].Local(n).DeviceData().val;
        utility::ParallelFor(sfc_temp.extent(0), ne2d, [=](size_t h, size_t ke) {
            sfc_temp(h, ke) = therm(static_cast<size_t>(hslice(h, top)), ke_top + ke);
        });
    }
    utility::Fence();
}

void OceanVars::RegisterOutput()
{
    for (int i = 0; i < kPrgNum; ++i) {
        prg_.RegisterHistory(i);
        prg_.RegisterMonitor(i, "OCN3D");
    }
    for (int i = 0; i < kAux2DNum; ++i) aux2d_.RegisterHistory(i);
}

void OceanVars::History(const file::FileHistoryMeshField& hist) const
{
    prg_.PutHistory(hist);
    aux2d_.PutHistory(hist);
}

void OceanVars::WriteRestartPrep(MPI_Comm comm)
{
    restart_.Create();
    MPI_Barrier(comm);
    int vid = 0;
    for (int i = 0; i < kPrgNum; ++i) restart_.DefVar(prg_[i], prg_.Info(i).DESC, vid++, kDimXYZ);
    for (int i = 0; i < kAux2DNum; ++i) restart_.DefVar(aux2d_[i], aux2d_.Info(i).DESC, vid++, kDimXY);
}

void OceanVars::WriteRestart()
{
    restart_.EndDef();
    int vid = 0;
    for (const auto& f : prg_) restart_.WriteVar(vid++, f);
    for (const auto& f : aux2d_) restart_.WriteVar(vid++, f);
}

void OceanVars::ReadRestart()
{
    restart_.Open();
    for (int i = 0; i < kPrgNum; ++i) restart_.ReadVar(kDimXYZ, prg_.Info(i).NAME, prg_[i]);
    for (int i = 0; i < kAux2DNum; ++i) restart_.ReadVar(kDimXY, aux2d_.Info(i).NAME, aux2d_[i]);
    restart_.Close();
}

}  // namespace ScaleDG
