/*
 * @par Description
 * See mktopo.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "preprocess/mktopo.hpp"

#include <cmath>
#include <stdexcept>

#include "atmos/atmos_mesh_gm.hpp"
#include "felib/file.hpp"
#include "preprocess/mkinit_util.hpp"
#include "preprocess/mktopo_util.hpp"

namespace ScaleDG {

using namespace FElib;
using common::ReadNamelist;
using data::MeshField2D;
using std::size_t;

namespace {

//! PARAM_MKTOPO
struct MkTopoParams {
    std::string toponame = "NONE";
    std::string OUT_BASENAME = "";
    std::string OUT_VARNAME = "topo";
    std::string OUT_TITLE = "SCALE-DG TOPOGRAPHY";
    std::string OUT_DTYPE = "DEFAULT";
};

MkTopoParams ReadMkTopoParams(const std::string& conf)
{
    MkTopoParams p;
    ReadNamelist(conf, "PARAM_MKTOPO",
                 {{"toponame", p.toponame},
                  {"OUT_BASENAME", p.OUT_BASENAME},
                  {"OUT_VARNAME", p.OUT_VARNAME},
                  {"OUT_TITLE", p.OUT_TITLE},
                  {"OUT_DTYPE", p.OUT_DTYPE}},
                 "MKTOPO_setup");
    return p;
}

//! topo = f(x, y) at the nodes of the interior elements (host).
template <typename F>
void SetNodes(MeshField2D& topo, F f)
{
    for (int n = 0; n < topo.LocalMeshNum(); ++n) {
        const auto& lcmesh = topo.Mesh().LocalMesh(n);
        const auto pos = lcmesh.pos_en();
        const auto h = topo.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(lcmesh.Ne()); ++ke) {
            for (size_t p = 0; p < h.extent(0); ++p) h(p, ke) = f(pos(p, ke, 0), pos(p, ke, 1));
        }
    }
}

void Flat(const std::string& conf, MeshField2D& topo)
{
    Real FLAT_HEIGHT = 100.0;
    ReadNamelist(conf, "PARAM_MKTOPO_FLAT", {{"FLAT_HEIGHT", FLAT_HEIGHT}}, "MKTOPO_flat");
    SetNodes(topo, [=](Real, Real) { return FLAT_HEIGHT; });
}

void BellShape(const std::string& conf, MeshField2D& topo)
{
    Real BELL_cx = 0.0, BELL_cy = 0.0, BELL_R = 2.0e3, BELL_HEIGHT = 100.0;
    bool BELL_QUASI_2D = false;
#define NML(v) {#v, v}
    ReadNamelist(conf, "PARAM_MKTOPO_BELLSHAPE",
                 {NML(BELL_cx), NML(BELL_cy), NML(BELL_R), NML(BELL_HEIGHT), NML(BELL_QUASI_2D)}, "MKTOPO_bellshape");
    const Real fac_y = BELL_QUASI_2D ? 0.0 : 1.0;
    SetNodes(topo, [=](Real x, Real y) {
        const Real dx = x - BELL_cx, dy = y - BELL_cy;
        const Real r2 = (dx * dx + fac_y * (dy * dy)) / (BELL_R * BELL_R);
        return BELL_HEIGHT / (1.0 + r2);
    });
}

void Schaer(const std::string& conf, MeshField2D& topo)
{
    Real SCHAER_CX = 25.0e3, SCHAER_RX = 5.0e3, SCHAER_LAMBDA = 4.0e3, SCHAER_HEIGHT = 250.0;
    ReadNamelist(conf, "PARAM_MKTOPO_SCHAER",
                 {NML(SCHAER_CX), NML(SCHAER_RX), NML(SCHAER_LAMBDA), NML(SCHAER_HEIGHT)}, "MKTOPO_Schaer");
    const Real pi = common::Const().PI;
    SetNodes(topo, [=](Real x, Real) {
        const Real dx = x - SCHAER_CX;
        const Real c = std::cos(pi * dx / SCHAER_LAMBDA);
        return SCHAER_HEIGHT * std::exp(-(dx * dx) / (SCHAER_RX * SCHAER_RX)) * (c * c);
    });
}

//! topo = f(lon, lat) at the nodes of the interior elements of the global mesh (host).
template <typename F>
void SetNodesLonLat(MeshField2D& topo, F f)
{
    for (int n = 0; n < topo.LocalMeshNum(); ++n) {
        const auto& lcmesh = topo.Mesh().LocalMesh(n);
        const auto lon = lcmesh.lon(), lat = lcmesh.lat();
        const auto h = topo.Local(n).val();
        for (size_t ke = 0; ke < static_cast<size_t>(lcmesh.Ne()); ++ke) {
            for (size_t p = 0; p < h.extent(0); ++p) h(p, ke) = f(lon(p, ke), lat(p, ke));
        }
    }
}

void BellShapeGlobal(const std::string& conf, MeshField2D& topo)
{
    Real BELL_Clon = 0.0, BELL_Clat = 0.0, BELL_R = 2.0e3, BELL_HEIGHT = 100.0;
    ReadNamelist(conf, "PARAM_MKTOPO_BELLSHAPE_GLOBAL",
                 {NML(BELL_Clon), NML(BELL_Clat), NML(BELL_R), NML(BELL_HEIGHT)}, "MKTOPO_bellshape_global");
    const Real fac = common::Const().RADIUS / BELL_R;
    SetNodesLonLat(topo, [=](Real lon, Real lat) {
        const Real r = fac * mkinit_util::CentralAngle(lon, lat, BELL_Clon, BELL_Clat);
        return BELL_HEIGHT / (1.0 + r * r);
    });
}

//! The Schaer-type mountain on the sphere (Klemp et al. 2015, JAMES, 7, 1155-1177).
void SchaerGlobal(const std::string& conf, MeshField2D& topo)
{
    const Real pi = common::Const().PI, radius = common::Const().RADIUS;
    Real SCHAER_Clon = 0.25 * pi, SCHAER_Clat = 0.0, SCHAER_R = radius * 3.0 / 4.0 * pi;
    Real SCHAER_LAMBDA = radius * pi / 16.0, SCHAER_HEIGHT = 2000.0;
    int SCHAER_SHAPE_ID = 1;
    bool quasi_2D_flag = false;
    ReadNamelist(conf, "PARAM_MKTOPO_SCHAER_GLOBAL",
                 {NML(SCHAER_Clon), NML(SCHAER_Clat), NML(SCHAER_R), NML(SCHAER_LAMBDA), NML(SCHAER_SHAPE_ID),
                  NML(SCHAER_HEIGHT), NML(quasi_2D_flag)},
                 "MKTOPO_Schaer_global");
#undef NML
    // Fortran uses undefined values for the other IDs.
    if (SCHAER_SHAPE_ID != 1 && SCHAER_SHAPE_ID != 2) {
        throw std::invalid_argument("PARAM_MKTOPO_SCHAER_GLOBAL: SCHAER_SHAPE_ID must be 1 (Gaussian) or 2 (cosine)");
    }
    SetNodesLonLat(topo, [=](Real lon, Real lat) {
        const Real r = radius * (quasi_2D_flag ? std::abs(lon - SCHAER_Clon)
                                               : mkinit_util::CentralAngle(lon, lat, SCHAER_Clon, SCHAER_Clat));
        const Real s = r / SCHAER_R;
        Real shape = 0.0;
        if (SCHAER_SHAPE_ID == 1) {
            shape = std::exp(-(s * s));
        } else if (s < 1.0) {
            shape = 0.5 * (1.0 + std::cos(pi * s));
        }
        if (quasi_2D_flag) shape *= std::cos(lat);
        const Real c = std::cos(pi * r / SCHAER_LAMBDA);
        return SCHAER_HEIGHT * shape * (c * c);
    });
}

void BarocWaveGlobalJW2006(const std::string& conf, MeshField2D& topo)
{
    Real ETA0 = 0.252, U0 = 35.0;
    ReadNamelist(conf, "PARAM_MKTOPO_BAROCWAVE_GLOBAL_JW2006", {{"ETA0", ETA0}, {"U0", U0}},
                 "MKTOPO_barocwave_JW2006");
    SetNodesLonLat(topo, [=](Real, Real lat) { return mktopo_util::BarocWaveGlobalJW2006(U0, ETA0, lat); });
}

}  // namespace

bool MkTopo(const std::string& conf, AtmosMesh& mesh)
{
    const std::string name = ReadMkTopoParams(conf).toponame;
    if (name == "NONE") return false;
    const bool global_mesh = dynamic_cast<const AtmosMeshGM*>(&mesh) != nullptr;
    // Fortran does not check it.
    if ((name == "BELLSHAPE" || name == "SCHAER") && global_mesh) {
        throw std::invalid_argument("PARAM_MKTOPO: " + name + " is only for the regional mesh");
    }
    if ((name == "BELLSHAPE_GLOBAL" || name == "SCHAER_GLOBAL" || name == "BAROCWAVE_GLOBAL_JW2006") && !global_mesh) {
        throw std::invalid_argument("PARAM_MKTOPO: " + name + " is only for the global mesh");
    }
    MeshField2D& topo = mesh.Topography().Topo();
    if (name == "FLAT") {
        Flat(conf, topo);
    } else if (name == "BELLSHAPE") {
        BellShape(conf, topo);
    } else if (name == "SCHAER") {
        Schaer(conf, topo);
    } else if (name == "BELLSHAPE_GLOBAL") {
        BellShapeGlobal(conf, topo);
    } else if (name == "SCHAER_GLOBAL") {
        SchaerGlobal(conf, topo);
    } else if (name == "BAROCWAVE_GLOBAL_JW2006") {
        BarocWaveGlobalJW2006(conf, topo);
    } else if (name == "INPUT_FILE") {
        std::string IN_BASENAME = "", VARNAME = "topo";
        ReadNamelist(conf, "PARAM_MKTOPO_INPUT_FILE", {{"IN_BASENAME", IN_BASENAME}, {"VARNAME", VARNAME}},
                     "MKTOPO_input_file");
        if (IN_BASENAME.empty()) throw std::invalid_argument("PARAM_MKTOPO_INPUT_FILE: IN_BASENAME is empty");
        mesh.ReadTopography(IN_BASENAME, VARNAME);
    } else {
        throw std::invalid_argument("PARAM_MKTOPO: toponame is unknown or not supported: " + name);
    }
    mesh.SetupVCoordinate();
    return true;
}

void MkTopoWrite(const std::string& conf, const AtmosMesh& mesh, int myrank)
{
    const MkTopoParams p = ReadMkTopoParams(conf);
    if (p.OUT_BASENAME.empty()) throw std::invalid_argument("PARAM_MKTOPO: OUT_BASENAME is empty");
    const auto& topo = mesh.Topography().Topo();
    const common::TimeState st = common::TimeManagerState();

    file::FileBaseMeshField file(1, mesh.Mesh().Mesh2D());
    if (!file.Create(p.OUT_BASENAME, p.OUT_TITLE, p.OUT_DTYPE, myrank)) {
        file.PutGlobalAttributeTime(
            {st.nowdate[0], st.nowdate[1], st.nowdate[2], st.nowdate[3], st.nowdate[4], st.nowdate[5]}, st.nowsubsec);
    }
    file.DefVar(p.OUT_VARNAME, topo.Unit(), "TOPOGRAPHY", 0, mesh::MeshBase2D::kDimTypeID_XY, p.OUT_DTYPE);
    file.EndDef();
    file.WriteVar(0, topo, st.nowdaysec, st.nowdaysec);
    file.Close();
}

}  // namespace ScaleDG
