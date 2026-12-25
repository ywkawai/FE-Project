/*
 * @par Description
 * See mktopo.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "preprocess/mktopo.hpp"

#include <cmath>
#include <stdexcept>

#include "felib/file.hpp"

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
#undef NML
    const Real pi = common::Const().PI;
    SetNodes(topo, [=](Real x, Real) {
        const Real dx = x - SCHAER_CX;
        const Real c = std::cos(pi * dx / SCHAER_LAMBDA);
        return SCHAER_HEIGHT * std::exp(-(dx * dx) / (SCHAER_RX * SCHAER_RX)) * (c * c);
    });
}

}  // namespace

bool MkTopo(const std::string& conf, AtmosMesh& mesh)
{
    const std::string name = ReadMkTopoParams(conf).toponame;
    if (name == "NONE") return false;
    if (dynamic_cast<const mesh::MeshCubedSphereDom3D*>(&mesh.Mesh())) {
        throw std::invalid_argument("PARAM_MKTOPO: the topography is not supported yet on the global mesh");
    }
    MeshField2D& topo = mesh.Topography().Topo();
    if (name == "FLAT") {
        Flat(conf, topo);
    } else if (name == "BELLSHAPE") {
        BellShape(conf, topo);
    } else if (name == "SCHAER") {
        Schaer(conf, topo);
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
