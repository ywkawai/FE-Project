#include "scale_meshutil_1d.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>

#include "scale_meshutil_common.hpp"

namespace FElib {
namespace mesh {
namespace meshutil1d {

namespace {
void Require(bool cond, const char* who, const char* what)
{
    if (!cond) throw std::invalid_argument(std::string(who) + ": " + what);
}
}  // namespace

void GenLineDomain(HostView<Real, 2> pos_v, HostView<int, 2> EToV, Real xmin, Real xmax, HostView<const Real, 1> Fx)
{
    const std::size_t ne = EToV.extent(0);
    const std::size_t nv = ne + 1;
    Require(EToV.extent(1) == 2, "GenLineDomain", "EToV must be (Ne, 2)");
    Require(pos_v.extent(0) == nv && pos_v.extent(1) == 1, "GenLineDomain", "pos_v must be (Ne+1, 1)");
    Require(Fx.empty() || Fx.extent(0) == nv, "GenLineDomain", "Fx must have Ne+1 entries");

    for (std::size_t i = 0; i < nv; ++i) {
        pos_v(i, 0) = Fx.empty() ? (xmax - xmin) * static_cast<Real>(i) / static_cast<Real>(nv - 1) + xmin : Fx(i);
    }
    for (std::size_t i = 0; i < ne; ++i) {
        EToV(i, 0) = static_cast<int>(i);
        EToV(i, 1) = static_cast<int>(i + 1);
    }
}

void GenConnectivity(HostView<int, 2> EToE, HostView<int, 2> EToF, HostView<const int, 2> EToV)
{
    const std::size_t ne = EToV.extent(0);
    Require(EToV.extent(1) == 2, "GenConnectivity", "EToV must be (Ne, 2)");
    Require(EToE.extent(0) == ne && EToE.extent(1) == 2, "GenConnectivity", "EToE must be (Ne, 2)");

    // Face f of element ke is the vertex EToV(ke, f).
    std::vector<int> face_vertices(ne * 2);
    for (std::size_t f = 0; f < 2; ++f) {
        for (std::size_t ke = 0; ke < ne; ++ke) face_vertices[ke + f * ne] = EToV(ke, f);
    }
    meshutil::GenConnectivityFromFaces(std::move(face_vertices), 1, EToE, EToF);
}

void BuildInteriorMap(HostView<int, 2> VMapM, HostView<int, 2> VMapP, HostView<int, 2> MapM, HostView<int, 2> MapP,
                      HostView<const Real, 3> pos_en, HostView<const Real, 2> pos_ev, HostView<const int, 2> EToE,
                      HostView<const int, 2> EToF, HostView<const int, 2> EToV, HostView<const int, 2> Fmask)
{
    const char* who = "BuildInteriorMap";
    const std::size_t np = pos_en.extent(0);
    const std::size_t ne = pos_en.extent(1);
    const std::size_t nfp = Fmask.extent(0);
    const std::size_t nfaces = Fmask.extent(1);
    const std::size_t nfpTot = nfp * nfaces;
    Require(pos_en.extent(2) == 1 && pos_ev.extent(1) == 1, who, "pos_en/pos_ev must be 1D coordinates");
    Require(EToE.extent(0) == ne && EToE.extent(1) == nfaces && EToF.extent(0) == ne && EToF.extent(1) == nfaces,
            who, "EToE/EToF must be (Ne, Nfaces)");
    Require(EToV.extent(0) == ne && EToV.extent(1) == 2 && nfaces == 2, who, "EToV must be (Ne, 2)");
    for (auto v : {VMapM, VMapP, MapM, MapP}) {
        Require(v.extent(0) == nfpTot && v.extent(1) == ne, who, "the maps must be (NfpTot, Ne)");
    }

    const auto x = [&](int node) { return pos_en(static_cast<std::size_t>(node) % np, static_cast<std::size_t>(node) / np, 0); };

    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t f = 0; f < nfaces; ++f) {
            for (std::size_t p = 0; p < nfp; ++p) {
                const std::size_t fp = p + f * nfp;
                MapM(fp, ke) = MapP(fp, ke) = static_cast<int>(fp + ke * nfpTot);
                VMapM(fp, ke) = Fmask(p, f) + static_cast<int>(ke * np);
                VMapP(fp, ke) = -1;
            }
        }
    }

    for (std::size_t k1 = 0; k1 < ne; ++k1) {
        for (std::size_t f1 = 0; f1 < nfaces; ++f1) {
            const std::size_t k2 = static_cast<std::size_t>(EToE(k1, f1));
            const std::size_t f2 = static_cast<std::size_t>(EToF(k1, f1));
            const Real dv = pos_ev(static_cast<std::size_t>(EToV(k1, f1)), 0)
                          - pos_ev(static_cast<std::size_t>(EToV(k1, (f1 + 1) % nfaces)), 0);
            const Real refd2 = dv * dv;
            for (std::size_t idP = 0; idP < nfp; ++idP) {
                for (std::size_t idM = 0; idM < nfp; ++idM) {
                    const Real d = x(VMapM(idM + f1 * nfp, k1)) - x(VMapM(idP + f2 * nfp, k2));
                    if (d * d / refd2 < 1.0E-14) {
                        VMapP(idM + f1 * nfp, k1) = VMapM(idP + f2 * nfp, k2);
                        MapP(idM + f1 * nfp, k1) = static_cast<int>(idP + f2 * nfp + k2 * nfpTot);
                    }
                }
            }
        }
    }
}

std::vector<int> GenPatchBoundaryMap(HostView<int, 2> VMapP, HostView<const Real, 3> pos_en, Real xmin, Real xmax,
                                     HostView<const int, 2> Fmask)
{
    const char* who = "GenPatchBoundaryMap";
    const std::size_t np = pos_en.extent(0);
    const std::size_t ne = pos_en.extent(1);
    const std::size_t nfp = Fmask.extent(0);
    const std::size_t nfaces = Fmask.extent(1);
    Require(VMapP.extent(0) == nfp * nfaces && VMapP.extent(1) == ne, who, "VMapP must be (NfpTot, Ne)");
    Require(xmax != xmin, who, "xmax must differ from xmin");

    constexpr Real kNodeTol = 1.0E-12;
    const Real rdomx = 1.0 / (xmax - xmin);
    const Real rbc[2] = {xmin, xmax};

    // (element, face) pairs on each boundary of the local mesh, in element order.
    std::vector<std::size_t> elem_ids[2], face_ids[2];
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t f = 0; f < nfaces; ++f) {
            Real x = 0.0;
            for (std::size_t p = 0; p < nfp; ++p) {
                x += pos_en(static_cast<std::size_t>(Fmask(p, f)), ke, 0) / static_cast<Real>(nfp);
            }
            for (int b = 0; b < 2; ++b) {
                if (std::abs(x - rbc[b]) * rdomx < kNodeTol) {
                    elem_ids[b].push_back(ke);
                    face_ids[b].push_back(f);
                }
            }
        }
    }

    std::vector<int> VMapB;
    for (int b = 0; b < 2; ++b) {
        for (std::size_t i = 0; i < elem_ids[b].size(); ++i) {
            const std::size_t ke = elem_ids[b][i], f = face_ids[b][i];
            for (std::size_t p = 0; p < nfp; ++p) {
                VMapP(p + f * nfp, ke) = static_cast<int>(np * ne + VMapB.size());
                VMapB.push_back(Fmask(p, f) + static_cast<int>(ke * np));
            }
        }
    }
    return VMapB;
}

std::vector<int> GenPatchBoundaryMapWide(HostView<const int, 1> VMapB, int halo_size, int Np)
{
    const char* who = "GenPatchBoundaryMapWide";
    Require(VMapB.extent(0) == 2, who, "VMapB must have 2 entries");
    Require(halo_size >= 1 && halo_size <= Np, who, "halo_size must be in [1, Np]");

    const std::size_t h = static_cast<std::size_t>(halo_size);
    std::vector<int> out(2 * h);
    for (std::size_t ph = 0; ph < h; ++ph) {
        out[ph] = VMapB(0) + static_cast<int>(ph);
        out[h + ph] = VMapB(1) - static_cast<int>(ph);
    }
    return out;
}

void BuildGlobalMap(HostView<int, 1> panelID_table, HostView<int, 1> pi_table, HostView<int, 2> tileID_map,
                    HostView<int, 2> tileFaceID_map, HostView<int, 2> tilePanelID_map)
{
    const char* who = "BuildGlobalMap";
    const std::size_t ntile = panelID_table.extent(0);
    Require(ntile >= 1 && pi_table.extent(0) == ntile, who, "panelID_table/pi_table must have Ntile >= 1 entries");
    for (auto v : {tileID_map, tileFaceID_map, tilePanelID_map}) {
        Require(v.extent(0) == 2 && v.extent(1) == ntile, who, "the tile maps must be (2, Ntile)");
    }

    // Vertex IDs of the tile boundaries; both ends of the domain are -1, so
    // that they are matched as one vertex (the Fortran nodesID_1d).
    const std::size_t nv = ntile + 1;
    std::vector<int> node_id(nv, -1);
    for (std::size_t i = 1; i + 1 < nv; ++i) node_id[i] = static_cast<int>(i - 1);

    std::vector<int> EToV_buf(ntile * 2), EToE_buf(ntile * 2), EToF_buf(ntile * 2);
    const HostView<int, 2> EToV(EToV_buf.data(), ntile, 2);
    for (std::size_t t = 0; t < ntile; ++t) {
        panelID_table(t) = 0;
        pi_table(t) = static_cast<int>(t);
        EToV(t, 0) = node_id[t];
        EToV(t, 1) = node_id[t + 1];
    }
    const HostView<int, 2> EToE(EToE_buf.data(), ntile, 2), EToF(EToF_buf.data(), ntile, 2);
    GenConnectivity(EToE, EToF, EToV);

    for (std::size_t t = 0; t < ntile; ++t) {
        for (std::size_t f = 0; f < 2; ++f) {
            tileID_map(f, t) = EToE(t, f);
            tileFaceID_map(f, t) = EToF(t, f);
            tilePanelID_map(f, t) = panelID_table(static_cast<std::size_t>(EToE(t, f)));
        }
    }
}

}  // namespace meshutil1d
}  // namespace mesh
}  // namespace FElib
