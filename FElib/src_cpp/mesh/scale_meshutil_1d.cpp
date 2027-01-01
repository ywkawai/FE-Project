#include "scale_meshutil_1d.hpp"

#include <utility>

#include "scale_meshutil_common.hpp"

namespace FElib {
namespace mesh {
namespace meshutil1d {

using meshutil::HasShape;
using meshutil::Require;

void GenLineDomain(HostView<Real, 2> pos_v, HostView<int, 2> EToV, Real xmin, Real xmax, HostView<const Real, 1> Fx)
{
    const int Ne = EToV.extent(0), Nv = Ne + 1;
    Require(HasShape(EToV, Ne, 2), "GenLineDomain", "EToV must be (Ne, 2)");
    Require(HasShape(pos_v, Nv, 1), "GenLineDomain", "pos_v must be (Ne+1, 1)");
    Require(Fx.empty() || HasShape(Fx, Nv), "GenLineDomain", "Fx must have Ne+1 entries");

    for (int i = 0; i < Nv; ++i) pos_v(i, 0) = Fx.empty() ? (xmax - xmin) * i / Ne + xmin : Fx(i);
    for (int ke = 0; ke < Ne; ++ke) {
        EToV(ke, 0) = ke;
        EToV(ke, 1) = ke + 1;
    }
}

void GenConnectivity(HostView<int, 2> EToE, HostView<int, 2> EToF, HostView<const int, 2> EToV)
{
    const int Ne = EToV.extent(0);
    Require(HasShape(EToV, Ne, 2), "GenConnectivity", "EToV must be (Ne, 2)");
    Require(HasShape(EToE, Ne, 2), "GenConnectivity", "EToE must be (Ne, 2)");

    // Face f of element ke is the vertex EToV(ke, f).
    std::vector<int> face_vertices(EToV.data(), EToV.data() + EToV.size());
    meshutil::GenConnectivityFromFaces(std::move(face_vertices), 1, EToE, EToF);
}

void BuildInteriorMap(HostView<int, 2> VMapM, HostView<int, 2> VMapP, HostView<int, 2> MapM, HostView<int, 2> MapP,
                      HostView<const Real, 3> pos_en, HostView<const Real, 2> pos_ev, HostView<const int, 2> EToE,
                      HostView<const int, 2> EToF, HostView<const int, 2> EToV, HostView<const int, 2> Fmask)
{
    const char* who = "BuildInteriorMap";
    const int Np = pos_en.extent(0), Ne = pos_en.extent(1);
    const int Nfp = Fmask.extent(0), Nfaces = Fmask.extent(1), NfpTot = Nfp * Nfaces;
    Require(pos_en.extent(2) == 1 && pos_ev.extent(1) == 1, who, "pos_en/pos_ev must be 1D coordinates");
    Require(HasShape(EToE, Ne, Nfaces) && HasShape(EToF, Ne, Nfaces), who, "EToE/EToF must be (Ne, Nfaces)");
    Require(HasShape(EToV, Ne, 2) && Nfaces == 2, who, "EToV must be (Ne, 2)");
    for (auto map : {VMapM, VMapP, MapM, MapP}) {
        Require(HasShape(map, NfpTot, Ne), who, "the maps must be (NfpTot, Ne)");
    }

    // 1. The own side
    for (int ke = 0; ke < Ne; ++ke) {
        for (int f = 0; f < Nfaces; ++f) {
            for (int p = 0; p < Nfp; ++p) {
                const int fp = p + f * Nfp;
                MapM(fp, ke) = MapP(fp, ke) = fp + ke * NfpTot;
                VMapM(fp, ke) = Fmask(p, f) + ke * Np;
                VMapP(fp, ke) = -1;
            }
        }
    }

    // 2. The neighbor side: the node of the neighboring face at the same position
    for (int ke1 = 0; ke1 < Ne; ++ke1) {
        for (int f1 = 0; f1 < Nfaces; ++f1) {
            const int ke2 = EToE(ke1, f1), f2 = EToF(ke1, f1);
            const int v1 = EToV(ke1, f1), v2 = EToV(ke1, (f1 + 1) % Nfaces);
            const Real dv = pos_ev(v1, 0) - pos_ev(v2, 0), refd2 = dv * dv;
            for (int idP = 0; idP < Nfp; ++idP) {
                for (int idM = 0; idM < Nfp; ++idM) {
                    const Real dx = pos_en(Fmask(idM, f1), ke1, 0) - pos_en(Fmask(idP, f2), ke2, 0);
                    if (dx * dx / refd2 < 1.0E-14) {
                        VMapP(idM + f1 * Nfp, ke1) = VMapM(idP + f2 * Nfp, ke2);
                        MapP(idM + f1 * Nfp, ke1) = MapM(idP + f2 * Nfp, ke2);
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
    const int Np = pos_en.extent(0), Ne = pos_en.extent(1);
    const int Nfp = Fmask.extent(0), Nfaces = Fmask.extent(1);
    Require(HasShape(VMapP, Nfp * Nfaces, Ne), who, "VMapP must be (NfpTot, Ne)");
    Require(xmax != xmin, who, "xmax must differ from xmin");

    // 1. Find the element faces on each boundary of the local mesh.
    const Real rdomx = 1.0 / (xmax - xmin);
    meshutil::BoundaryFaces faces_b[2];
    for (int ke = 0; ke < Ne; ++ke) {
        for (int f = 0; f < Nfaces; ++f) {
            Real x = 0.0;
            for (int p = 0; p < Nfp; ++p) x += pos_en(Fmask(p, f), ke, 0) / Nfp;
            meshutil::EvalDomainBoundary(faces_b[0], x, xmin, ke, f, rdomx);
            meshutil::EvalDomainBoundary(faces_b[1], x, xmax, ke, f, rdomx);
        }
    }

    // 2. Number the boundary nodes.
    std::vector<int> VMapB;
    for (const auto& faces : faces_b) meshutil::AppendPatchBoundary(VMapB, VMapP, faces, Fmask, 0, Np);
    return VMapB;
}

std::vector<int> GenPatchBoundaryMapWide(HostView<const int, 1> VMapB, int halo_size, int Np)
{
    const char* who = "GenPatchBoundaryMapWide";
    Require(HasShape(VMapB, 2), who, "VMapB must have 2 entries");
    Require(halo_size >= 1 && halo_size <= Np, who, "halo_size must be in [1, Np]");

    std::vector<int> VMapB2(2 * halo_size);
    for (int ph = 0; ph < halo_size; ++ph) {
        VMapB2[ph] = VMapB(0) + ph;
        VMapB2[halo_size + ph] = VMapB(1) - ph;
    }
    return VMapB2;
}

void BuildGlobalMap(HostView<int, 1> panelID_table, HostView<int, 1> pi_table, HostView<int, 2> tileID_map,
                    HostView<int, 2> tileFaceID_map, HostView<int, 2> tilePanelID_map)
{
    const char* who = "BuildGlobalMap";
    const int Ntile = panelID_table.extent(0);
    Require(Ntile >= 1 && HasShape(pi_table, Ntile), who, "panelID_table/pi_table must have Ntile >= 1 entries");
    for (auto map : {tileID_map, tileFaceID_map, tilePanelID_map}) {
        Require(HasShape(map, 2, Ntile), who, "the tile maps must be (2, Ntile)");
    }

    // Vertices of the tiles; both ends of the domain are the same vertex -1 (periodic).
    std::vector<int> nodesID_1d(Ntile + 1, -1);
    for (int i = 1; i < Ntile; ++i) nodesID_1d[i] = i - 1;

    std::vector<int> EToV_buf(Ntile * 2), EToE_buf(Ntile * 2), EToF_buf(Ntile * 2);
    const HostView<int, 2> EToV(EToV_buf.data(), Ntile, 2);
    for (int tileID = 0; tileID < Ntile; ++tileID) {
        panelID_table(tileID) = 0;
        pi_table(tileID) = tileID;
        EToV(tileID, 0) = nodesID_1d[tileID];
        EToV(tileID, 1) = nodesID_1d[tileID + 1];
    }
    const HostView<int, 2> EToE(EToE_buf.data(), Ntile, 2), EToF(EToF_buf.data(), Ntile, 2);
    GenConnectivity(EToE, EToF, EToV);
    meshutil::SetTileMaps(tileID_map, tileFaceID_map, tilePanelID_map, EToE, EToF, panelID_table);
}

}  // namespace meshutil1d
}  // namespace mesh
}  // namespace FElib
