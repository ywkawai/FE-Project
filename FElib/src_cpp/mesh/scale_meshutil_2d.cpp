#include "scale_meshutil_2d.hpp"

#include <utility>

#include "scale_meshutil_common.hpp"
#include "utility/omp_pragma.hpp"

namespace FElib {
namespace mesh {
namespace meshutil2d {

using meshutil::HasShape;
using meshutil::Require;

namespace {

constexpr int kNfaces = 4;

//! Vertices (local indices in EToV) of each face, in the Fortran order.
constexpr int kFaceVertex[kNfaces][2] = {{0, 1}, {1, 3}, {3, 2}, {2, 0}};

//! Sets the vertices EToV (Ne, 4) of a grid of Ne_x x Ne_y quadrilaterals.
void SetEToV(HostView<int, 2> EToV, int Ne_x, int Ne_y)
{
    const int Nv_x = Ne_x + 1;
    const auto nodeID = [=](int i, int j) { return i + j * Nv_x; };
    for (int j = 0; j < Ne_y; ++j) {
        for (int i = 0; i < Ne_x; ++i) {
            const int n = i + j * Ne_x;
            EToV(n, 0) = nodeID(i, j);
            EToV(n, 1) = nodeID(i + 1, j);
            EToV(n, 2) = nodeID(i, j + 1);
            EToV(n, 3) = nodeID(i + 1, j + 1);
        }
    }
}

}  // namespace

void GenRectDomain(HostView<Real, 2> pos_v, HostView<int, 2> EToV, int Ke_x, Real xmin, Real xmax, int Ke_y,
                   Real ymin, Real ymax)
{
    const char* who = "GenRectDomain";
    Require(Ke_x >= 1 && Ke_y >= 1, who, "Ke_x and Ke_y must be >= 1");
    const int NvX = Ke_x + 1, NvY = Ke_y + 1;
    Require(HasShape(pos_v, NvX * NvY, 2), who, "pos_v must be ((Ke_x+1)*(Ke_y+1), 2)");
    Require(HasShape(EToV, Ke_x * Ke_y, 4), who, "EToV must be (Ke_x*Ke_y, 4)");

    for (int j = 0; j < NvY; ++j) {
        for (int i = 0; i < NvX; ++i) {
            const int n = i + j * NvX;
            pos_v(n, 0) = (xmax - xmin) * i / Ke_x + xmin;
            pos_v(n, 1) = (ymax - ymin) * j / Ke_y + ymin;
        }
    }
    SetEToV(EToV, Ke_x, Ke_y);
}

void GenConnectivity(HostView<int, 2> EToE, HostView<int, 2> EToF, HostView<const int, 2> EToV)
{
    const int Ne = EToV.extent(0);
    Require(HasShape(EToV, Ne, 4), "GenConnectivity", "EToV must be (Ne, 4)");
    Require(HasShape(EToE, Ne, kNfaces), "GenConnectivity", "EToE must be (Ne, 4)");

    std::vector<int> face_vertices;
    face_vertices.reserve(EToE.size() * 2);
    for (int f = 0; f < kNfaces; ++f) {
        for (int ke = 0; ke < Ne; ++ke) {
            for (int v : kFaceVertex[f]) face_vertices.push_back(EToV(ke, v));
        }
    }
    meshutil::GenConnectivityFromFaces(std::move(face_vertices), 2, EToE, EToF);
}

void BuildInteriorMap(HostView<int, 2> VMapM, HostView<int, 2> VMapP, HostView<int, 2> MapM, HostView<int, 2> MapP,
                      HostView<const Real, 3> pos_en, HostView<const int, 2> EToE, HostView<const int, 2> EToF,
                      HostView<const int, 2> Fmask)
{
    const char* who = "BuildInteriorMap";
    const int Np = pos_en.extent(0), Ne = pos_en.extent(1);
    const int Nfp = Fmask.extent(0), Nfaces = Fmask.extent(1), NfpTot = Nfp * Nfaces;
    Require(HasShape(pos_en, Np, Ne, 2), who, "pos_en must be (Np, Ne, 2)");
    Require(HasShape(EToE, Ne, Nfaces) && HasShape(EToF, Ne, Nfaces), who, "EToE/EToF must be (Ne, Nfaces)");
    for (auto map : {VMapM, VMapP, MapM, MapP}) {
        Require(HasShape(map, NfpTot, Ne), who, "the maps must be (NfpTot, Ne)");
    }

    // 1. The own side
    FELIB_OMP(omp parallel for)
    for (int ke = 0; ke < Ne; ++ke) {
        for (int f = 0; f < Nfaces; ++f) {
            for (int p = 0; p < Nfp; ++p) {
                const int fp = p + f * Nfp;
                MapM(fp, ke) = fp + ke * NfpTot;
                VMapM(fp, ke) = Fmask(p, f) + ke * Np;
            }
        }
    }

    // 2. The neighbor side: the nearest node of the neighboring face
    // Squared distance between node p1 of element ke1 and node p2 of element ke2
    const auto dist2 = [&](int p1, int ke1, int p2, int ke2) {
        const Real dx = pos_en(p1, ke1, 0) - pos_en(p2, ke2, 0);
        const Real dy = pos_en(p1, ke1, 1) - pos_en(p2, ke2, 1);
        return dx * dx + dy * dy;
    };
    FELIB_OMP(omp parallel for)
    for (int ke1 = 0; ke1 < Ne; ++ke1) {
        for (int f1 = 0; f1 < Nfaces; ++f1) {
            const int ke2 = EToE(ke1, f1), f2 = EToF(ke1, f1);
            const meshutil::FaceNodeMatcher matcher(
                Nfp, [&](int i) { return dist2(Fmask(0, f2), ke2, Fmask(i, f2), ke2); });
            for (int idM = 0; idM < Nfp; ++idM) {
                const int pM = Fmask(idM, f1);
                const int idP = matcher.Find(idM, [&](int i) { return dist2(pM, ke1, Fmask(i, f2), ke2); });
                VMapP(idM + f1 * Nfp, ke1) = VMapM(idP + f2 * Nfp, ke2);
                MapP(idM + f1 * Nfp, ke1) = MapM(idP + f2 * Nfp, ke2);
            }
        }
    }
}

std::vector<int> GenPatchBoundaryMap(HostView<int, 2> VMapP, HostView<const Real, 3> pos_en, Real xmin, Real xmax,
                                     Real ymin, Real ymax, HostView<const int, 2> Fmask)
{
    const char* who = "GenPatchBoundaryMap";
    const int Np = pos_en.extent(0), Ne = pos_en.extent(1);
    const int Nfp = Fmask.extent(0), Nfaces = Fmask.extent(1);
    Require(HasShape(pos_en, Np, Ne, 2), who, "pos_en must be (Np, Ne, 2)");
    Require(HasShape(VMapP, Nfp * Nfaces, Ne), who, "VMapP must be (NfpTot, Ne)");
    Require(xmax != xmin && ymax != ymin, who, "the extent must not be empty");

    // 1. Find the element faces on each boundary of the local mesh.
    const Real rdomx = 1.0 / (xmax - xmin), rdomy = 1.0 / (ymax - ymin);
    meshutil::BoundaryFaces faces_b[4];
    for (int ke = 0; ke < Ne; ++ke) {
        for (int f = 0; f < Nfaces; ++f) {
            Real x = 0.0, y = 0.0;
            for (int p = 0; p < Nfp; ++p) {
                x += pos_en(Fmask(p, f), ke, 0) / Nfp;
                y += pos_en(Fmask(p, f), ke, 1) / Nfp;
            }
            meshutil::EvalDomainBoundary(faces_b[0], y, ymin, ke, f, rdomy);
            meshutil::EvalDomainBoundary(faces_b[1], x, xmax, ke, f, rdomx);
            meshutil::EvalDomainBoundary(faces_b[2], y, ymax, ke, f, rdomy);
            meshutil::EvalDomainBoundary(faces_b[3], x, xmin, ke, f, rdomx);
        }
    }

    // 2. Number the boundary nodes.
    std::vector<int> VMapB;
    for (const auto& faces : faces_b) meshutil::AppendPatchBoundary(VMapB, VMapP, faces, Fmask, 0, Np);
    return VMapB;
}

std::vector<int> GenPatchBoundaryMapWide(HostView<const int, 1> VMapB, int halo_size, int NeX, int NeY, int Nfp)
{
    const char* who = "GenPatchBoundaryMapWide";
    Require(NeX >= 1 && NeY >= 1 && Nfp >= 1, who, "NeX, NeY and Nfp must be >= 1");
    Require(halo_size >= 1 && halo_size <= Nfp, who, "halo_size must be in [1, Nfp]");
    Require(HasShape(VMapB, 2 * (NeX + NeY) * Nfp), who, "VMapB must have 2*(NeX+NeY)*Nfp entries");

    const int Nface[4] = {NeX, NeY, NeX, NeY};
    return meshutil::WidenPatchBoundary(VMapB, Nface, Nfp, Nfp, halo_size);
}

void BuildGlobalMap(HostView<int, 1> panelID_table, HostView<int, 1> pi_table, HostView<int, 1> pj_table,
                    HostView<int, 2> tileID_map, HostView<int, 2> tileFaceID_map, HostView<int, 2> tilePanelID_map,
                    bool isPeriodicX, bool isPeriodicY, int Ne_x, int Ne_y)
{
    const char* who = "BuildGlobalMap";
    Require(Ne_x >= 1 && Ne_y >= 1, who, "Ne_x and Ne_y must be >= 1");
    const int Ntile = Ne_x * Ne_y;
    for (auto table : {panelID_table, pi_table, pj_table}) {
        Require(HasShape(table, Ntile), who, "the tables must have Ne_x*Ne_y entries");
    }
    for (auto map : {tileID_map, tileFaceID_map, tilePanelID_map}) {
        Require(HasShape(map, kNfaces, Ntile), who, "the tile maps must be (4, Ne_x*Ne_y)");
    }

    // 1. Position of each tile
    const auto tile = [=](int i, int j) { return i + j * Ne_x; };
    for (int j = 0; j < Ne_y; ++j) {
        for (int i = 0; i < Ne_x; ++i) {
            const int tileID = tile(i, j);
            panelID_table(tileID) = 0;
            pi_table(tileID) = i;
            pj_table(tileID) = j;
        }
    }

    // 2. Neighbors of each tile, with the tiles as the elements of a mesh
    std::vector<int> EToV_buf(Ntile * 4), EToE_buf(Ntile * kNfaces), EToF_buf(Ntile * kNfaces);
    const HostView<int, 2> EToV(EToV_buf.data(), Ntile, 4);
    const HostView<int, 2> EToE(EToE_buf.data(), Ntile, kNfaces), EToF(EToF_buf.data(), Ntile, kNfaces);
    SetEToV(EToV, Ne_x, Ne_y);
    GenConnectivity(EToE, EToF, EToV);
    meshutil::SetTileMaps(tileID_map, tileFaceID_map, tilePanelID_map, EToE, EToF, panelID_table);

    // 3. Periodic boundaries: connect face f of a tile on the boundary to face f_R of the tile on the other side
    const auto connect = [&](int tileID, int f, int tileID_R, int f_R) {
        tileID_map(f, tileID) = tileID_R;
        tileFaceID_map(f, tileID) = f_R;
    };
    for (int tileID = 0; tileID < Ntile; ++tileID) {
        const int i = pi_table(tileID), j = pj_table(tileID);
        if (isPeriodicX && i == 0) connect(tileID, 3, tile(Ne_x - 1, j), 1);
        if (isPeriodicX && i == Ne_x - 1) connect(tileID, 1, tile(0, j), 3);
        if (isPeriodicY && j == 0) connect(tileID, 0, tile(i, Ne_y - 1), 2);
        if (isPeriodicY && j == Ne_y - 1) connect(tileID, 2, tile(i, 0), 0);
    }
}

}  // namespace meshutil2d
}  // namespace mesh
}  // namespace FElib
