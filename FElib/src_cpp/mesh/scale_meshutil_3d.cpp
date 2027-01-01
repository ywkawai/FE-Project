#include "scale_meshutil_3d.hpp"

#include <cmath>
#include <utility>

#include "scale_meshutil_common.hpp"
#include "utility/omp_pragma.hpp"

namespace FElib {
namespace mesh {
namespace meshutil3d {

using meshutil::HasShape;
using meshutil::Require;

namespace {

constexpr int kNfaces_h = 4, kNfaces_v = 2, kNfaces = kNfaces_h + kNfaces_v;

//! Vertices (local indices in EToV) of each face, in the Fortran order.
constexpr int kFaceVertex[kNfaces][4] = {{0, 1, 5, 4}, {1, 3, 7, 5}, {3, 2, 6, 7},
                                         {2, 0, 4, 6}, {0, 2, 3, 1}, {4, 5, 7, 6}};

//! The face nodes of an element: Nfp_h nodes of each of the faces 0-3, then Nfp_v of each of the faces 4-5.
struct FaceNodes {
    HostView<const int, 2> Fmask_h, Fmask_v;
    int Nfp_h, Nfp_v, NfpTot;

    FaceNodes(HostView<const int, 2> Fmask_h_, HostView<const int, 2> Fmask_v_)
        : Fmask_h(Fmask_h_), Fmask_v(Fmask_v_), Nfp_h(Fmask_h_.extent(0)), Nfp_v(Fmask_v_.extent(0)),
          NfpTot(kNfaces_h * Nfp_h + kNfaces_v * Nfp_v)
    {
    }

    //! Number of the nodes of face f.
    int Nfp(int f) const { return f < kNfaces_h ? Nfp_h : Nfp_v; }
    //! Index (0 to NfpTot-1) of node p of face f.
    int Index(int p, int f) const
    {
        return f < kNfaces_h ? p + f * Nfp_h : p + kNfaces_h * Nfp_h + (f - kNfaces_h) * Nfp_v;
    }
    //! Volume node of node p of face f.
    int Fmask(int p, int f) const { return f < kNfaces_h ? Fmask_h(p, f) : Fmask_v(p, f - kNfaces_h); }
};

//! Sets the vertices EToV (Ne, 8) of a grid of Ne_x x Ne_y x Ne_z hexahedra.
void SetEToV(HostView<int, 2> EToV, int Ne_x, int Ne_y, int Ne_z)
{
    const int Nv_x = Ne_x + 1, Nv_y = Ne_y + 1;
    const auto nodeID = [=](int i, int j, int k) { return i + j * Nv_x + k * Nv_x * Nv_y; };
    for (int k = 0; k < Ne_z; ++k) {
        for (int j = 0; j < Ne_y; ++j) {
            for (int i = 0; i < Ne_x; ++i) {
                const int n = i + j * Ne_x + k * Ne_x * Ne_y;
                EToV(n, 0) = nodeID(i, j, k);
                EToV(n, 1) = nodeID(i + 1, j, k);
                EToV(n, 2) = nodeID(i, j + 1, k);
                EToV(n, 3) = nodeID(i + 1, j + 1, k);
                EToV(n, 4) = nodeID(i, j, k + 1);
                EToV(n, 5) = nodeID(i + 1, j, k + 1);
                EToV(n, 6) = nodeID(i, j + 1, k + 1);
                EToV(n, 7) = nodeID(i + 1, j + 1, k + 1);
            }
        }
    }
}

}  // namespace

void GenCubeDomain(HostView<Real, 2> pos_v, HostView<int, 2> EToV, int Ke_x, Real xmin, Real xmax, int Ke_y,
                   Real ymin, Real ymax, int Ke_z, Real zmin, Real zmax, HostView<const Real, 1> Fz)
{
    const char* who = "GenCubeDomain";
    Require(Ke_x >= 1 && Ke_y >= 1 && Ke_z >= 1, who, "Ke_x, Ke_y and Ke_z must be >= 1");
    const int NvX = Ke_x + 1, NvY = Ke_y + 1, NvZ = Ke_z + 1;
    Require(HasShape(pos_v, NvX * NvY * NvZ, 3), who, "pos_v must be ((Ke_x+1)*(Ke_y+1)*(Ke_z+1), 3)");
    Require(HasShape(EToV, Ke_x * Ke_y * Ke_z, 8), who, "EToV must be (Ke_x*Ke_y*Ke_z, 8)");
    Require(Fz.empty() || HasShape(Fz, NvZ), who, "Fz must be empty or have Ke_z+1 entries");

    for (int k = 0; k < NvZ; ++k) {
        const Real z = Fz.empty() ? (zmax - zmin) * k / Ke_z + zmin : Fz(k);
        for (int j = 0; j < NvY; ++j) {
            for (int i = 0; i < NvX; ++i) {
                const int n = i + j * NvX + k * NvX * NvY;
                pos_v(n, 0) = (xmax - xmin) * i / Ke_x + xmin;
                pos_v(n, 1) = (ymax - ymin) * j / Ke_y + ymin;
                pos_v(n, 2) = z;
            }
        }
    }
    SetEToV(EToV, Ke_x, Ke_y, Ke_z);
}

void GenConnectivity(HostView<int, 2> EToE, HostView<int, 2> EToF, HostView<const int, 2> EToV)
{
    const int Ne = EToV.extent(0);
    Require(HasShape(EToV, Ne, 8), "GenConnectivity", "EToV must be (Ne, 8)");
    Require(HasShape(EToE, Ne, kNfaces), "GenConnectivity", "EToE must be (Ne, 6)");

    std::vector<int> face_vertices;
    face_vertices.reserve(EToE.size() * 4);
    for (int f = 0; f < kNfaces; ++f) {
        for (int ke = 0; ke < Ne; ++ke) {
            for (int v : kFaceVertex[f]) face_vertices.push_back(EToV(ke, v));
        }
    }
    meshutil::GenConnectivityFromFaces(std::move(face_vertices), 4, EToE, EToF);
}

void BuildInteriorMap(HostView<int, 2> VMapM, HostView<int, 2> VMapP, HostView<int, 2> MapM, HostView<int, 2> MapP,
                      HostView<const Real, 3> pos_en, HostView<const int, 2> EToE, HostView<const int, 2> EToF,
                      HostView<const int, 2> Fmask_h, HostView<const int, 2> Fmask_v)
{
    const char* who = "BuildInteriorMap";
    const int Np = pos_en.extent(0), Ne = pos_en.extent(1);
    const FaceNodes face(Fmask_h, Fmask_v);
    const int NfpTot = face.NfpTot;
    Require(HasShape(pos_en, Np, Ne, 3), who, "pos_en must be (Np, Ne, 3)");
    Require(HasShape(Fmask_h, face.Nfp_h, kNfaces_h) && HasShape(Fmask_v, face.Nfp_v, kNfaces_v), who,
            "Fmask_h must be (Nfp_h, 4) and Fmask_v (Nfp_v, 2)");
    Require(HasShape(EToE, Ne, kNfaces) && HasShape(EToF, Ne, kNfaces), who, "EToE/EToF must be (Ne, 6)");
    for (auto map : {VMapM, VMapP, MapM, MapP}) {
        Require(HasShape(map, NfpTot, Ne), who, "the maps must be (NfpTot, Ne)");
    }

    // 1. The own side
    FELIB_OMP(omp parallel for)
    for (int ke = 0; ke < Ne; ++ke) {
        for (int f = 0; f < kNfaces; ++f) {
            for (int p = 0; p < face.Nfp(f); ++p) {
                const int fp = face.Index(p, f);
                MapM(fp, ke) = fp + ke * NfpTot;
                VMapM(fp, ke) = face.Fmask(p, f) + ke * Np;
            }
        }
    }

    // 2. The neighbor side: the nearest node of the neighboring face
    // Squared distance between node p1 of element ke1 and node p2 of element ke2
    const auto dist2 = [&](int p1, int ke1, int p2, int ke2) {
        const Real dx = pos_en(p1, ke1, 0) - pos_en(p2, ke2, 0);
        const Real dy = pos_en(p1, ke1, 1) - pos_en(p2, ke2, 1);
        const Real dz = pos_en(p1, ke1, 2) - pos_en(p2, ke2, 2);
        return dx * dx + dy * dy + dz * dz;
    };
    FELIB_OMP(omp parallel for)
    for (int ke1 = 0; ke1 < Ne; ++ke1) {
        for (int f1 = 0; f1 < kNfaces; ++f1) {
            const int ke2 = EToE(ke1, f1), f2 = EToF(ke1, f1);
            const meshutil::FaceNodeMatcher matcher(
                face.Nfp(f1), [&](int i) { return dist2(face.Fmask(0, f2), ke2, face.Fmask(i, f2), ke2); });
            for (int idM = 0; idM < face.Nfp(f1); ++idM) {
                const int pM = face.Fmask(idM, f1);
                const int idP = matcher.Find(idM, [&](int i) { return dist2(pM, ke1, face.Fmask(i, f2), ke2); });
                const int fpM = face.Index(idM, f1), fpP = face.Index(idP, f2);
                VMapP(fpM, ke1) = VMapM(fpP, ke2);
                MapP(fpM, ke1) = MapM(fpP, ke2);
            }
        }
    }
}

std::vector<int> GenPatchBoundaryMap(HostView<int, 2> VMapP, HostView<const Real, 3> pos_en, Real xmin, Real xmax,
                                     Real ymin, Real ymax, Real zmin, Real zmax, HostView<const int, 2> Fmask_h,
                                     HostView<const int, 2> Fmask_v)
{
    const char* who = "GenPatchBoundaryMap";
    const int Np = pos_en.extent(0), Ne = pos_en.extent(1);
    const int Nfp_h = Fmask_h.extent(0), Nfp_v = Fmask_v.extent(0);
    Require(HasShape(pos_en, Np, Ne, 3), who, "pos_en must be (Np, Ne, 3)");
    Require(HasShape(Fmask_h, Nfp_h, kNfaces_h) && HasShape(Fmask_v, Nfp_v, kNfaces_v), who,
            "Fmask_h must be (Nfp_h, 4) and Fmask_v (Nfp_v, 2)");
    Require(HasShape(VMapP, kNfaces_h * Nfp_h + kNfaces_v * Nfp_v, Ne), who, "VMapP must be (NfpTot, Ne)");
    Require(xmax != xmin && ymax != ymin && zmax != zmin, who, "the extent must not be empty");

    // 1. Find the element faces on each boundary of the local mesh.
    const Real rdomx = 1.0 / (xmax - xmin), rdomy = 1.0 / (ymax - ymin), rdomz = 1.0 / std::abs(zmax - zmin);
    meshutil::BoundaryFaces faces_h[kNfaces_h], faces_v[kNfaces_v];
    for (int ke = 0; ke < Ne; ++ke) {
        for (int f = 0; f < kNfaces_h; ++f) {
            Real x = 0.0, y = 0.0;
            for (int p = 0; p < Nfp_h; ++p) {
                x += pos_en(Fmask_h(p, f), ke, 0);
                y += pos_en(Fmask_h(p, f), ke, 1);
            }
            x /= Nfp_h;
            y /= Nfp_h;
            meshutil::EvalDomainBoundary(faces_h[0], y, ymin, ke, f, rdomy);
            meshutil::EvalDomainBoundary(faces_h[1], x, xmax, ke, f, rdomx);
            meshutil::EvalDomainBoundary(faces_h[2], y, ymax, ke, f, rdomy);
            meshutil::EvalDomainBoundary(faces_h[3], x, xmin, ke, f, rdomx);
        }
        for (int f = 0; f < kNfaces_v; ++f) {
            Real z = 0.0;
            for (int p = 0; p < Nfp_v; ++p) z += pos_en(Fmask_v(p, f), ke, 2);
            z /= Nfp_v;
            meshutil::EvalDomainBoundary(faces_v[0], z, zmin, ke, f, rdomz);
            meshutil::EvalDomainBoundary(faces_v[1], z, zmax, ke, f, rdomz);
        }
    }

    // 2. Number the boundary nodes.
    std::vector<int> VMapB;
    for (const auto& faces : faces_h) meshutil::AppendPatchBoundary(VMapB, VMapP, faces, Fmask_h, 0, Np);
    for (const auto& faces : faces_v) {
        meshutil::AppendPatchBoundary(VMapB, VMapP, faces, Fmask_v, kNfaces_h * Nfp_h, Np);
    }
    return VMapB;
}

std::vector<int> GenPatchBoundaryMapWide(HostView<const int, 1> VMapB, int halo_size_h, int halo_size_v, int NeX,
                                         int NeY, int NeZ, int Nfp_h, int Nfp_v, int Nnode_h1D)
{
    const char* who = "GenPatchBoundaryMapWide";
    Require(NeX >= 1 && NeY >= 1 && NeZ >= 1 && Nfp_h >= 1 && Nfp_v >= 1 && Nnode_h1D >= 1, who,
            "NeX, NeY, NeZ, Nfp_h, Nfp_v and Nnode_h1D must be >= 1");
    Require(halo_size_h >= 1 && halo_size_h <= Nnode_h1D, who, "halo_size_h must be in [1, Nnode_h1D]");
    Require(halo_size_v == 1, who, "halo_size_v must be 1");
    const int size_h = 2 * (NeX + NeY) * NeZ * Nfp_h, size_v = 2 * NeX * NeY * Nfp_v;
    Require(HasShape(VMapB, size_h + size_v), who,
            "VMapB must have 2*(NeX+NeY)*NeZ*Nfp_h + 2*NeX*NeY*Nfp_v entries");

    const int Nface[4] = {NeX * NeZ, NeY * NeZ, NeX * NeZ, NeY * NeZ};
    std::vector<int> VMapB2 = meshutil::WidenPatchBoundary(VMapB, Nface, Nfp_h, Nnode_h1D, halo_size_h);
    // The bottom and top boundaries
    for (int i = size_h; i < size_h + size_v; ++i) VMapB2.push_back(VMapB(i));
    return VMapB2;
}

void BuildGlobalMap(HostView<int, 1> panelID_table, HostView<int, 1> pi_table, HostView<int, 1> pj_table,
                    HostView<int, 1> pk_table, HostView<int, 2> tileID_map, HostView<int, 2> tileFaceID_map,
                    HostView<int, 2> tilePanelID_map, bool isPeriodicX, bool isPeriodicY, bool isPeriodicZ, int Ne_x,
                    int Ne_y, int Ne_z)
{
    const char* who = "BuildGlobalMap";
    Require(Ne_x >= 1 && Ne_y >= 1 && Ne_z >= 1, who, "Ne_x, Ne_y and Ne_z must be >= 1");
    const int Ntile = Ne_x * Ne_y * Ne_z;
    for (auto table : {panelID_table, pi_table, pj_table, pk_table}) {
        Require(HasShape(table, Ntile), who, "the tables must have Ne_x*Ne_y*Ne_z entries");
    }
    for (auto map : {tileID_map, tileFaceID_map, tilePanelID_map}) {
        Require(HasShape(map, kNfaces, Ntile), who, "the tile maps must be (6, Ne_x*Ne_y*Ne_z)");
    }

    // 1. Position of each tile
    const auto tile = [=](int i, int j, int k) { return i + j * Ne_x + k * Ne_x * Ne_y; };
    for (int k = 0; k < Ne_z; ++k) {
        for (int j = 0; j < Ne_y; ++j) {
            for (int i = 0; i < Ne_x; ++i) {
                const int tileID = tile(i, j, k);
                panelID_table(tileID) = 0;
                pi_table(tileID) = i;
                pj_table(tileID) = j;
                pk_table(tileID) = k;
            }
        }
    }

    // 2. Neighbors of each tile, with the tiles as the elements of a mesh
    std::vector<int> EToV_buf(Ntile * 8), EToE_buf(Ntile * kNfaces), EToF_buf(Ntile * kNfaces);
    const HostView<int, 2> EToV(EToV_buf.data(), Ntile, 8);
    const HostView<int, 2> EToE(EToE_buf.data(), Ntile, kNfaces), EToF(EToF_buf.data(), Ntile, kNfaces);
    SetEToV(EToV, Ne_x, Ne_y, Ne_z);
    GenConnectivity(EToE, EToF, EToV);
    meshutil::SetTileMaps(tileID_map, tileFaceID_map, tilePanelID_map, EToE, EToF, panelID_table);

    // 3. Periodic boundaries: connect face f of a tile on the boundary to face f_R of the tile on the other side
    const auto connect = [&](int tileID, int f, int tileID_R, int f_R) {
        tileID_map(f, tileID) = tileID_R;
        tileFaceID_map(f, tileID) = f_R;
    };
    for (int tileID = 0; tileID < Ntile; ++tileID) {
        const int i = pi_table(tileID), j = pj_table(tileID), k = pk_table(tileID);
        if (isPeriodicX && i == 0) connect(tileID, 3, tile(Ne_x - 1, j, k), 1);
        if (isPeriodicX && i == Ne_x - 1) connect(tileID, 1, tile(0, j, k), 3);
        if (isPeriodicY && j == 0) connect(tileID, 0, tile(i, Ne_y - 1, k), 2);
        if (isPeriodicY && j == Ne_y - 1) connect(tileID, 2, tile(i, 0, k), 0);
        if (isPeriodicZ && k == 0) connect(tileID, 4, tile(i, j, Ne_z - 1), 5);
        if (isPeriodicZ && k == Ne_z - 1) connect(tileID, 5, tile(i, j, 0), 4);
    }
}

}  // namespace meshutil3d
}  // namespace mesh
}  // namespace FElib
