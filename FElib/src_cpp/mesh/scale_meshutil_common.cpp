#include "scale_meshutil_common.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <string>

namespace FElib {
namespace mesh {
namespace meshutil {

void Require(bool cond, const char* who, const char* what)
{
    if (!cond) throw std::invalid_argument(std::string(who) + ": " + what);
}

void GenConnectivityFromFaces(std::vector<int> face_vertices, int Nfv, HostView<int, 2> EToE, HostView<int, 2> EToF)
{
    const int Ne = EToE.extent(0), Nfaces = EToE.extent(1);
    const int Nrow = Ne * Nfaces;  // row n is face n / Ne of element n % Ne
    Require(Nfv >= 1 && HasShape(EToF, Ne, Nfaces) && face_vertices.size() == EToE.size() * Nfv,
            "GenConnectivityFromFaces", "size mismatch");

    const auto row = [&](int n) { return face_vertices.begin() + static_cast<std::ptrdiff_t>(n) * Nfv; };
    for (int n = 0; n < Nrow; ++n) std::sort(row(n), row(n) + Nfv);

    for (int f = 0; f < Nfaces; ++f) {
        for (int ke = 0; ke < Ne; ++ke) {
            EToE(ke, f) = ke;
            EToF(ke, f) = f;
        }
    }

    // Sort the faces by their vertices: the two sides of a face come one after the other.
    std::vector<int> sort_indx(Nrow);
    std::iota(sort_indx.begin(), sort_indx.end(), 0);
    std::stable_sort(sort_indx.begin(), sort_indx.end(), [&](int n1, int n2) {
        return std::lexicographical_compare(row(n1), row(n1) + Nfv, row(n2), row(n2) + Nfv);
    });

    for (int i = 0; i + 1 < Nrow; ++i) {
        const int n1 = sort_indx[i], n2 = sort_indx[i + 1];
        if (!std::equal(row(n1), row(n1) + Nfv, row(n2))) continue;
        const int ke1 = n1 % Ne, f1 = n1 / Ne;
        const int ke2 = n2 % Ne, f2 = n2 / Ne;
        EToE(ke1, f1) = ke2;
        EToF(ke1, f1) = f2;
        EToE(ke2, f2) = ke1;
        EToF(ke2, f2) = f1;
    }
}

void EvalDomainBoundary(BoundaryFaces& faces, Real r, Real rbc, int ke, int f, Real normalized_fac)
{
    constexpr Real NODE_TOL = 1.0E-12;
    if (std::abs(r - rbc) * normalized_fac < NODE_TOL) {
        faces.elemIDs.push_back(ke);
        faces.faceIDs.push_back(f);
    }
}

void AppendPatchBoundary(std::vector<int>& VMapB, HostView<int, 2> VMapP, const BoundaryFaces& faces,
                         HostView<const int, 2> Fmask, int fp_start, int Np)
{
    const int Ne = VMapP.extent(1), Nfp = Fmask.extent(0);
    for (std::size_t i = 0; i < faces.elemIDs.size(); ++i) {
        const int ke = faces.elemIDs[i], f = faces.faceIDs[i];
        for (int p = 0; p < Nfp; ++p) {
            const int b = VMapB.size();
            VMapP(fp_start + p + f * Nfp, ke) = Np * Ne + b;
            VMapB.push_back(Fmask(p, f) + ke * Np);
        }
    }
}

std::vector<int> WidenPatchBoundary(HostView<const int, 1> VMapB, const int (&Nface)[4], int Nfp, int Nnode_h1D,
                                    int halo_size)
{
    // Shift of the volume node to the next row toward the inside of the element
    const int inward[4] = {Nnode_h1D, -1, -Nnode_h1D, 1};

    std::vector<int> VMapB2;
    VMapB2.reserve(VMapB.size() * halo_size);
    int iso = 0;  // start of the boundary f in VMapB
    for (int f = 0; f < 4; ++f) {
        for (int ke = 0; ke < Nface[f]; ++ke) {
            for (int ph = 0; ph < halo_size; ++ph) {
                for (int p = 0; p < Nfp; ++p) VMapB2.push_back(VMapB(iso + p + ke * Nfp) + ph * inward[f]);
            }
        }
        iso += Nface[f] * Nfp;
    }
    return VMapB2;
}

void SetTileMaps(HostView<int, 2> tileID_map, HostView<int, 2> tileFaceID_map, HostView<int, 2> tilePanelID_map,
                 HostView<const int, 2> EToE, HostView<const int, 2> EToF, HostView<const int, 1> panelID_table)
{
    const int Ntile = EToE.extent(0), Nside = EToE.extent(1);
    for (int tileID = 0; tileID < Ntile; ++tileID) {
        for (int f = 0; f < Nside; ++f) {
            const int tileID_R = EToE(tileID, f);
            tileID_map(f, tileID) = tileID_R;
            tileFaceID_map(f, tileID) = EToF(tileID, f);
            tilePanelID_map(f, tileID) = panelID_table(tileID_R);
        }
    }
}

}  // namespace meshutil
}  // namespace mesh
}  // namespace FElib
