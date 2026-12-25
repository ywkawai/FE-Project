#include "scale_meshfieldcomm_cubedsphere.hpp"

#include <cstddef>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

#include "common/scale_const.hpp"
#include "common/scale_cubedsphere_coord_cnv.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace data {

namespace {

//! Coordinates (alpha, beta), on the neighbor panel, of a point of a panel edge whose
//! coordinate along the edge is t; nb_face is the face of the neighbor panel at the edge.
common::Vec2 NeighborPos(Real t, int nb_face, bool reversed)
{
    const Real edge = 0.25 * common::Const().PI, tn = reversed ? -t : t;
    switch (nb_face) {
    case 0: return {tn, -edge};
    case 1: return {edge, tn};
    case 2: return {tn, edge};
    default: return {-edge, tn};
    }
}

int CheckHalo(int halo, int hvfield_num, int htensorfield_num)
{
    if (halo > 1 && (hvfield_num > 0 || htensorfield_num > 0)) {
        throw std::invalid_argument(
            "MeshFieldCommCubedSphere: vector and tensor fields are supported only with a halo of one row of nodes");
    }
    return halo;
}

std::vector<int> Repeat(const std::vector<int>& a, std::size_t n)
{
    std::vector<int> v;
    for (std::size_t i = 0; i < n; ++i) v.insert(v.end(), a.begin(), a.end());
    return v;
}
}  // namespace

MeshFieldCommCubedSphereBase::MeshFieldCommCubedSphereBase(MPI_Comm comm, int sfield_num, int hvfield_num,
                                                           int htensorfield_num, const mesh::MeshBase& mesh,
                                                           std::vector<const mesh::LocalMeshBase*> lcmeshes,
                                                           const std::vector<const mesh::LocalMesh2D*>& lcmeshes2D,
                                                           const Layout& layout, int halo)
    : MeshFieldCommBase(comm, sfield_num, hvfield_num, htensorfield_num,
                        std::accumulate(layout.Nnode.begin(), layout.Nnode.end(), 0),
                        // checked here, before the base class duplicates the communicator
                        (CheckHalo(halo, hvfield_num, htensorfield_num), layout.nfaces),
                        Repeat(layout.Nnode, lcmeshes.size()), mesh, lcmeshes, layout.VMapB2, layout.reversed_nodes),
      lcmeshes_(std::move(lcmeshes))
{
    if (hvfield_num > 0 || htensorfield_num > 0) SetRotation(lcmeshes2D, layout);
}

void MeshFieldCommCubedSphereBase::SetRotation(const std::vector<const mesh::LocalMesh2D*>& lcmeshes2D,
                                               const Layout& layout)
{
    std::vector<int> faces;
    std::vector<Real> mat;
    metric_ = utility::DualArray<Real>(3 * (HaloNodeBegin(LocalMeshNum() - 1) + HaloNodeNum(LocalMeshNum() - 1)));
    for (int n = 0; n < LocalMeshNum(); ++n) {
        const mesh::LocalMesh2D& lc = *lcmeshes2D[static_cast<std::size_t>(n)];
        const std::size_t np = static_cast<std::size_t>(lc.RefElem2D().Np());
        const auto pos = lc.pos_en();
        const auto G = lc.G_ij();
        for (std::size_t j = 0; j < HaloNodeNum(n); ++j) {
            const std::size_t node = static_cast<std::size_t>(layout.node2D[j]), p = node % np, ke = node / np;
            Real* const g = metric_.HostData() + 3 * (HaloNodeBegin(n) + j);
            g[0] = G(p, ke, 0, 0);
            g[1] = G(p, ke, 0, 1);
            g[2] = G(p, ke, 1, 1);
        }
        const common::CubedSphereCoordCnv own(lc.PanelID());
        for (int f = 0; f < 4; ++f) {
            const LocalMeshCommFace& face = Face(f, n);
            if (face.s_panelID == lc.PanelID()) continue;
            const common::CubedSphereCoordCnv nb(face.s_panelID);
            faces.push_back(f + n * NfacesComm());
            for (int i = 0; i < face.Nnode; ++i) {
                const std::size_t j = static_cast<std::size_t>(FaceBegin(f, n) + i);
                const std::size_t node = static_cast<std::size_t>(layout.node2D[j]);
                const Real alpha = pos(node % np, node / np, 0), beta = pos(node % np, node / np, 1);
                const common::Vec2 q = NeighborPos(f % 2 == 0 ? alpha : beta, face.s_faceID, face.reversed);
                // the images of the unit vectors: the columns of the matrix
                for (const common::Vec2 e : {common::Vec2{1.0, 0.0}, common::Vec2{0.0, 1.0}}) {
                    const common::Vec2 v = own.LonLat2CSVec(alpha, beta, 1.0, nb.CS2LonLatVec(q.v1, q.v2, 1.0, e));
                    mat.push_back(v.v1);
                    mat.push_back(v.v2);
                }
            }
        }
    }
    metric_.UpdateDevice();
    SetHaloRotation(faces, mat);
}

void MeshFieldCommCubedSphereBase::SetCovariantHalo(const MeshFieldBase& v1, const MeshFieldBase& v2, MeshFieldBase& u1,
                                                    MeshFieldBase& u2) const
{
    const char* who = "MeshFieldCommCubedSphere::SetCovariantHalo";
    if (HVFieldNum() == 0) throw std::logic_error(std::string(who) + ": the object has no vector field");
    const std::vector<const MeshFieldBase*> v{&v1, &v2}, u{&u1, &u2};
    CheckFields(v, 0, who);
    CheckFields(u, 0, who);
    for (int n = 0; n < LocalMeshNum(); ++n) {
        const mesh::LocalMeshBase& lc = *lcmeshes_[static_cast<std::size_t>(n)];
        const std::size_t halo0 = static_cast<std::size_t>(lc.RefElem().Np()) * static_cast<std::size_t>(lc.Ne());
        const Real* const a = v1.LocalField(n).DeviceData().val.data() + halo0;
        const Real* const b = v2.LocalField(n).DeviceData().val.data() + halo0;
        Real* const c = u1.LocalField(n).DeviceData().val.data() + halo0;
        Real* const d = u2.LocalField(n).DeviceData().val.data() + halo0;
        const Real* const G = metric_.DeviceData() + 3 * HaloNodeBegin(n);
        utility::ParallelFor(HaloNodeNum(n), [=](std::size_t j) {
            const Real* const g = G + 3 * j;
            const Real x = a[j], y = b[j];
            c[j] = g[0] * x + g[1] * y;
            d[j] = g[1] * x + g[2] * y;
        });
    }
    utility::Fence();
}

}  // namespace data
}  // namespace FElib
