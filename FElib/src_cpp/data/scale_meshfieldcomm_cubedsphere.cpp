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

constexpr int kLateralFaceNum = 4;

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

//! @return halo, if the fields are supported with it.
int CheckHalo(int halo, int hvfield_num, int htensorfield_num)
{
    if (halo > 1 && (hvfield_num > 0 || htensorfield_num > 0)) {
        throw std::invalid_argument(
            "MeshFieldCommCubedSphere: vector and tensor fields are supported only with a halo of one row of nodes");
    }
    return halo;
}

//! a repeated n times.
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
    if (hvfield_num > 0 || htensorfield_num > 0) {
        SetMetric(lcmeshes2D, layout);
        SetRotation(lcmeshes2D, layout);
    }
}

void MeshFieldCommCubedSphereBase::SetMetric(const std::vector<const mesh::LocalMesh2D*>& lcmeshes2D,
                                             const Layout& layout)
{
    const std::size_t nhalo = HaloNodeBegin(LocalMeshNum() - 1) + HaloNodeNum(LocalMeshNum() - 1);
    metric_ = utility::DualArray<Real>(3 * nhalo);
    metric_inv_ = utility::DualArray<Real>(4 * nhalo);
    bnd_node_ = utility::DualArray<int>(nhalo);
    const auto metric = metric_.HostView<2>(3, nhalo);
    const auto metric_inv = metric_inv_.HostView<3>(2, 2, nhalo);
    const auto bnd_node = bnd_node_.HostView<1>(nhalo);
    for (int n = 0; n < LocalMeshNum(); ++n) {
        const auto G_ij = lcmeshes2D[n]->G_ij(), GIJ = lcmeshes2D[n]->GIJ();
        const auto VMapB = lcmeshes_[n]->VMapB();
        const int Np2D = lcmeshes2D[n]->RefElem2D().Np();
        for (std::size_t j = 0; j < HaloNodeNum(n); ++j) {
            const std::size_t jh = HaloNodeBegin(n) + j;
            const int p2D = layout.node2D[j] % Np2D, ke2D = layout.node2D[j] / Np2D;
            metric(0, jh) = G_ij(p2D, ke2D, 0, 0);
            metric(1, jh) = G_ij(p2D, ke2D, 0, 1);
            metric(2, jh) = G_ij(p2D, ke2D, 1, 1);
            for (int b = 0; b < 2; ++b) {
                for (int a = 0; a < 2; ++a) metric_inv(a, b, jh) = GIJ(p2D, ke2D, a, b);
            }
            bnd_node(jh) = VMapB(j);
        }
    }
    metric_.UpdateDevice();
    metric_inv_.UpdateDevice();
    bnd_node_.UpdateDevice();
}

void MeshFieldCommCubedSphereBase::SetRotation(const std::vector<const mesh::LocalMesh2D*>& lcmeshes2D,
                                               const Layout& layout)
{
    std::vector<int> faces;
    std::vector<Real> mat;
    for (int n = 0; n < LocalMeshNum(); ++n) {
        const mesh::LocalMesh2D& lcmesh2D = *lcmeshes2D[n];
        const auto pos_en = lcmesh2D.pos_en();
        const int Np2D = lcmesh2D.RefElem2D().Np();
        const common::CubedSphereCoordCnv own_panel(lcmesh2D.PanelID());
        for (int f = 0; f < kLateralFaceNum; ++f) {
            const LocalMeshCommFace& face = Face(f, n);
            if (face.s_panelID == lcmesh2D.PanelID()) continue;
            const common::CubedSphereCoordCnv neighbor_panel(face.s_panelID);
            faces.push_back(f + n * NfacesComm());
            for (int i = 0; i < face.Nnode; ++i) {
                const int node2D = layout.node2D[FaceBegin(f, n) + i];
                const Real alpha = pos_en(node2D % Np2D, node2D / Np2D, 0);
                const Real beta = pos_en(node2D % Np2D, node2D / Np2D, 1);
                const common::Vec2 q = NeighborPos(f % 2 == 0 ? alpha : beta, face.s_faceID, face.reversed);
                // The columns of the matrix are the images of the unit vectors:
                // neighbor panel -> longitude and latitude -> own panel
                for (const common::Vec2 e : {common::Vec2{1.0, 0.0}, common::Vec2{0.0, 1.0}}) {
                    const common::Vec2 v =
                        own_panel.LonLat2CSVec(alpha, beta, 1.0, neighbor_panel.CS2LonLatVec(q.v1, q.v2, 1.0, e));
                    mat.push_back(v.v1);
                    mat.push_back(v.v2);
                }
            }
        }
    }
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
        const int halo0 = lcmeshes_[n]->RefElem().Np() * lcmeshes_[n]->Ne();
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

void MeshFieldCommCubedSphereBase::ExchangeWithCovariantVec(const std::vector<MeshFieldBase*>& scalars,
                                                            MeshFieldBase& u1, MeshFieldBase& u2)
{
    const std::string who = "MeshFieldCommCubedSphere::ExchangeWithCovariantVec";
    if (HVFieldNum() == 0) throw std::logic_error(who + ": the object has no vector field");
    if (static_cast<int>(scalars.size()) > SFieldNum()) throw std::invalid_argument(who + ": too many scalars");
    CheckFields({&u1, &u2}, SFieldNum(), who.c_str());

    // the contravariant components: only the nodes to be sent
    const auto v1 = u1.NewOnSameMesh("v1"), v2 = u2.NewOnSameMesh("v2");
    for (int n = 0; n < LocalMeshNum(); ++n) {
        const Real* const a = u1.LocalField(n).DeviceData().val.data();
        const Real* const b = u2.LocalField(n).DeviceData().val.data();
        Real* const c = v1->LocalField(n).DeviceData().val.data();
        Real* const d = v2->LocalField(n).DeviceData().val.data();
        const Real* const GI = metric_inv_.DeviceData() + 4 * HaloNodeBegin(n);
        const int* const node = bnd_node_.DeviceData() + HaloNodeBegin(n);
        utility::ParallelFor(HaloNodeNum(n), [=](std::size_t j) {
            const Real* const g = GI + 4 * j;
            const int i = node[j];
            const Real x = a[i], y = b[i];
            c[i] = g[0] * x + g[2] * y;
            d[i] = g[1] * x + g[3] * y;
        });
    }
    utility::Fence();

    // the slots of the last scalars and the first vector
    std::vector<MeshFieldBase*> f = scalars;
    f.push_back(v1.get());
    f.push_back(v2.get());
    const int slot = SFieldNum() - static_cast<int>(scalars.size());
    Put({f.begin(), f.end()}, slot);
    Exchange();
    Get(f, slot);
    SetCovariantHalo(*v1, *v2, u1, u2);
}

}  // namespace data
}  // namespace FElib
