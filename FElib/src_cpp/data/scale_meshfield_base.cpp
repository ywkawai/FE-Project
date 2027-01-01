#include "scale_meshfield_base.hpp"

namespace FElib {
namespace data {

void MeshFieldBase::UpdateDevice(utility::Queue q)
{
    for (int n = 0; n < LocalMeshNum(); ++n) LocalField(n).UpdateDevice(q);
}

void MeshFieldBase::UpdateHost(utility::Queue q)
{
    for (int n = 0; n < LocalMeshNum(); ++n) LocalField(n).UpdateHost(q);
}

// The three meshes of FElib (instantiated once here).
template class MeshField<mesh::MeshBase1D, mesh::LocalMesh1D>;
template class MeshField<mesh::MeshBase2D, mesh::LocalMesh2D>;
template class MeshField<mesh::MeshBase3D, mesh::LocalMesh3D>;

}  // namespace data
}  // namespace FElib
