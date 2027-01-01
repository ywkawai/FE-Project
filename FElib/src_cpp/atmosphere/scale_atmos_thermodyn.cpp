#include "atmosphere/scale_atmos_thermodyn.hpp"

#include <cstddef>
#include <stdexcept>

#include "common/scale_const.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace atmosphere {

namespace {

void CheckField(const MeshField3D& f, const MeshField3D& ref)
{
    if (&f.Mesh() != &ref.Mesh()) throw std::invalid_argument("CalcSpecificHeat: the fields are on different meshes");
    for (int n = 0; n < f.LocalMeshNum(); ++n) {
        if (f.Local(n).DataType() != data::LocalMeshFieldType::kNodesVal) {
            throw std::invalid_argument("CalcSpecificHeat: the fields must be of type kNodesVal");
        }
    }
}

}  // namespace

void CalcSpecificHeat(MeshField3D& Qdry, MeshField3D& Rtot, MeshField3D& CVtot, MeshField3D& CPtot,
                      const std::vector<const MeshField3D*>& q, const std::vector<TracerThermo>& thermo)
{
    using std::size_t;
    if (q.size() != thermo.size()) throw std::invalid_argument("CalcSpecificHeat: the numbers of q and thermo differ");
    for (const MeshField3D* f : {&Qdry, &Rtot, &CVtot, &CPtot}) CheckField(*f, Qdry);
    for (const MeshField3D* f : q) CheckField(*f, Qdry);

    const auto& c = common::Const();
    const Real rdry = c.Rdry, cvdry = c.CVdry, cpdry = c.CPdry;
    for (int n = 0; n < Qdry.LocalMeshNum(); ++n) {
        const auto& lc = Qdry.Local(n).Mesh();
        const size_t np = static_cast<size_t>(lc.RefElem3D().Np()), num = np * static_cast<size_t>(lc.Ne());
        Real* const qd = Qdry.Local(n).DeviceData().val.data();
        Real* const r = Rtot.Local(n).DeviceData().val.data();
        Real* const cv = CVtot.Local(n).DeviceData().val.data();
        Real* const cp = CPtot.Local(n).DeviceData().val.data();
        // The sums over the tracers, one kernel for each: the number of the tracers is not known at compile time.
        utility::ParallelFor(num, [=](size_t i) {
            qd[i] = 1.0;
            r[i] = 0.0;
            cv[i] = 0.0;
            cp[i] = 0.0;
        });
        for (size_t iq = 0; iq < q.size(); ++iq) {
            const TracerThermo t = thermo[iq];
            if (t.IsPassive()) continue;
            const Real mass = t.mass ? 1.0 : 0.0;
            const Real* const a = q[iq]->Local(n).DeviceData().val.data();
            utility::ParallelFor(num, [=](size_t i) {
                qd[i] -= a[i] * mass;
                r[i] += a[i] * t.R;
                cv[i] += a[i] * t.CV;
                cp[i] += a[i] * t.CP;
            });
        }
        utility::ParallelFor(num, [=](size_t i) {
            r[i] += qd[i] * rdry;
            cv[i] += qd[i] * cvdry;
            cp[i] += qd[i] * cpdry;
        });
    }
    utility::Fence();
}

}  // namespace atmosphere
}  // namespace FElib
