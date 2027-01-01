#include "scale_atm_dyn_dgm_nonhydro3d_numdiff.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "common/scale_prof.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_nonhydro3d_common.hpp"
#include "utility/device.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace fluid_dyn_solver {

using common::ProfScope;
using nonhydro3d::ConstView2D;
using nonhydro3d::GetDivMetric;
using nonhydro3d::ReserveView;
using std::size_t;
using utility::DeviceView;

// ---------------------------------------------------------------------------
// The numerical fluxes
// ---------------------------------------------------------------------------

namespace {

using LocalMeshData = mesh::LocalMesh3DData<utility::DeviceSpace>;

//! A face node.
struct FaceNode {
    size_t iM, iP;  //!< VMapM and VMapP
    Real nx, ny, nz;
    Real not_wall;  //!< 0 at a wall, 1 elsewhere
    Real half_Fscale;

    //! Factor of the jump in the gradient: 1 - sign(n), and 1 at a wall. The value at the face is thus that of one
    //! side, and the average of the two sides at a wall.
    Real GradFactor(Real normal) const { return 1.0 - not_wall * std::copysign(1.0, normal); }
    //! Factor of the jump in the divergence: 1 + sign(n), and 1 at a wall (the side opposite to that of the gradient).
    Real DivFactor(Real normal) const { return 1.0 + not_wall * std::copysign(1.0, normal); }
};

inline FaceNode GetFaceNode(const LocalMeshData& lmesh, ConstView2D not_wall, size_t fp, size_t ke)
{
    FaceNode f;
    f.iM = lmesh.VMapM(fp, ke);
    f.iP = lmesh.VMapP(fp, ke);
    f.nx = lmesh.normal_fn(fp, ke, 0);
    f.ny = lmesh.normal_fn(fp, ke, 1);
    f.nz = lmesh.normal_fn(fp, ke, 2);
    f.not_wall = not_wall(fp, ke);
    f.half_Fscale = 0.5 * lmesh.Fscale(fp, ke);
    return f;
}

//! The density at a node, i = p + Np * ke.
struct Density {
    const Real *DDENS, *DENS_hyd;
    Density(const PrgVars& prg, const AuxVars& aux, int n)
        : DDENS(prg.DDENS.Local(n).DeviceVal().data()), DENS_hyd(aux.DENS_hyd.Local(n).DeviceVal().data())
    {
    }
    Real operator()(size_t i) const { return DDENS[i] + DENS_hyd[i]; }
};

//! The gradient of a quantity on a local mesh, (Np, NeA) each.
struct GradViews {
    const Real *GxV, *GyV, *GzV;
};

template <typename WorkFields>
GradViews GetGradViews(const WorkFields& work, int n)
{
    return {work.GxV->Local(n).DeviceVal().data(), work.GyV->Local(n).DeviceVal().data(),
            work.GzV->Local(n).DeviceVal().data()};
}

// Each of the following functions calculates the jump of a numerical flux times Fscale at the face nodes.

//! For the gradient: del_flux (NfpTot, 3, Ne) for x, y and z (Fortran cal_del_gradDiffVar).
template <bool kDivideDens>
void CalcDelGradDiffVar(DeviceView<Real, 3> del_flux, const Real* Varh, const Real* Varv, Density DENS,
                        ConstView2D not_wall, const LocalMeshData& lmesh)
{
    utility::ParallelFor(del_flux.extent(0), lmesh.Ne, [=](size_t fp, size_t ke) {
        const FaceNode f = GetFaceNode(lmesh, not_wall, fp, ke);
        const Real weight_M = kDivideDens ? 1.0 / DENS(f.iM) : 1.0;
        const Real weight_P = kDivideDens ? 1.0 / DENS(f.iP) : 1.0;
        const Real delVarh = f.half_Fscale * (Varh[f.iP] * weight_P - Varh[f.iM] * weight_M);
        const Real delVarv = f.half_Fscale * (Varv[f.iP] * weight_P - Varv[f.iM] * weight_M);
        del_flux(fp, 0, ke) = f.GradFactor(f.nx) * delVarh * f.nx;
        del_flux(fp, 1, ke) = f.GradFactor(f.ny) * delVarh * f.ny;
        del_flux(fp, 2, ke) = f.GradFactor(f.nz) * delVarv * f.nz;
    });
}

//! For the Laplacian: del_flux (NfpTot, 2, Ne) for the horizontal and the vertical part (Fortran cal_del_flux_lap).
void CalcDelFluxLap(DeviceView<Real, 3> del_flux, GradViews g, ConstView2D not_wall, const LocalMeshData& lmesh)
{
    utility::ParallelFor(del_flux.extent(0), lmesh.Ne, [=](size_t fp, size_t ke) {
        const FaceNode f = GetFaceNode(lmesh, not_wall, fp, ke);
        del_flux(fp, 0, ke) = f.half_Fscale * (f.DivFactor(f.nx) * (g.GxV[f.iP] - g.GxV[f.iM]) * f.nx +
                                               f.DivFactor(f.ny) * (g.GyV[f.iP] - g.GyV[f.iM]) * f.ny);
        del_flux(fp, 1, ke) = f.half_Fscale * f.DivFactor(f.nz) * (g.GzV[f.iP] - g.GzV[f.iM]) * f.nz;
    });
}

//! For the tendency: del_flux (NfpTot, 1, Ne) (Fortran cal_del_flux_lap_with_coef).
template <bool kMulDens>
void CalcDelFluxLapWithCoef(DeviceView<Real, 3> del_flux, GradViews g, Density DENS, Real coef_h, Real coef_v,
                            ConstView2D not_wall, const LocalMeshData& lmesh)
{
    utility::ParallelFor(del_flux.extent(0), lmesh.Ne, [=](size_t fp, size_t ke) {
        const FaceNode f = GetFaceNode(lmesh, not_wall, fp, ke);
        const Real weightM = kMulDens ? DENS(f.iM) : 1.0;
        const Real weightP = kMulDens ? DENS(f.iP) : 1.0;
        del_flux(fp, 0, ke) =
            f.half_Fscale *
            (f.DivFactor(f.nx) * coef_h * (weightP * g.GxV[f.iP] - weightM * g.GxV[f.iM]) * f.nx +
             f.DivFactor(f.ny) * coef_h * (weightP * g.GyV[f.iP] - weightM * g.GyV[f.iM]) * f.ny +
             f.DivFactor(f.nz) * coef_v * (weightP * g.GzV[f.iP] - weightM * g.GzV[f.iM]) * f.nz);
    });
}

}  // namespace

// ---------------------------------------------------------------------------
// Setup
// ---------------------------------------------------------------------------

namespace {

//! 0 where is_bound, 1 elsewhere.
utility::DualArray<Real> NotWallFactor(const std::vector<bool>& is_bound)
{
    utility::DualArray<Real> factor(is_bound.size());
    for (size_t i = 0; i < is_bound.size(); ++i) factor.HostView()(i) = is_bound[i] ? 0.0 : 1.0;
    factor.UpdateDevice();
    return factor;
}

}  // namespace

AtmDynNumdiff::AtmDynNumdiff(const common::ProcContext& proc, const mesh::MeshCubeDom3D& mesh, ElemOpRef op,
                             const AtmDynBnd& bnd, const NumdiffParams& params, const std::vector<TracerSpec>& tracers)
    : proc_(proc),
      mesh_(&mesh),
      op_(op),
      bnd_(&bnd),
      params_(params),
      tracer_num_(tracers.size()),
      calc_v_(params.coef_v != 0.0)
{
    CheckParams();
    SetupTargets(tracers);
    SetupWorkFields();
    for (int n = 0; n < mesh.LocalMeshNum(); ++n) {
        not_wall_even_.push_back(NotWallFactor(bnd.InquireBoundFlag(n)));
        not_wall_odd_.push_back(NotWallFactor(bnd.InquireNumdiffOddFlag(n)));
    }
}

AtmDynNumdiff::~AtmDynNumdiff() = default;

void AtmDynNumdiff::CheckParams() const
{
    const auto require = [](bool ok, const std::string& msg) {
        if (!ok) throw std::invalid_argument("AtmDynNumdiff: " + msg);
    };
    require(params_.dt > 0.0, "dt must be positive");
    require(params_.laplacian_num >= 1, "ND_LAPLACIAN_NUM must be >= 1");
    require(params_.nsubstep >= 1, "ND_NSUBSTEP must be >= 1");
    require(params_.therm_type == "DRHOT" || params_.therm_type == "PT",
            "ND_THERM_TYPE must be DRHOT or PT, not " + params_.therm_type);
    require(proc_.comm != MPI_COMM_NULL && proc_.nprocs == mesh_->PrcNum() && proc_.myrank == mesh_->PrcMyrank(),
            "the process context does not match the mesh (nprocs, myrank)");
    std::visit(
        [&](const auto* elem_op) {
            require(elem_op != nullptr, "the element operation is null");
            const size_t Np = mesh_->RefElem3D().Np(), NfpTot = mesh_->RefElem3D().NfpTot();
            const auto device_op = elem_op->DeviceOp();
            require(device_op.Np() == Np && device_op.NfpTot() == NfpTot,
                    "the element operation does not match the element");
        },
        op_);
}

//! The list of the diffused quantities in the order of the update (Fortran setup_targets). Their tendencies are
//! independent of each other except for DDENS, which is updated last.
void AtmDynNumdiff::SetupTargets(const std::vector<TracerSpec>& tracers)
{
    using namespace nonhydro3d;
    //                     kind, varid, bc_varid, divide_dens, wall_copy, mul_dens
    if (params_.therm_type == "PT") {
        targets_.push_back({Target::kPT, kPrgVarTHERM, kPrgVarTHERM, false, true, true});
    } else {
        targets_.push_back({Target::kProg, kPrgVarTHERM, kPrgVarTHERM, true, false, true});
    }
    for (const int v : {kPrgVarMOMZ, kPrgVarMOMX, kPrgVarMOMY}) {
        targets_.push_back({Target::kProg, v, v, true, false, true});
    }
    if (params_.diffuse_qtrc) {
        for (int iq = 0; iq < static_cast<int>(tracers.size()); ++iq) {
            // kPrgVarTHERM: the boundary conditions of a scalar with zero normal gradient
            if (tracers[iq].advc) targets_.push_back({Target::kQtrc, iq, kPrgVarTHERM, false, true, true});
        }
    }
    if (params_.diffuse_dens) {
        targets_.push_back({Target::kProg, kPrgVarDDENS, kPrgVarDDENS, false, false, false});
    }
}

//! The work fields of a batch with their communicators, and the work arrays of the kernels.
void AtmDynNumdiff::SetupWorkFields()
{
    batch_size_ = targets_.size();
    if (params_.batch_size > 0) batch_size_ = std::min<size_t>(batch_size_, params_.batch_size);

    // The largest number of scalars that need a work field in a batch
    size_t nscalar = 0;
    for (size_t iv_s = 0; iv_s < targets_.size(); iv_s += batch_size_) {
        const auto first = targets_.begin() + iv_s;
        const auto last = targets_.begin() + std::min(iv_s + batch_size_, targets_.size());
        const size_t num = std::count_if(first, last, [](const Target& t) { return t.kind != Target::kProg; });
        nscalar = std::max(nscalar, num);
    }

    const bool calc_lapla = params_.laplacian_num > 1;
    const size_t nflx = calc_v_ ? 3 : 2;  // the number of the components of the gradient
    const size_t nlap = !calc_lapla ? 0 : (calc_v_ ? 2 : 1);
    const auto add_fields = [&](std::vector<MeshField3D>& fields, size_t num, const std::string& name) {
        fields.reserve(num);
        for (size_t i = 0; i < num; ++i) fields.emplace_back(name + std::to_string(i), "", *mesh_);
    };
    add_fields(flux_fields_, nflx * batch_size_, "NUMDIFF_FLX_");
    add_fields(lapla_fields_, nlap * batch_size_, "NUMDIFF_LAP_");
    add_fields(scalar_fields_, nscalar, "NUMDIFF_WORK_");
    if (!calc_v_) zero_ = std::make_unique<MeshField3D>("NUMDIFF_ZERO", "", *mesh_);  // filled with zero

    for (size_t j = 0; j < batch_size_; ++j) {
        MeshField3D* const flux = &flux_fields_[nflx * j];
        WorkFields w{flux, flux + 1, calc_v_ ? flux + 2 : zero_.get(), nullptr, nullptr};
        if (calc_lapla) {
            MeshField3D* const lapla = &lapla_fields_[nlap * j];
            w.lapla_h = lapla;
            w.lapla_v = calc_v_ ? lapla + 1 : zero_.get();
        }
        work_.push_back(w);
    }

    // The halo exchange (collective; in the same order on every process)
    const auto make_comm = [&](size_t scalar_num, int hvec_num) {
        return std::make_unique<data::MeshFieldCommCubeDom3D>(proc_.comm, static_cast<int>(scalar_num), hvec_num, 0,
                                                              *mesh_);
    };
    comm_prg_ = make_comm(3, 1);
    comm_flux_ = make_comm(flux_fields_.size(), 0);
    if (!lapla_fields_.empty()) comm_lapla_ = make_comm(lapla_fields_.size(), 0);
    if (!scalar_fields_.empty()) comm_scalar_ = make_comm(scalar_fields_.size(), 0);

    // The work arrays of the kernels have their largest size from the beginning: ReserveView must not replace
    // an array that a running kernel uses.
    const int Np = mesh_->RefElem3D().Np(), NfpTot = mesh_->RefElem3D().NfpTot();
    int Ne_max = 0;
    for (int n = 0; n < mesh_->LocalMeshNum(); ++n) Ne_max = std::max(Ne_max, mesh_->LocalMesh(n).Ne());
    ReserveView<3>(face_work_, NfpTot, 3, Ne_max);
    if (utility::kHasDevice) ReserveView<4>(node_work_, Np, 3, calc_lapla ? 2 : 1, Ne_max);
}

// ---------------------------------------------------------------------------
// Calculation in a step
// ---------------------------------------------------------------------------

void AtmDynNumdiff::CheckOnMesh(const MeshField3D* f) const
{
    if (f == nullptr || &f->Mesh() != mesh_) {
        throw std::invalid_argument("AtmDynNumdiff::Apply: field " + (f ? f->VarName() : std::string("(null)")) +
                                    " is not on the mesh");
    }
}

void AtmDynNumdiff::Apply(PrgVars& prg, AuxVars& aux, const std::vector<MeshField3D*>& qtrc)
{
    for (const MeshField3D* f : {&prg.DDENS, &prg.MOMX, &prg.MOMY, &prg.MOMZ, &prg.THERM, &aux.DENS_hyd,
                                 &aux.THERM_hyd}) {
        CheckOnMesh(f);
    }
    if (params_.diffuse_qtrc) {
        if (qtrc.size() != tracer_num_) {
            throw std::invalid_argument("AtmDynNumdiff::Apply: the number of the fields is not that of the tracers");
        }
        for (const MeshField3D* f : qtrc) CheckOnMesh(f);
    }

    std::visit(
        [&](const auto* elem_op) {
            for (int isub = 0; isub < params_.nsubstep; ++isub) {
                Exchange(*comm_prg_, {&prg.DDENS, &prg.THERM, &prg.MOMZ, &prg.MOMX, &prg.MOMY});
                for (size_t iv_s = 0; iv_s < targets_.size(); iv_s += batch_size_) {
                    ApplyBatch(*elem_op, iv_s, std::min(iv_s + batch_size_, targets_.size()), prg, aux, qtrc);
                }
            }
        },
        op_);
    utility::Fence();
}

//! Diffuses the quantities [iv_s, iv_e) of targets_ (Fortran apply_numfilter_batch).
template <typename ElemOp>
void AtmDynNumdiff::ApplyBatch(const ElemOp& elem_op, size_t iv_s, size_t iv_e, PrgVars& prg, AuxVars& aux,
                               const std::vector<MeshField3D*>& qtrc)
{
    const int LocalMeshNum = mesh_->LocalMeshNum();

    // 1. The diffused quantities q
    const std::vector<Quantity> batch = PrepareBatch(iv_s, iv_e, prg, aux, qtrc);

    std::vector<MeshField3D*> flux, lapla;  // the work fields whose halos are exchanged
    for (const Quantity& v : batch) {
        flux.insert(flux.end(), {v.work->GxV, v.work->GyV});
        if (calc_v_) flux.push_back(v.work->GzV);
        if (params_.laplacian_num > 1) lapla.push_back(v.work->lapla_h);
        if (params_.laplacian_num > 1 && calc_v_) lapla.push_back(v.work->lapla_v);
    }

    // 2. grad q
    for (const Quantity& v : batch) {
        for (int n = 0; n < LocalMeshNum; ++n) {
            ApplyBCEven(n, *v.q, *v.target);
            if (v.target->divide_dens) {
                CalcGrad</*kDivideDens=*/true>(elem_op, n, *v.work, *v.q, *v.q, prg, aux);
            } else {
                CalcGrad</*kDivideDens=*/false>(elem_op, n, *v.work, *v.q, *v.q, prg, aux);
            }
        }
    }
    Exchange(*comm_flux_, flux);

    // 3. The Laplacian and its gradient, N - 1 times
    for (int nd_itr = 1; nd_itr < params_.laplacian_num; ++nd_itr) {
        for (const Quantity& v : batch) {
            for (int n = 0; n < LocalMeshNum; ++n) {
                ApplyBCOdd(n, *v.work, *v.target);
                CalcLaplacian(elem_op, n, *v.work);
            }
        }
        Exchange(*comm_lapla_, lapla);

        for (const Quantity& v : batch) {
            for (int n = 0; n < LocalMeshNum; ++n) {
                ApplyBCEven(n, *v.work->lapla_h, *v.target);
                if (calc_v_) ApplyBCEven(n, *v.work->lapla_v, *v.target);
                CalcGrad</*kDivideDens=*/false>(elem_op, n, *v.work, *v.work->lapla_h, *v.work->lapla_v, prg, aux);
            }
        }
        Exchange(*comm_flux_, flux);
    }

    // 4. The tendencies and the update, in the order of the list (DDENS last)
    for (const Quantity& v : batch) {
        for (int n = 0; n < LocalMeshNum; ++n) {
            ApplyBCOdd(n, *v.work, *v.target);
            if (v.target->kind == Target::kQtrc) {
                CalcTendAndUpdate</*kMulDens=*/true, /*kTracer=*/true>(elem_op, n, *v.work, *v.var, prg, aux);
            } else if (v.target->mul_dens) {
                CalcTendAndUpdate</*kMulDens=*/true, /*kTracer=*/false>(elem_op, n, *v.work, *v.var, prg, aux);
            } else {
                CalcTendAndUpdate</*kMulDens=*/false, /*kTracer=*/false>(elem_op, n, *v.work, *v.var, prg, aux);
            }
        }
    }
}

//! The quantities [iv_s, iv_e) of targets_. PT - PT_hyd and the tracers are copied to work fields, with their halos.
std::vector<AtmDynNumdiff::Quantity> AtmDynNumdiff::PrepareBatch(size_t iv_s, size_t iv_e, PrgVars& prg, AuxVars& aux,
                                                                 const std::vector<MeshField3D*>& qtrc)
{
    const auto prg_field = [&](int varid) -> MeshField3D* {
        switch (varid) {
            case nonhydro3d::kPrgVarDDENS: return &prg.DDENS;
            case nonhydro3d::kPrgVarMOMX: return &prg.MOMX;
            case nonhydro3d::kPrgVarMOMY: return &prg.MOMY;
            case nonhydro3d::kPrgVarMOMZ: return &prg.MOMZ;
            default: return &prg.THERM;
        }
    };
    std::vector<Quantity> batch;
    std::vector<MeshField3D*> scalars;  // the work fields used in this batch
    for (size_t iv = iv_s; iv < iv_e; ++iv) {
        const Target& target = targets_[iv];
        const WorkFields* work = &work_[iv - iv_s];
        MeshField3D* var = target.kind == Target::kQtrc ? qtrc[target.varid] : prg_field(target.varid);
        if (target.kind == Target::kProg) {
            batch.push_back({&target, var, var, work});
            continue;
        }

        ProfScope prof("ND_prep_update", 3);
        MeshField3D* q = &scalar_fields_[scalars.size()];
        scalars.push_back(q);
        batch.push_back({&target, q, var, work});
        for (int n = 0; n < mesh_->LocalMeshNum(); ++n) {
            const int Np = mesh_->RefElem3D().Np(), Ne = mesh_->LocalMesh(n).Ne();
            const auto q_ = q->Local(n).DeviceVal();
            const ConstView2D var_ = var->Local(n).DeviceVal();
            if (target.kind == Target::kPT) {
                const ConstView2D RHOT_hyd = aux.THERM_hyd.Local(n).DeviceVal();
                const ConstView2D DENS_hyd = aux.DENS_hyd.Local(n).DeviceVal();
                const ConstView2D DDENS = prg.DDENS.Local(n).DeviceVal();
                utility::ParallelFor(Np, Ne, [=](size_t p, size_t ke) {
                    q_(p, ke) = (RHOT_hyd(p, ke) + var_(p, ke)) / (DENS_hyd(p, ke) + DDENS(p, ke)) -
                                RHOT_hyd(p, ke) / DENS_hyd(p, ke);
                });
            } else {
                utility::ParallelFor(Np, Ne, [=](size_t p, size_t ke) { q_(p, ke) = var_(p, ke); });
            }
        }
    }
    if (!scalars.empty()) Exchange(*comm_scalar_, scalars);
    return batch;
}

void AtmDynNumdiff::Exchange(data::MeshFieldCommCubeDom3D& comm, const std::vector<MeshField3D*>& fields)
{
    ProfScope prof("ND_comm", 3);
    comm.Put({fields.begin(), fields.end()}, 0);
    comm.Exchange();
    comm.Get({fields.begin(), fields.end()}, 0);
}

//! The boundary conditions of a quantity or its Laplacian.
void AtmDynNumdiff::ApplyBCEven(int n, MeshField3D& f, const Target& target) const
{
    ProfScope prof("ND_bc", 3);
    bnd_->ApplyBCNumdiffEven(n, f.Local(n), target.bc_varid);
    if (target.wall_copy) bnd_->CopyToWallHalo(n, f.Local(n));
}

//! The boundary conditions of the gradient.
void AtmDynNumdiff::ApplyBCOdd(int n, const WorkFields& work, const Target& target) const
{
    ProfScope prof("ND_bc", 3);
    bnd_->ApplyBCNumdiffOdd(n, work.GxV->Local(n), work.GyV->Local(n), work.GzV->Local(n), target.bc_varid);
}

// ---------------------------------------------------------------------------
// Calculation on a local mesh
// ---------------------------------------------------------------------------

//! (GxV, GyV, GzV) = (d Varh/dx, d Varh/dy, d Varv/dz), of Varh / DENS and Varv / DENS if kDivideDens
//! (Fortran numdiff_cal_flx).
template <bool kDivideDens, typename ElemOp>
void AtmDynNumdiff::CalcGrad(const ElemOp& elem_op, int n, const WorkFields& work, const MeshField3D& Varh_,
                             const MeshField3D& Varv_, const PrgVars& prg, const AuxVars& aux)
{
    const auto lmesh = mesh_->LocalMesh(n).DeviceData();
    const size_t Np = mesh_->RefElem3D().Np(), NfpTot = mesh_->RefElem3D().NfpTot(), Ne = lmesh.Ne;
    const Real *Varh = Varh_.Local(n).DeviceVal().data(), *Varv = Varv_.Local(n).DeviceVal().data();
    const Density DENS(prg, aux, n);

    // 1. The numerical flux at the element boundaries
    const auto del_flux = ReserveView<3>(face_work_, NfpTot, 3, Ne);
    {
        ProfScope prof("ND_grad_face", 3);
        const ConstView2D not_wall = not_wall_even_[n].template DeviceView<2>(NfpTot, Ne);
        CalcDelGradDiffVar<kDivideDens>(del_flux, Varh, Varv, DENS, not_wall, lmesh);
    }

    // 2. The gradient at the nodes
    ProfScope prof("ND_grad_mat", 3);
    const auto values = [=](const auto& /*op*/, const element::NodeIndex& node, Real(&v)[2]) {
        const size_t i = node.n + Np * node.ke;
        const Real divisor = kDivideDens ? DENS(i) : 1.0;
        v[0] = Varh[i] / divisor;
        v[1] = Varv[i] / divisor;
    };
    const auto GxV = work.GxV->Local(n).DeviceVal(), GyV = work.GyV->Local(n).DeviceVal();
    const auto GzV = work.GzV->Local(n).DeviceVal();
    const auto gradient = [=](const auto& /*op*/, const element::NodeIndex& node, const Real(&g)[3]) {
        GxV(node.n, node.ke) = g[0];
        GyV(node.n, node.ke) = g[1];
        GzV(node.n, node.ke) = g[2];
    };
    DeviceView<Real, 3> values_work;  // only the GPU needs it
    if (utility::kHasDevice) values_work = ReserveView<3>(node_work_, Np, 2, Ne);
    element::FusedGrad(elem_op.DeviceOp(), Ne, values, del_flux, GetDivMetric(lmesh), gradient, values_work, calc_v_);
}

//! lapla_h = d GxV/dx + d GyV/dy, lapla_v = d GzV/dz (Fortran numdiff_cal_laplacian).
template <typename ElemOp>
void AtmDynNumdiff::CalcLaplacian(const ElemOp& elem_op, int n, const WorkFields& work)
{
    const auto lmesh = mesh_->LocalMesh(n).DeviceData();
    const size_t Np = mesh_->RefElem3D().Np(), NfpTot = mesh_->RefElem3D().NfpTot(), Ne = lmesh.Ne;
    const GradViews g = GetGradViews(work, n);

    // 1. The numerical flux at the element boundaries
    const auto del_flux = ReserveView<3>(face_work_, NfpTot, 2, Ne);
    {
        ProfScope prof("ND_lap_face", 3);
        CalcDelFluxLap(del_flux, g, not_wall_odd_[n].template DeviceView<2>(NfpTot, Ne), lmesh);
    }

    // 2. The divergence at the nodes: 0: horizontal, 1: vertical
    ProfScope prof("ND_lap_mat", 3);
    const auto flux = [=](const auto& /*op*/, const element::NodeIndex& node, Real(&Flux)[3][2]) {
        const size_t i = node.n + Np * node.ke;
        Flux[0][0] = g.GxV[i];
        Flux[1][0] = g.GyV[i];
        Flux[2][0] = 0.0;
        Flux[0][1] = 0.0;
        Flux[1][1] = 0.0;
        Flux[2][1] = g.GzV[i];
    };
    const auto lapla_h = work.lapla_h->Local(n).DeviceVal(), lapla_v = work.lapla_v->Local(n).DeviceVal();
    const auto laplacian = [=](const auto& /*op*/, const element::NodeIndex& node, const Real(&DFlux)[2]) {
        const size_t p = node.n, ke = node.ke;
        lapla_h(p, ke) = DFlux[0] * lmesh.Gsqrt(p, ke);  // FusedDiv divides by Gsqrt
        lapla_v(p, ke) = DFlux[1] * lmesh.Gsqrt(p, ke);
    };
    DeviceView<Real, 4> flux_work;  // only the GPU needs it
    if (utility::kHasDevice) flux_work = ReserveView<4>(node_work_, Np, 3, 2, Ne);
    element::FusedDiv<2>(elem_op.DeviceOp(), Ne, flux, del_flux, GetDivMetric(lmesh), laplacian, flux_work);
}

//! var += dt * (-1)^(N+1) div( coef DENS (GxV, GyV, GzV) ), without DENS if not kMulDens. The tendency is divided
//! by DENS if kTracer, because the variable is the mixing ratio (Fortran numdiff_cal_final_tend, numdiff_tend).
template <bool kMulDens, bool kTracer, typename ElemOp>
void AtmDynNumdiff::CalcTendAndUpdate(const ElemOp& elem_op, int n, const WorkFields& work, MeshField3D& var_,
                                      const PrgVars& prg, const AuxVars& aux)
{
    const auto lmesh = mesh_->LocalMesh(n).DeviceData();
    const size_t Np = mesh_->RefElem3D().Np(), NfpTot = mesh_->RefElem3D().NfpTot(), Ne = lmesh.Ne;
    const GradViews g = GetGradViews(work, n);
    const Density DENS(prg, aux, n);
    const Real nd_sign = params_.laplacian_num % 2 == 1 ? 1.0 : -1.0;
    const Real coef_h = nd_sign * params_.coef_h, coef_v = nd_sign * params_.coef_v;

    // 1. The numerical flux at the element boundaries
    const auto del_flux = ReserveView<3>(face_work_, NfpTot, 1, Ne);
    {
        ProfScope prof("ND_tend_face", 3);
        const ConstView2D not_wall = not_wall_odd_[n].template DeviceView<2>(NfpTot, Ne);
        CalcDelFluxLapWithCoef<kMulDens>(del_flux, g, DENS, coef_h, coef_v, not_wall, lmesh);
    }

    // 2. The divergence at the nodes, and the update
    ProfScope prof("ND_tend_mat", 3);
    const auto flux = [=](const auto& /*op*/, const element::NodeIndex& node, Real(&Flux)[3][1]) {
        const size_t i = node.n + Np * node.ke;
        const Real weight = kMulDens ? DENS(i) : 1.0;
        Flux[0][0] = coef_h * weight * g.GxV[i];
        Flux[1][0] = coef_h * weight * g.GyV[i];
        Flux[2][0] = coef_v * weight * g.GzV[i];
    };
    Real* const var = var_.Local(n).DeviceVal().data();
    const Real dt = params_.dt / params_.nsubstep;
    const auto update = [=](const auto& /*op*/, const element::NodeIndex& node, const Real(&DFlux)[1]) {
        const size_t i = node.n + Np * node.ke;
        const Real tend = DFlux[0] * lmesh.Gsqrt(node.n, node.ke);  // FusedDiv divides by Gsqrt
        if constexpr (kTracer) {
            var[i] += dt * tend / DENS(i);
        } else {
            var[i] += dt * tend;
        }
    };
    DeviceView<Real, 4> flux_work;  // only the GPU needs it
    if (utility::kHasDevice) flux_work = ReserveView<4>(node_work_, Np, 3, 1, Ne);
    element::FusedDiv<1>(elem_op.DeviceOp(), Ne, flux, del_flux, GetDivMetric(lmesh), update, flux_work);
}

}  // namespace fluid_dyn_solver
}  // namespace FElib
