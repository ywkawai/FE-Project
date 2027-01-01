/*
 * @par Description
 * Driver of the sub-grid scale turbulence schemes on the regional and global domains (DGM): calculates the
 * tendencies of the momentum, RHOT and the tracers. Ported from
 * FElib/src/turbulence/scale_atm_phy_tb_dgm_driver.F90 (AtmPhyTbDGMDriver: Init, Tendency, Final).
 *
 * One call of CalcTendency, as in Fortran:
 *   for each local mesh: the boundary conditions of the variables     (PROF ATM_PHY_TB_bnd)
 *                        the stress tensor, the heat flux, Nu, Kh and TKE (ATM_PHY_TB_cal_grad)
 *   exchange the halos of the stress tensor and the heat flux         (ATM_PHY_TB_exchange_prgv)
 *   the modal filter of Nu and Kh, if enabled                         (ATM_PHY_TB_filter_NU_KH)
 *   for each local mesh: the boundary conditions of them              (ATM_PHY_TB_bnd)
 *                        the tendencies                               (ATM_PHY_TB_cal_tend)
 *   for each advected tracer: the flux (ATM_PHY_TB_cal_grad_qtrc), the exchange, the tendency
 *                                                                     (ATM_PHY_TB_cal_tend_qtrc)
 *
 * As in Fortran, the modal filter is applied after the stress tensor and the heat flux are
 * calculated, so it changes only the diffusion of the tracers and the output of Nu and Kh.
 *
 * Differences from the Fortran version:
 *  - The parameters are given (DriverTbParams) instead of read from the namelists.
 *  - The caller owns the tendencies, the auxiliary and diagnostic variables; the driver owns the work
 *    fields of the tracers and the halo exchange.
 *  - DNS and SMAGORINSKY are only for the regional domain, SMAGORINSKY_GLOBAL is only for the global one
 *    (otherwise std::invalid_argument). Fortran also runs DNS and SMAGORINSKY on the cubed sphere, although they do
 *    not have the metric terms.
 *  - Not supported: the quasi-global filter of Nu and Kh.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <functional>
#include <memory>
#include <string>
#include <variant>
#include <vector>

#include "common/scale_proc_context.hpp"
#include "data/scale_meshfieldcomm_base.hpp"
#include "fluid_dyn_solver/scale_atm_dyn_dgm_driver_base.hpp"
#include "mesh/scale_mesh_cubedom3d.hpp"
#include "mesh/scale_mesh_cubedspheredom3d.hpp"
#include "turbulence/scale_atm_phy_tb_dgm_common.hpp"
#include "turbulence/scale_atm_phy_tb_dgm_dns.hpp"
#include "turbulence/scale_atm_phy_tb_dgm_globalsmg.hpp"
#include "turbulence/scale_atm_phy_tb_dgm_smg.hpp"

namespace FElib {
namespace turbulence {

//! Parameters of the driver (the Fortran namelists PARAM_ATMOS_PHY_TB and PARAM_ATMOS_PHY_TB_DGM_*).
struct DriverTbParams {
    std::string tb_type = "SMAGORINSKY";  //!< TB_TYPE: DNS, SMAGORINSKY or SMAGORINSKY_GLOBAL
    TbDnsParams dns;                      //!< used with DNS
    TbSmgParams smg;                      //!< used with SMAGORINSKY and SMAGORINSKY_GLOBAL
    bool modal_filter_flag = false;       //!< the modal filter of Nu and Kh
    //! PostModalFilter_EtaC_h, _ALPHA_h, _ORDER_h and the vertical ones (defaults as in Fortran).
    element::ModalFilterParams mf_h{0.0, 0.0, 16}, mf_v{0.0, 0.0, 16};
};

class AtmPhyTbDGMDriver {
public:
    //! Collective over proc.comm. The driver holds halo-exchange objects: destroy it before MPI_Finalize.
    //! @param proc communicator of the processes of mesh (its size and rank must equal the mesh's).
    //! @param mesh mesh, whose metrics have been set; must outlive this object.
    //! @param op element operation for the element of mesh; must outlive this object.
    //! @param bnd boundary conditions on mesh, those of the dynamical core; must outlive this object.
    //! @param tracers all the tracers, in the order of the fields given to CalcTendency.
    //! @throws std::invalid_argument for a tb_type that is not for the mesh, or an op or proc that does not match.
    AtmPhyTbDGMDriver(const common::ProcContext& proc, const mesh::MeshCubeDom3D& mesh,
                      fluid_dyn_solver::ElemOpRef op, const fluid_dyn_solver::AtmDynBnd& bnd,
                      const DriverTbParams& params, const std::vector<fluid_dyn_solver::TracerSpec>& tracers = {});
    //! The same on the cubed sphere.
    AtmPhyTbDGMDriver(const common::ProcContext& proc, const mesh::MeshCubedSphereDom3D& mesh,
                      fluid_dyn_solver::ElemOpRef op, const fluid_dyn_solver::AtmDynBnd& bnd,
                      const DriverTbParams& params, const std::vector<fluid_dyn_solver::TracerSpec>& tracers = {});
    ~AtmPhyTbDGMDriver();

    AtmPhyTbDGMDriver(const AtmPhyTbDGMDriver&) = delete;
    AtmPhyTbDGMDriver& operator=(const AtmPhyTbDGMDriver&) = delete;

    //! Overwrites the tendencies tend (TbTend, then those of the tracers) and the variables tb. The
    //! tendencies of the tracers that are not advected are not changed.
    //! @param in see TbInput. @param qtrc mixing ratios of the tracers, whose halos must be filled.
    //! @throws std::invalid_argument for a wrong number of fields or a field that is not on the mesh.
    void CalcTendency(const std::vector<MeshField3D*>& tend, TbVars& tb, const TbInput& in,
                      const std::vector<MeshField3D*>& qtrc = {});

private:
    using Scheme = std::variant<AtmPhyTbDgmDns, AtmPhyTbDgmSmg, AtmPhyTbDgmGlobalSmg>;
    //! Makes the halo exchange of (scalars, horizontal vectors, horizontal tensors) on the mesh.
    using CommFactory = std::function<std::unique_ptr<data::MeshFieldCommBase>(int, int, int)>;

    AtmPhyTbDGMDriver(const common::ProcContext& proc, const mesh::MeshBase3D& mesh, fluid_dyn_solver::ElemOpRef op,
                      const fluid_dyn_solver::AtmDynBnd& bnd, const DriverTbParams& params,
                      const std::vector<fluid_dyn_solver::TracerSpec>& tracers, Scheme scheme,
                      const CommFactory& make_comm);
    static Scheme MakeScheme(const DriverTbParams& params, const mesh::MeshCubeDom3D& mesh);
    static Scheme MakeScheme(const DriverTbParams& params, const mesh::MeshCubedSphereDom3D& mesh);

    //! The steps of CalcTendency, for all local meshes.
    template <typename ElemOp>
    void CalcTendencyImpl(const ElemOp& op, const std::vector<MeshField3D*>& tend, TbVars& tb, const TbInput& in,
                          const std::vector<MeshField3D*>& qtrc);
    //! The boundary conditions of the variables, then the stress tensor, the heat flux, Nu, Kh and TKE.
    template <typename ElemOp>
    void CalcStressFlux(const ElemOp& op, TbVars& tb, const TbInput& in);
    //! The boundary conditions of the stress tensor and the heat flux, then the tendencies of the momentum and RHOT.
    template <typename ElemOp>
    void CalcMomentumHeatTend(const ElemOp& op, const TendFields& tend, TbVars& tb, const TbInput& in);
    //! The tendency of a tracer.
    //! @param calc_grad_dens calculate also the gradient of the density, which is common to the tracers.
    template <typename ElemOp>
    void CalcTracerTend(const ElemOp& op, MeshField3D& RHOQ_t, const MeshField3D& QTRC, const MeshField3D& Kh,
                        const TbInput& in, bool calc_grad_dens);
    void ApplyModalFilter(MeshField3D& f);

    //! The scheme on the global domain, which has its own tendencies; nullptr on the regional domain.
    const AtmPhyTbDgmGlobalSmg* GlobalScheme() const { return std::get_if<AtmPhyTbDgmGlobalSmg>(&scheme_); }

    const mesh::MeshBase3D* mesh_;
    fluid_dyn_solver::ElemOpRef op_;
    const fluid_dyn_solver::AtmDynBnd* bnd_;
    std::vector<fluid_dyn_solver::TracerSpec> tracers_;
    AtmPhyTbDgmCommon common_;
    Scheme scheme_;
    fluid_dyn_solver::ModalFilterVariant modal_filter_;
    utility::DualArray<Real> filter_out_, filter_work_;
    std::vector<MeshField3D> DFQ_, grad_dens_;  //!< (x, y, z) each; empty without tracers
    std::unique_ptr<data::MeshFieldCommBase> comm_aux_, comm_DFQ_;
};

}  // namespace turbulence
}  // namespace FElib
