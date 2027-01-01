/*
 * @par Description
 * The common parts of the drivers of the dynamical core and of the tracer advection (and of the numerical
 * diffusion): the element operation chosen at run time and its modal filter, the check of the arguments,
 * the RK schemes of the local meshes, and short functions for the fields.
 * It corresponds to FElib/src/fluid_dyn_solver/scale_atm_dyn_dgm_driver_base.F90
 * (AtmDynDGMDriver_base3D_Init), but it is a set of functions instead of a base class.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>
#include <type_traits>
#include <variant>
#include <vector>

#include "common/scale_proc_context.hpp"
#include "common/scale_timeint_rk.hpp"
#include "data/scale_meshfield_base.hpp"
#include "data/scale_meshfieldcomm_base.hpp"
#include "element/scale_element_modalfilter.hpp"
#include "element/scale_element_operation.hpp"
#include "mesh/scale_mesh_base3d.hpp"

namespace FElib {
namespace fluid_dyn_solver {

using data::MeshField3D;

//! The element operation, chosen at run time (not owned; must outlive the driver).
using ElemOpRef = std::variant<const element::ElementOperationTensorProd3D*, const element::ElementOperationGeneral*>;

//! The type of the modal filter that matches an element operation.
template <typename ElemOp>
using ModalFilterOf = std::conditional_t<std::is_same_v<ElemOp, element::ElementOperationTensorProd3D>,
                                         element::ModalFilter3DTensorProd, element::ModalFilter3DGeneral>;
//! The modal filter that matches the element operation of a driver; empty if it is not used.
using ModalFilterVariant =
    std::variant<std::monostate, element::ModalFilter3DTensorProd, element::ModalFilter3DGeneral>;

//! Sets filter to the one that matches op.
void SetupModalFilter(ModalFilterVariant& filter, ElemOpRef op, const mesh::MeshBase3D& mesh,
                      const element::ModalFilterParams& mf_h, const element::ModalFilterParams& mf_v);

//! Checks the arguments common to the drivers. caller is the name of the class in the messages.
//! @throws std::invalid_argument if dt is not positive, proc does not match mesh, or op is null or does not
//!         match the element of mesh.
void CheckDriverArgs(const std::string& caller, const common::ProcContext& proc, const mesh::MeshBase3D& mesh,
                     ElemOpRef op, double dt);
//! The same without dt.
void CheckDriverArgs(const std::string& caller, const common::ProcContext& proc, const mesh::MeshBase3D& mesh,
                     ElemOpRef op);

//! The RK schemes of the local meshes, for var_num variables of (Np, NeA).
std::vector<common::TimeIntRK<2>> MakeTimeInt(const std::string& tint_type, double dt, int var_num,
                                              const mesh::MeshBase3D& mesh);

//! The interior nodes of local mesh n.
common::BoxRange<2> InteriorNodes(const mesh::MeshBase3D& mesh, int n);

//! dst = src at the interior nodes of local mesh n. The kernel is asynchronous.
void CopyInterior(MeshField3D& dst, const MeshField3D& src, int n);

//! Exchanges the halos of the fields (the scalars first, then the horizontal vectors).
void ExchangeHalo(data::MeshFieldCommBase& comm, const std::vector<data::MeshFieldBase*>& fields);

}  // namespace fluid_dyn_solver
}  // namespace FElib
