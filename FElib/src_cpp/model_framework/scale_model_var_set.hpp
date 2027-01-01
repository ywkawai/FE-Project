/*
 * @par Description
 * A set of the variables of a model component (e.g. the prognostic variables),
 * the C++ counterpart of ModelVarManager of
 * FElib/src/model_framework/scale_model_var_manager.F90.
 *
 * Usage:
 *   enum Prg { DDENS, MOMX, kPrgNum };
 *   VarSet3D prg(mesh, {{DDENS, "DDENS", "deviation of density", "kg/m3", 3, "XYZ", ""},
 *                       {MOMX, "MOMX", "momentum x", "kg/m2/s", 3, "XYZ", ""}});
 *   prg.RegisterHistory(DDENS);            // after FileHistoryMeshField of the mesh is made
 *   prg.RegisterMonitor(DDENS, "ATM3D");   // after FileMonitorMeshField::SetDim
 *   prg[DDENS];                            // MeshField3D&
 *   ...  each step: prg.PutMonitor(); prg.PutHistory(hist);
 *
 * Differences from the Fortran version:
 *  - The set owns its fields (Fortran: a linked list of pointers to the fields
 *    of the caller). The references to the fields stay valid while the set
 *    lives, also when it is moved.
 *  - The key is the index in the list (from 0). keyID of each VariableInfo must
 *    be that index, so that an enum and the list cannot disagree.
 *  - One set has fields of one kind (VarSet2D, VarSet3D, ...).
 *  - The output of all the registered variables is done here (PutHistory,
 *    PutMonitor; in Fortran, loops in the models).
 *  - The halo exchange is not included: the dynamical core exchanges its fields.
 *  - The kernels and the dynamical core do not take a set: give them the fields
 *    by name (e.g. fluid_dyn_solver::PrgVars), so that the arguments show which
 *    fields are used.
 *
 * RegisterHistory, RegisterMonitor, PutHistory and PutMonitor call the SCALE
 * library: a program that uses them must also link libScaleFECore and SCALE.
 * One that does not needs neither (they are templates, instantiated if used).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <cstddef>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "data/scale_meshfield_base.hpp"
#include "data/scale_variableinfo.hpp"
#include "file/scale_file_history_meshfield.hpp"
#include "file/scale_file_monitor_meshfield.hpp"

namespace FElib {
namespace model_framework {

template <typename FieldT>
class VarSet {
public:
    using Mesh_t = std::decay_t<decltype(std::declval<const FieldT&>().Mesh())>;

    //! Makes the fields (their values are zero).
    //! @param mesh mesh; must outlive the set.
    //! @param info the variables, info[i].keyID == i; may be empty (e.g. no tracers).
    //! @throws std::invalid_argument for a wrong keyID, an empty name or the same name twice.
    VarSet(const Mesh_t& mesh, std::vector<data::VariableInfo> info) : info_(std::move(info))
    {
        fields_.reserve(info_.size());
        for (std::size_t i = 0; i < info_.size(); ++i) {
            const auto& v = info_[i];
            if (v.keyID != static_cast<int>(i)) {
                throw std::invalid_argument("VarSet: keyID of " + v.NAME + " is " + std::to_string(v.keyID) +
                                            ", but it is the variable " + std::to_string(i));
            }
            if (v.NAME.empty()) throw std::invalid_argument("VarSet: no name of the variable " + std::to_string(i));
            if (Find(v.NAME) != static_cast<int>(i)) {
                throw std::invalid_argument("VarSet: two variables of the name " + v.NAME);
            }
            fields_.emplace_back(v.NAME, v.UNIT, mesh);
        }
    }
    VarSet(const VarSet&) = delete;
    VarSet& operator=(const VarSet&) = delete;
    VarSet(VarSet&&) = default;
    VarSet& operator=(VarSet&&) = default;

    int Num() const noexcept { return static_cast<int>(fields_.size()); }

    //! Variable i (Fortran Get2D, Get3D).
    //! @throws std::out_of_range if i is not in [0, Num()) (also for the other functions with i).
    FieldT& operator[](int i) { return fields_[Index(i)]; }
    const FieldT& operator[](int i) const { return fields_[Index(i)]; }
    const data::VariableInfo& Info(int i) const { return info_[Index(i)]; }
    //! The index of the variable of a name; -1 if there is none.
    int Find(const std::string& name) const noexcept
    {
        for (std::size_t i = 0; i < info_.size(); ++i) {
            if (info_[i].NAME == name) return static_cast<int>(i);
        }
        return -1;
    }

    auto begin() noexcept { return fields_.begin(); }
    auto end() noexcept { return fields_.end(); }
    auto begin() const noexcept { return fields_.begin(); }
    auto end() const noexcept { return fields_.end(); }

    //! Registers variable i as a history item, with its name, description, unit
    //! and dimension type (reg_file_history_flag of Fortran Regist).
    void RegisterHistory(int i)
    {
        const auto& v = Info(i);
        (*this)[i].SetHistID(file::FileHistoryMeshField::Reg(v.NAME, v.DESC, v.UNIT, v.dim_type));
    }
    //! Registers variable i as a monitor item (monitor_flag of Fortran Regist):
    //! the unit is that of the integral (UNIT*m2 or UNIT*m3).
    //! @param dim_type a dimension type of the monitor (FileMonitorMeshField::SetDim), e.g. "ATM3D".
    void RegisterMonitor(int i, const std::string& dim_type)
    {
        static_assert(!std::is_same_v<FieldT, data::MeshField1D>, "the monitor of 1D fields is not supported");
        const auto& v = Info(i);
        const char* const measure = std::is_same_v<FieldT, data::MeshField2D> ? "*m2" : "*m3";
        (*this)[i].SetMonitorID(file::FileMonitorMeshField::Reg(v.NAME, v.DESC, v.UNIT + measure, dim_type));
    }

    //! Puts the registered variables to the history (those to be output at this step).
    //! @param hist the history output of the mesh of the set.
    void PutHistory(const file::FileHistoryMeshField& hist) const
    {
        for (const auto& f : fields_) {
            if (f.HistID() > 0) hist.Put(f.HistID(), f);
        }
    }
    //! Puts the integrals of the registered variables to the monitor. All the processes must call it.
    void PutMonitor() const
    {
        for (const auto& f : fields_) {
            if (f.MonitorID() > 0) file::FileMonitorMeshField::Put(f.MonitorID(), f);
        }
    }

private:
    std::size_t Index(int i) const
    {
        if (i < 0 || i >= Num()) {
            throw std::out_of_range("VarSet: no variable " + std::to_string(i) + " (" + std::to_string(Num()) +
                                    " variables)");
        }
        return static_cast<std::size_t>(i);
    }

    std::vector<data::VariableInfo> info_;
    std::vector<FieldT> fields_;
};

using VarSet1D = VarSet<data::MeshField1D>;
using VarSet2D = VarSet<data::MeshField2D>;
using VarSet3D = VarSet<data::MeshField3D>;

}  // namespace model_framework
}  // namespace FElib
