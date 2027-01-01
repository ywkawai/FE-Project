/*
 * @par Description
 * Monitor output of mesh fields (C++ version of FElib/src/file/scale_file_monitor_meshfield.F90).
 *
 * As in Fortran, the monitor file is written by the SCALE library
 * (scale_monitor), through the C binding FElib/src/file/scale_cbind_file_monitor.F90;
 * this layer computes the integrals of the fields over the local meshes of
 * the process,
 *   sum over the elements and nodes of IntWeight_lgl(p) * J(p,ke) * Gsqrt(p,ke) * val(p,ke),
 * and the area or the volume of a mesh (the same without val). The SCALE
 * library sums them over the processes (MONITOR_GLOBAL_SUM), takes the
 * deviations from the first step (MONITOR_USEDEVIATION) or integrates the
 * tendencies in time, and writes them. The items, the interval and the file
 * name are those of PARAM_MONITOR and MONITOR_ITEM in the configuration file
 * (read by the SCALE library).
 *
 * Usage (after ScaleSetup, CalendarSetup and TimeManagerInit):
 *   FileMonitorMeshField::Setup(TimeManagerState().dtsec);
 *   FileMonitorMeshField::SetDim(mesh, "ATM3D");          // the total volume of the mesh
 *   const int id = FileMonitorMeshField::Reg("DENS", "density", "kg", "ATM3D");
 *   ...  each step:
 *   FileMonitorMeshField::Put(id, dens);                  // all the processes (collective)
 *   FileMonitorMeshField::Write("MAIN", TimeManagerState().nowstep);
 *   ...  at the end: FileMonitorMeshField::Finalize();
 *
 * The integrals are computed in the order of FElib Fortran (cal_total_lc):
 * on the host, element by element and node by node in one running sum (in
 * parallel with an OpenMP reduction, as in Fortran); with OpenACC, the sums
 * over the nodes of each element are computed on the device and summed on the
 * host. Without OpenMP and OpenACC, the values are those of Fortran bit for bit.
 *
 * These functions call Fortran: a program that uses them must also link
 * libScaleFECore (FElib Fortran) and the SCALE library, as for
 * common/scale_cbind_scalelib.hpp. The state (the items and the file) is that
 * of the SCALE library, one per program.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

#include "data/scale_meshfield_base.hpp"
#include "mesh/scale_mesh_base2d.hpp"
#include "mesh/scale_mesh_base3d.hpp"

namespace FElib {
namespace file {

using element::Real;

//! The monitor output of FElib (Fortran: FILE_monitor_meshfield_*). Only
//! static functions: the state is kept by the SCALE library (scale_monitor).
class FileMonitorMeshField {
public:
    FileMonitorMeshField() = delete;

    //! MONITOR_setup (FILE_monitor_meshfield_setup): reads PARAM_MONITOR and MONITOR_ITEM.
    //! @param dt time step [s], with which the tendency items are integrated.
    static void Setup(double dt);

    //! Register the dimension type of a mesh (FILE_monitor_meshfield_set_dim2D/3D):
    //! its total area (2D) or volume (3D) over the local meshes of the process.
    static void SetDim(const mesh::MeshBase2D& mesh, const std::string& dim_type);
    static void SetDim(const mesh::MeshBase3D& mesh, const std::string& dim_type);

    //! Register a monitor item (FILE_monitor_meshfield_reg = MONITOR_reg).
    //! @param dim_type a dimension type registered by SetDim.
    //! @param is_tendency if true, the values put are integrated in time.
    //! @return the ID of the item (passed to Put); -1 if the item is not
    //!         requested in MONITOR_ITEM (Put then does nothing).
    static int Reg(const std::string& name, const std::string& desc, const std::string& unit,
                   const std::string& dim_type, bool is_tendency = false);

    //! Put the integral of a field (FILE_monitor_meshfield_put2D/3D). With
    //! MONITOR_GLOBAL_SUM (the default), all the processes must call it for
    //! each item, in the same order (the sum over the processes is collective).
    //! Nothing is done if itemid <= 0.
    static void Put(int itemid, const data::MeshField2D& field);
    static void Put(int itemid, const data::MeshField3D& field);

    //! MONITOR_write (FILE_monitor_meshfield_write): write the items of this
    //! step (memo, e.g. "MAIN", is written on the line; at most 4 characters).
    static void Write(const std::string& memo, int nowstep);
    //! MONITOR_finalize (FILE_monitor_meshfield_final): close the file. Call it once at the end.
    static void Finalize();

    //! The integral of a field over the local meshes of the process (the
    //! value given to MONITOR_put).
    static Real LocalIntegral(const data::MeshField2D& field);
    static Real LocalIntegral(const data::MeshField3D& field);
    //! The area (2D) or the volume (3D) of the local meshes of the process
    //! (the total area given to MONITOR_set_dim).
    static Real LocalMeasure(const mesh::MeshBase2D& mesh);
    static Real LocalMeasure(const mesh::MeshBase3D& mesh);
};

}  // namespace file
}  // namespace FElib
