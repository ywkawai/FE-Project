/*
 * @par Description
 * Base class of the halo exchange of mesh fields between local meshes (MPI).
 * Ported from FElib/src/data/scale_meshfieldcomm_base.F90 (the path used by
 * the regional meshes: put_facebuf, exchange_start, get_facebuf).
 *
 * Usage (three steps, so that computation can overlap the communication):
 *
 *   comm.Put({&u, &v}, 0);   // boundary values of u, v -> send buffers (fields 0, 1)
 *   comm.Exchange();         // start the communication
 *   ...                      // (independent computation)
 *   comm.Get({&u, &v}, 0);   // wait, then received values -> halos of u, v
 *
 * For each face f of each local mesh n, the Nnode(f, n) boundary nodes listed
 * by VMapB (or by the widened VMapB of a halo of several nodes) are sent to
 * the neighbor tile across the face (the tile maps of the mesh); the values
 * received across face f are stored in the halo of the field, after those of
 * the faces before f: val(Np*Ne + is_f(f, n) + i), i in [0, Nnode(f, n)).
 * A face whose neighbor tile is on the same process is copied directly.
 *
 * Design (see data/PORTING_STATUS.md):
 *  - The communicator is given to the constructor (no global communicator);
 *    its size and rank must equal those of the mesh. It is duplicated
 *    (MPI_Comm_dup, collective), so the messages never mix with others, and
 *    the tag of a message is the (local mesh, face) that receives it. So every
 *    process must create its communication objects in the same order (as in
 *    Fortran, whose tags count the objects instead).
 *  - Destroy the object before MPI_Finalize.
 *  - The fields are MeshFieldBase pointers of any dimension; each field must
 *    be on the local meshes of this object (checked) and of type kNodesVal.
 *  - A call out of order (Put or Exchange while a communication is pending, Get
 *    without Exchange) throws std::logic_error (Fortran: PRC_abort).
 *  - The data stay on the device (as the Fortran OpenACC version): Put reads
 *    and Get writes the device arrays of the fields (DeviceData(); the same
 *    arrays as the host ones without OpenACC), with one kernel per local mesh
 *    and field over the boundary nodes of all the faces. The send and receive
 *    buffers are one contiguous array each: face (f, n) at offset off(f, n),
 *    shape (Nnode(f, n), FieldNumTot).
 *  - Without OpenACC, Put and Get copy face by face and field by field (the
 *    contiguous loops of the CPU version of Fortran), and Get reads a face
 *    whose neighbor is on the same process from the send buffer of the
 *    neighbor face, without the copy into the receive buffer.
 *  - MPI: with OpenACC, the buffers are copied to the host before the sends
 *    and to the device after the receives, or, with GPU-aware MPI
 *    (SetGPUAwareMPI(true); default true if built with -DGPU_AWARE_MPI), the
 *    device buffers are given to MPI. Faces on the same process are copied on
 *    the device in Get (after the receive buffer is updated).
 *  - Not ported: the Fujitsu MPI extension, extract_bounddata* /
 *    set_bounddata* and the buffers of the whole object (send_buf(:,:,:)), which
 *    only the cubed-sphere communication uses.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <mpi.h>

#include <cstddef>
#include <vector>

#include "element/scale_element_base.hpp"
#include "mesh/scale_localmesh_base.hpp"
#include "mesh/scale_mesh_base.hpp"
#include "scale_meshfield_base.hpp"
#include "utility/dual_array.hpp"

namespace FElib {
namespace data {

//! Communication across one face of one local mesh (Fortran LocalMeshCommData).
struct LocalMeshCommFace {
    int Nnode = 0;          //< Number of nodes sent and received (Fortran Nnode_LCMeshFace)
    int faceID = 0;         //< Own face ID
    int s_tileID = 0;       //< Destination tile
    int s_faceID = 0;       //< Destination face
    int s_panelID = 0;      //< Destination panel
    int s_rank = 0;         //< Destination process
    int s_tilelocalID = 0;  //< Local mesh index of the destination tile in its process
};

class MeshFieldCommBase {
public:
    virtual ~MeshFieldCommBase();
    MeshFieldCommBase(const MeshFieldCommBase&) = delete;
    MeshFieldCommBase& operator=(const MeshFieldCommBase&) = delete;
    MeshFieldCommBase(MeshFieldCommBase&&) = delete;
    MeshFieldCommBase& operator=(MeshFieldCommBase&&) = delete;

    int SFieldNum() const noexcept { return sfield_num_; }
    int HVFieldNum() const noexcept { return hvfield_num_; }
    int HTensorFieldNum() const noexcept { return htensorfield_num_; }
    //! sfield_num + 2*hvfield_num + 4*htensorfield_num: the number of field slots.
    int FieldNumTot() const noexcept { return field_num_tot_; }
    int NfacesComm() const noexcept { return nfaces_comm_; }
    int LocalMeshNum() const noexcept { return static_cast<int>(lcmeshes_.size()); }
    int BufSizePerField() const noexcept { return bufsize_per_field_; }
    bool UseVMapWide() const noexcept { return !VMapB2_.empty(); }
    //! Boundary nodes sent by each local mesh: the widened VMapB, or the VMapB of the local mesh.
    const std::vector<int>& VMapB2() const noexcept { return VMapB2_; }
    //! The face f of local mesh n.
    //! @throws std::out_of_range for f or n out of range.
    const LocalMeshCommFace& Face(int f, int n) const;
    //! The duplicated communicator.
    MPI_Comm Comm() const noexcept { return comm_; }

    //! Copies the boundary values of fields into the send buffers of field
    //! slots [varid_s, varid_s + fields.size()) (Fortran Put).
    //! @throws std::invalid_argument for a field not on these local meshes, not
    //!         of type kNodesVal or slots out of range; std::logic_error if a
    //!         communication is pending.
    void Put(const std::vector<const MeshFieldBase*>& fields, int varid_s);
    //! Starts the communication of the send buffers (Fortran Exchange).
    //! @throws std::logic_error if a communication is pending.
    void Exchange();
    //! Waits for the communication, then copies the received values of field
    //! slots [varid_s, varid_s + fields.size()) into the halos of fields (Fortran Get).
    //! @throws std::invalid_argument as Put; std::logic_error unless Exchange was called.
    void Get(const std::vector<MeshFieldBase*>& fields, int varid_s);

    //! Sets up persistent communication (MPI_Send_init/MPI_Recv_init; Fortran
    //! Prepare_PC); Exchange then starts the persistent requests.
    //! @throws std::logic_error if already prepared or a communication is pending.
    void PreparePC();
    bool UsesPC() const noexcept { return use_pc_; }

    //! Gives MPI the device buffers (true) or host copies of them (false).
    //! No effect without OpenACC (the buffers are the same).
    //! @throws std::logic_error after PreparePC or while a communication is pending.
    void SetGPUAwareMPI(bool on);
    bool UsesGPUAwareMPI() const noexcept { return gpu_aware_; }

protected:
    //! @param comm communicator of the processes of the mesh (duplicated; collective).
    //! @param bufsize_per_field number of nodes sent by a local mesh per field.
    //! @param Nnode_face (nfaces_comm, LocalMeshNum) column-major: nodes per face.
    //! @param lcmeshes the local meshes of mesh (LocalMeshNum of them).
    //! @param VMapB2 widened VMapB shared by the local meshes; empty: their own VMapB.
    //! @throws std::invalid_argument on an invalid argument, or if the size or
    //!         rank of comm differs from those of mesh.
    MeshFieldCommBase(MPI_Comm comm, int sfield_num, int hvfield_num, int htensorfield_num, int bufsize_per_field,
                      int nfaces_comm, const std::vector<int>& Nnode_face, const mesh::MeshBase& mesh,
                      std::vector<const mesh::LocalMeshBase*> lcmeshes, std::vector<int> VMapB2);

private:
    std::size_t FaceIndex(int f, int n) const
    {
        return static_cast<std::size_t>(f) + static_cast<std::size_t>(n) * static_cast<std::size_t>(nfaces_comm_);
    }
    //! Tag of the message received across face f of local mesh n.
    int Tag(int n, int f) const { return n * nfaces_comm_ + f; }
    //! Buffer pointer given to MPI (device with GPU-aware MPI, host otherwise).
    Real* MPIBuf(const utility::DualArray<Real>& b, std::size_t fi) const
    {
        return (gpu_aware_ ? b.DeviceData() : b.HostData()) + off_[fi];
    }
    bool StageOnHost() const noexcept { return utility::kHasDevice && !gpu_aware_ && has_remote_; }
    void CheckFields(const std::vector<const MeshFieldBase*>& fields, int varid_s, const char* who) const;
    void CheckOrder(bool pending_expected, const char* who) const;
    void StartRequests();
    void WaitAll();

    MPI_Comm comm_ = MPI_COMM_NULL;
    int myrank_ = 0;
    int sfield_num_ = 0, hvfield_num_ = 0, htensorfield_num_ = 0, field_num_tot_ = 0;
    int nfaces_comm_ = 0;
    int bufsize_per_field_ = 0;
    std::vector<const mesh::LocalMeshBase*> lcmeshes_;
    std::vector<int> VMapB2_;
    utility::DualArray<int> VMapB2_d_;      //< VMapB2_ on the device
    std::vector<LocalMeshCommFace> faces_;  //< (nfaces_comm, LocalMeshNum)
    std::vector<int> is_f_;                 //< (nfaces_comm, LocalMeshNum): first node of each face
    std::vector<std::size_t> off_;          //< (nfaces_comm, LocalMeshNum): offset of each face in the buffers
    utility::DualArray<Real> send_buf_, recv_buf_;
    //! For boundary node j of local mesh n (j in [0, Nnode_all(n)), at
    //! node_ofs_[n] + j): slot v is at buffer index node_base_ + v * node_stride_.
    std::vector<std::size_t> node_ofs_;     //< (LocalMeshNum + 1)
    utility::DualArray<int> node_base_, node_stride_;
    //! Faces on the same process: recv_buf_[local_dst_[k]] = send_buf_[local_src_[k]].
    //! node_base_, node_stride_, local_dst_ and local_src_ are used by the kernels
    //! with OpenACC only (the host loops use is_f_ and off_).
    utility::DualArray<int> local_dst_, local_src_;
    bool has_remote_ = false;               //< some face is on another process
    std::vector<MPI_Request> requests_;     //< pending (or persistent) requests
    bool use_pc_ = false;
    bool pending_ = false;
#ifdef GPU_AWARE_MPI
    bool gpu_aware_ = true;
#else
    bool gpu_aware_ = false;
#endif
};

}  // namespace data
}  // namespace FElib
