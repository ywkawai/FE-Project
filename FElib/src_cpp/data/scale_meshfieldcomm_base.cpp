#include "scale_meshfieldcomm_base.hpp"

#include <algorithm>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

#include "utility/omp_pragma.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace data {

namespace {

constexpr const char* kClassName = "MeshFieldComm";

//! Maximum number of fields packed or unpacked by one kernel in Put/Get: the
//! launches, not the memory traffic, bound the time on a GPU for small meshes.
constexpr int kMaxFusedFields = 16;

//! The arrays of the fields of one kernel. Trivially copyable: captured by value.
template <typename T>
struct FieldPtrs {
    T* p[kMaxFusedFields];
};

//! The kinds of the field slots of one kernel (as FieldPtrs).
template <typename T>
struct SlotKinds {
    T k[kMaxFusedFields];
};

//! Component (a, b) of the tensor R T R^T, for the matrices R(i, j) = R[i + 2*j] and T(i, j) = T[(i + 2*j) * st].
inline Real RotateTensor(const Real* R, const Real* T, std::size_t st, int a, int b)
{
    return R[a] * (R[b] * T[0] + R[b + 2] * T[2 * st]) + R[a + 2] * (R[b] * T[st] + R[b + 2] * T[3 * st]);
}

void Require(bool cond, const char* who, const std::string& what)
{
    if (!cond) throw std::invalid_argument(std::string(who) + ": " + what);
}
}  // namespace

MeshFieldCommBase::MeshFieldCommBase(MPI_Comm comm, int sfield_num, int hvfield_num, int htensorfield_num,
                                     int bufsize_per_field, int nfaces_comm, const std::vector<int>& Nnode_face,
                                     const mesh::MeshBase& mesh, std::vector<const mesh::LocalMeshBase*> lcmeshes,
                                     std::vector<int> VMapB2, const std::vector<int>& reversed_nodes)
    : sfield_num_(sfield_num), hvfield_num_(hvfield_num), htensorfield_num_(htensorfield_num),
      field_num_tot_(sfield_num + 2 * hvfield_num + 4 * htensorfield_num), nfaces_comm_(nfaces_comm),
      bufsize_per_field_(bufsize_per_field), lcmeshes_(std::move(lcmeshes)), VMapB2_(std::move(VMapB2))
{
    CheckArguments(comm, mesh, Nnode_face);
    MPI_Comm_rank(comm, &myrank_);

    //- The faces and their destinations
    const std::size_t buf_total = SetFaces(mesh, Nnode_face);
    CheckNeighborFaces();

    //- The nodes to send
    SetSendNodes(reversed_nodes);

    //- The buffers, and the maps between them and the nodes
    send_buf_ = utility::DualArray<Real>(buf_total);
    recv_buf_ = utility::DualArray<Real>(buf_total);
    SetBufferMaps();
    SetLocalCopyMaps();

    CheckMaxTag();
    MPI_Comm_dup(comm, &comm_);
}

void MeshFieldCommBase::CheckArguments(MPI_Comm comm, const mesh::MeshBase& mesh,
                                       const std::vector<int>& Nnode_face) const
{
    Require(sfield_num_ >= 0 && hvfield_num_ >= 0 && htensorfield_num_ >= 0, kClassName,
            "the numbers of fields must be >= 0");
    Require(field_num_tot_ > 0, kClassName, "there must be at least one field");
    Require(nfaces_comm_ >= 1 && nfaces_comm_ <= mesh.NsideTile(), kClassName,
            "nfaces_comm must be in [1, NsideTile]");
    Require(LocalMeshNum() == mesh.LocalMeshNum(), kClassName, "one local mesh per local mesh of the mesh");
    Require(static_cast<int>(Nnode_face.size()) == nfaces_comm_ * LocalMeshNum(), kClassName,
            "Nnode_face must be (nfaces_comm, LocalMeshNum)");

    int size = 0, rank = 0;
    MPI_Comm_size(comm, &size);
    MPI_Comm_rank(comm, &rank);
    Require(size == mesh.PrcNum() && rank == mesh.PrcMyrank(), kClassName,
            "the size and rank of the communicator must equal PrcNum() and PrcMyrank() of the mesh");
}

std::size_t MeshFieldCommBase::SetFaces(const mesh::MeshBase& mesh, const std::vector<int>& Nnode_face)
{
    const auto TileID_map = mesh.TileID_globalMap(), TileFaceID_map = mesh.TileFaceID_globalMap();
    const auto TilePanelID_map = mesh.TilePanelID_globalMap();
    const auto reversed_map = mesh.TileFaceReversed_globalMap();
    const auto PRCrank_map = mesh.PRCrank_globalMap(), local_map = mesh.TileID_global2localMap();

    faces_.resize(Nnode_face.size());
    is_f_.resize(Nnode_face.size());
    off_.resize(Nnode_face.size());
    node_ofs_.assign(1, 0);
    std::size_t buf_total = 0;
    for (int n = 0; n < LocalMeshNum(); ++n) {
        const mesh::LocalMeshBase& lcmesh = *lcmeshes_[n];
        Require(lcmesh.LcdomID() == n, kClassName, "lcmeshes must be the local meshes of the mesh, in order");
        int is = 0;
        for (int f = 0; f < nfaces_comm_; ++f) {
            const int fi = FaceIndex(f, n);
            LocalMeshCommFace& face = faces_[fi];
            face.Nnode = Nnode_face[fi];
            Require(face.Nnode >= 0, kClassName, "Nnode_face must be >= 0");
            face.faceID = f;
            face.s_tileID = TileID_map(f, lcmesh.TileID());
            face.s_faceID = TileFaceID_map(f, lcmesh.TileID());
            face.s_panelID = TilePanelID_map(f, lcmesh.TileID());
            face.reversed = reversed_map(f, lcmesh.TileID()) != 0;
            face.s_rank = PRCrank_map(face.s_tileID);
            face.s_tilelocalID = local_map(face.s_tileID);
            if (face.s_rank != myrank_) has_remote_ = true;

            is_f_[fi] = is;
            is += face.Nnode;
            off_[fi] = buf_total;
            buf_total += static_cast<std::size_t>(face.Nnode) * field_num_tot_;
        }
        node_ofs_.push_back(node_ofs_.back() + is);

        const int Nnode_all = is;
        const int VMapB_size = static_cast<int>(VMapB2_.empty() ? lcmesh.VMapB().size() : VMapB2_.size());
        Require(Nnode_all <= bufsize_per_field_, kClassName, "the faces have more nodes than bufsize_per_field");
        Require(Nnode_all <= VMapB_size, kClassName, "the faces have more nodes than VMapB");
        Require(Nnode_all <= lcmesh.RefElem().Np() * (lcmesh.NeA() - lcmesh.Ne()), kClassName,
                "the halo of the local mesh is too small for the received nodes");
    }
    Require(buf_total <= static_cast<std::size_t>(std::numeric_limits<int>::max()), kClassName,
            "the buffers are too large for int indices");
    return buf_total;
}

void MeshFieldCommBase::CheckNeighborFaces() const
{
    for (const LocalMeshCommFace& face : faces_) {
        if (face.s_rank != myrank_) continue;
        Require(Face(face.s_faceID, face.s_tilelocalID).Nnode == face.Nnode, kClassName,
                "a face and its neighbor face must have the same number of nodes");
    }
}

void MeshFieldCommBase::SetSendNodes(const std::vector<int>& reversed_nodes)
{
    send_node_ = utility::DualArray<int>(node_ofs_.back());
    for (int n = 0; n < LocalMeshNum(); ++n) {
        const auto VMapB = lcmeshes_[n]->VMapB();
        int* const node = send_node_.HostData() + node_ofs_[n];
        for (int f = 0; f < nfaces_comm_; ++f) {
            const LocalMeshCommFace& face = faces_[FaceIndex(f, n)];
            const int is = FaceBegin(f, n), ie = is + face.Nnode;
            Require(!face.reversed || reversed_nodes.size() == HaloNodeNum(n), kClassName,
                    "reversed_nodes must have the nodes sent by a local mesh");
            for (int j = is; j < ie; ++j) {
                const int src = face.reversed ? reversed_nodes[j] : j;
                Require(src >= is && src < ie, kClassName, "reversed_nodes must permute the nodes of each face");
                node[j] = VMapB2_.empty() ? VMapB(src) : VMapB2_[src];
            }
        }
    }
    send_node_.UpdateDevice();
}

void MeshFieldCommBase::SetBufferMaps()
{
    node_base_ = utility::DualArray<int>(node_ofs_.back());
    node_stride_ = utility::DualArray<int>(node_ofs_.back());
    for (int n = 0; n < LocalMeshNum(); ++n) {
        for (int f = 0; f < nfaces_comm_; ++f) {
            const int fi = FaceIndex(f, n), Nnode = faces_[fi].Nnode;
            int* const base = node_base_.HostData() + node_ofs_[n] + is_f_[fi];
            int* const stride = node_stride_.HostData() + node_ofs_[n] + is_f_[fi];
            for (int i = 0; i < Nnode; ++i) {
                base[i] = static_cast<int>(off_[fi]) + i;
                stride[i] = Nnode;
            }
        }
    }
    node_base_.UpdateDevice();
    node_stride_.UpdateDevice();
}

void MeshFieldCommBase::SetLocalCopyMaps()
{
    std::size_t ncopy = 0;
    for (const LocalMeshCommFace& face : faces_) {
        if (face.s_rank == myrank_) ncopy += face.Nnode * field_num_tot_;
    }
    local_dst_ = utility::DualArray<int>(ncopy);
    local_src_ = utility::DualArray<int>(ncopy);
    int* dst = local_dst_.HostData();
    int* src = local_src_.HostData();
    for (std::size_t fi = 0; fi < faces_.size(); ++fi) {
        const LocalMeshCommFace& face = faces_[fi];
        if (face.s_rank != myrank_) continue;
        const int neighbor = FaceIndex(face.s_faceID, face.s_tilelocalID), n = face.Nnode * field_num_tot_;
        std::iota(src, src + n, static_cast<int>(off_[fi]));
        std::iota(dst, dst + n, static_cast<int>(off_[neighbor]));
        src += n;
        dst += n;
    }
    local_dst_.UpdateDevice();
    local_src_.UpdateDevice();
}

void MeshFieldCommBase::CheckMaxTag() const
{
    int is_set = 0;
    int* tag_ub = nullptr;
    MPI_Comm_get_attr(MPI_COMM_WORLD, MPI_TAG_UB, &tag_ub, &is_set);
    const int max_tag = (is_set && tag_ub != nullptr) ? *tag_ub : 32767;
    Require(Tag(LocalMeshNum() - 1, nfaces_comm_ - 1) <= max_tag, kClassName, "the tags exceed MPI_TAG_UB");
}

MeshFieldCommBase::~MeshFieldCommBase()
{
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (finalized) return;
    if (pending_) WaitAll();
    if (use_pc_) {
        for (MPI_Request& r : requests_) {
            if (r != MPI_REQUEST_NULL) MPI_Request_free(&r);
        }
    }
    if (comm_ != MPI_COMM_NULL) MPI_Comm_free(&comm_);
}

const LocalMeshCommFace& MeshFieldCommBase::Face(int f, int n) const
{
    if (f < 0 || f >= nfaces_comm_ || n < 0 || n >= LocalMeshNum()) {
        throw std::out_of_range("MeshFieldComm::Face: f or n out of range");
    }
    return faces_[FaceIndex(f, n)];
}

void MeshFieldCommBase::SetHaloRotation(const std::vector<int>& faces, const std::vector<Real>& mat)
{
    const char* who = "MeshFieldComm::SetHaloRotation";
    rot_face_.assign(faces_.size(), -1);
    rot_node_ = utility::DualArray<int>(node_ofs_.back());
    std::fill_n(rot_node_.HostData(), node_ofs_.back(), -1);
    int inode = 0, prev = -1;
    for (const int fi : faces) {
        Require(fi > prev && fi < static_cast<int>(faces_.size()), who, "invalid face indices");
        prev = fi;
        rot_face_[fi] = inode;
        int* const node = rot_node_.HostData() + HaloNodeBegin(fi / nfaces_comm_) + is_f_[fi];
        for (int j = 0; j < faces_[fi].Nnode; ++j) node[j] = inode++;
    }
    Require(static_cast<int>(mat.size()) == 4 * inode, who, "mat must have 4 values per node of the faces");
    rot_mat_ = utility::DualArray<Real>(mat.size());
    std::copy(mat.begin(), mat.end(), rot_mat_.HostData());
    rot_mat_.UpdateDevice();
    rot_node_.UpdateDevice();
}

MeshFieldCommBase::SlotKind MeshFieldCommBase::Kind(int slot) const
{
    const int v = slot - sfield_num_, t = v - 2 * hvfield_num_;
    if (v < 0) return {0, slot, 0, 0};
    if (t < 0) return {1, slot - v % 2, v % 2, 0};
    return {2, slot - t % 4, t % 2, t % 4 / 2};
}

void MeshFieldCommBase::CheckOrder(bool pending_expected, const char* who) const
{
    if (pending_ == pending_expected) return;
    const char* what = pending_expected ? ": Exchange has not been called before Get"
                                        : ": Get has not been called after the previous Exchange";
    throw std::logic_error(std::string(who) + what);
}

void MeshFieldCommBase::CheckFields(const std::vector<const MeshFieldBase*>& fields, int varid_s, const char* who) const
{
    Require(varid_s >= 0 && varid_s + static_cast<int>(fields.size()) <= field_num_tot_, who,
            "the field slots [varid_s, varid_s + fields.size()) must be in [0, FieldNumTot)");
    for (const MeshFieldBase* fld : fields) {
        Require(fld != nullptr && fld->LocalMeshNum() == LocalMeshNum(), who, "a field is null or on another mesh");
        for (int n = 0; n < LocalMeshNum(); ++n) {
            const LocalMeshFieldBase& lf = fld->LocalField(n);
            Require(&lf.LcMeshBase() == lcmeshes_[n], who,
                    "the field " + fld->VarName() + " is on another mesh");
            Require(lf.DataType() == LocalMeshFieldType::kNodesVal, who,
                    "the field " + fld->VarName() + " is not of type kNodesVal");
        }
    }
}

void MeshFieldCommBase::Put(const std::vector<const MeshFieldBase*>& fields, int varid_s)
{
    CheckOrder(false, "MeshFieldComm::Put");
    CheckFields(fields, varid_s, "MeshFieldComm::Put");
    for (int n = 0; n < LocalMeshNum(); ++n) GatherFaces(fields, varid_s, n);
    utility::Fence();
}

template <typename Func>
void MeshFieldCommBase::ForEachRemoteFace(Func func)
{
    for (int n = 0; n < LocalMeshNum(); ++n) {
        for (int f = 0; f < nfaces_comm_; ++f) {
            const int fi = FaceIndex(f, n);
            const LocalMeshCommFace& face = faces_[fi];
            if (face.s_rank == myrank_) continue;
            const Message send{MPIBuf(send_buf_, fi), face.Nnode * field_num_tot_, face.s_rank,
                               Tag(face.s_tilelocalID, face.s_faceID)};
            const Message recv{MPIBuf(recv_buf_, fi), face.Nnode * field_num_tot_, face.s_rank, Tag(n, f)};
            func(send, recv);
        }
    }
}

void MeshFieldCommBase::StartRequests()
{
    if (use_pc_) {
        if (!requests_.empty()) MPI_Startall(static_cast<int>(requests_.size()), requests_.data());
        return;
    }
    requests_.clear();
    ForEachRemoteFace([this](const Message& s, const Message& r) {
        MPI_Request req_recv, req_send;
        MPI_Irecv(r.buf, r.count, MPI_DOUBLE, r.rank, r.tag, comm_, &req_recv);
        MPI_Isend(s.buf, s.count, MPI_DOUBLE, s.rank, s.tag, comm_, &req_send);
        requests_.push_back(req_recv);
        requests_.push_back(req_send);
    });
}

void MeshFieldCommBase::Exchange()
{
    CheckOrder(false, "MeshFieldComm::Exchange");
    if (StageOnHost()) send_buf_.UpdateHost();
    StartRequests();
    pending_ = true;
}

void MeshFieldCommBase::WaitAll()
{
    if (!requests_.empty()) {
        MPI_Waitall(static_cast<int>(requests_.size()), requests_.data(), MPI_STATUSES_IGNORE);
    }
}

void MeshFieldCommBase::Get(const std::vector<MeshFieldBase*>& fields, int varid_s)
{
    CheckOrder(true, "MeshFieldComm::Get");
    const std::vector<const MeshFieldBase*> cfields(fields.begin(), fields.end());
    CheckFields(cfields, varid_s, "MeshFieldComm::Get");
    WaitAll();
    pending_ = false;
    // The whole receive buffer is copied, so the faces on the same process are copied after it.
    if (StageOnHost()) recv_buf_.UpdateDevice();
    CopyLocalFaces();
    for (int n = 0; n < LocalMeshNum(); ++n) ScatterFaces(fields, varid_s, n);
    utility::Fence();
}

#ifndef _OPENACC
// ---------------------------------------------------------------------------
// Host: face by face and field by field, as the CPU version of Fortran. The buffer of a field on
// a face is contiguous, so the loops over its nodes can be vectorized.
// ---------------------------------------------------------------------------

void MeshFieldCommBase::GatherFaces(const std::vector<const MeshFieldBase*>& fields, int varid_s, int n)
{
    const int* const node = send_node_.HostData() + node_ofs_[n];
    Real* const send = send_buf_.HostData();
    const int nfield = static_cast<int>(fields.size()), nface = nfaces_comm_;
    FELIB_OMP(omp parallel for collapse(2) schedule(static) if (nface * nfield > 1))
    for (int f = 0; f < nface; ++f) {
        for (int i = 0; i < nfield; ++i) {
            const int fi = FaceIndex(f, n), Nnode = faces_[fi].Nnode;
            const Real* __restrict const var = fields[i]->LocalField(n).DeviceData().val.data();
            const int* __restrict const vmapB = node + is_f_[fi];
            Real* __restrict const buf = send + off_[fi] + (varid_s + i) * Nnode;
            for (int j = 0; j < Nnode; ++j) buf[j] = var[vmapB[j]];
        }
    }
}

//! Nothing to do: ScatterFaces reads the faces on the same process from the send buffer.
void MeshFieldCommBase::CopyLocalFaces() {}

void MeshFieldCommBase::ScatterFaces(const std::vector<MeshFieldBase*>& fields, int varid_s, int n)
{
    const int halo_begin = HaloBegin(n);
    const Real* const send = send_buf_.HostData();
    const Real* const recv = recv_buf_.HostData();
    const int nfield = static_cast<int>(fields.size()), nface = nfaces_comm_;
    FELIB_OMP(omp parallel for collapse(2) schedule(static) if (nface * nfield > 1))
    for (int f = 0; f < nface; ++f) {
        for (int i = 0; i < nfield; ++i) {
            const int fi = FaceIndex(f, n);
            const LocalMeshCommFace& face = faces_[fi];
            const std::size_t Nnode = face.Nnode;
            const Real* const buf = (face.s_rank == myrank_)
                                        ? send + off_[FaceIndex(face.s_faceID, face.s_tilelocalID)]
                                        : recv + off_[fi];
            Real* __restrict const var = fields[i]->LocalField(n).DeviceData().val.data() + halo_begin + is_f_[fi];
            const SlotKind kind = Kind(varid_s + i);
            if (kind.rank == 0 || rot_face_.empty() || rot_face_[fi] < 0) {
                // A loop, not std::copy_n: memmove made Put + Get 9 % slower for 26 fields (p = 3)
                const Real* __restrict const src = buf + (varid_s + i) * Nnode;
                for (std::size_t j = 0; j < Nnode; ++j) var[j] = src[j];
            } else {
                RotateFace(kind, rot_mat_.HostData() + 4 * rot_face_[fi], buf + kind.first * Nnode, Nnode, var);
            }
        }
    }
}

void MeshFieldCommBase::RotateFace(const SlotKind& kind, const Real* __restrict R, const Real* __restrict buf,
                                   std::size_t Nnode, Real* __restrict var)
{
    const int a = kind.a, b = kind.b;
    if (kind.rank == 1) {
        for (std::size_t j = 0; j < Nnode; ++j) var[j] = R[4 * j + a] * buf[j] + R[4 * j + a + 2] * buf[j + Nnode];
    } else {
        for (std::size_t j = 0; j < Nnode; ++j) var[j] = RotateTensor(R + 4 * j, buf + j, Nnode, a, b);
    }
}

#else
// ---------------------------------------------------------------------------
// Device: one kernel over the nodes of all the faces, for up to kMaxFusedFields fields
// ---------------------------------------------------------------------------

void MeshFieldCommBase::GatherFaces(const std::vector<const MeshFieldBase*>& fields, int varid_s, int n)
{
    if (HaloNodeNum(n) == 0) return;
    const int* const node = send_node_.DeviceData() + node_ofs_[n];
    const int* const base = node_base_.DeviceData() + node_ofs_[n];
    const int* const stride = node_stride_.DeviceData() + node_ofs_[n];
    Real* const send = send_buf_.DeviceData();
    const int nfield = static_cast<int>(fields.size());
    for (int i0 = 0; i0 < nfield; i0 += kMaxFusedFields) {
        const int nf = std::min(kMaxFusedFields, nfield - i0);
        FieldPtrs<const Real> var{};
        for (int i = 0; i < nf; ++i) var.p[i] = fields[i0 + i]->LocalField(n).DeviceData().val.data();
        const int v0 = varid_s + i0;
        utility::ParallelFor(HaloNodeNum(n), [=](std::size_t j) {
            const int b = base[j], st = stride[j], src = node[j];
            for (int i = 0; i < nf; ++i) send[b + (v0 + i) * st] = var.p[i][src];
        });
    }
}

void MeshFieldCommBase::CopyLocalFaces()
{
    if (local_dst_.size() == 0) return;
    const Real* const send = send_buf_.DeviceData();
    Real* const recv = recv_buf_.DeviceData();
    const int* const dst = local_dst_.DeviceData();
    const int* const src = local_src_.DeviceData();
    utility::ParallelFor(local_dst_.size(), [=](std::size_t k) { recv[dst[k]] = send[src[k]]; });
}

void MeshFieldCommBase::ScatterFaces(const std::vector<MeshFieldBase*>& fields, int varid_s, int n)
{
    if (HaloNodeNum(n) == 0) return;
    const int* const base = node_base_.DeviceData() + node_ofs_[n];
    const int* const stride = node_stride_.DeviceData() + node_ofs_[n];
    const Real* const recv = recv_buf_.DeviceData();
    const int nfield = static_cast<int>(fields.size());
    for (int i0 = 0; i0 < nfield; i0 += kMaxFusedFields) {
        const int nf = std::min(kMaxFusedFields, nfield - i0);
        FieldPtrs<Real> var{};
        for (int i = 0; i < nf; ++i) var.p[i] = fields[i0 + i]->LocalField(n).DeviceData().val.data() + HaloBegin(n);
        const int v0 = varid_s + i0;
        const bool has_rotation = !rot_face_.empty() && v0 + nf > sfield_num_;
        if (!has_rotation) {
            utility::ParallelFor(HaloNodeNum(n), [=](std::size_t j) {
                const int b = base[j], st = stride[j];
                for (int i = 0; i < nf; ++i) var.p[i][j] = recv[b + (v0 + i) * st];
            });
            continue;
        }
        SlotKinds<SlotKind> kinds{};
        for (int i = 0; i < nf; ++i) kinds.k[i] = Kind(v0 + i);
        const Real* const rot_mat = rot_mat_.DeviceData();
        const int* const rot_node = rot_node_.DeviceData() + node_ofs_[n];
        utility::ParallelFor(HaloNodeNum(n), [=](std::size_t j) {
            const int b = base[j], st = stride[j];
            for (int i = 0; i < nf; ++i) {
                const SlotKind kind = kinds.k[i];
                if (kind.rank == 0 || rot_node[j] < 0) {
                    var.p[i][j] = recv[b + (v0 + i) * st];
                    continue;
                }
                const Real* const R = rot_mat + 4 * rot_node[j];
                const Real* const src = recv + b + kind.first * st;
                var.p[i][j] = kind.rank == 1 ? R[kind.a] * src[0] + R[kind.a + 2] * src[st]
                                             : RotateTensor(R, src, st, kind.a, kind.b);
            }
        });
    }
}
#endif

void MeshFieldCommBase::ExchangeWithCovariantVec(const std::vector<MeshFieldBase*>& scalars, MeshFieldBase& u1,
                                                 MeshFieldBase& u2)
{
    std::vector<MeshFieldBase*> f = scalars;
    f.push_back(&u1);
    f.push_back(&u2);
    Put({f.begin(), f.end()}, 0);
    Exchange();
    Get(f, 0);
}

void MeshFieldCommBase::PreparePC()
{
    if (use_pc_) throw std::logic_error("MeshFieldComm::PreparePC: already prepared");
    CheckOrder(false, "MeshFieldComm::PreparePC");
    requests_.clear();
    // The receives first, then the sends (as in Fortran).
    MPI_Request req;
    ForEachRemoteFace([&](const Message&, const Message& r) {
        MPI_Recv_init(r.buf, r.count, MPI_DOUBLE, r.rank, r.tag, comm_, &req);
        requests_.push_back(req);
    });
    ForEachRemoteFace([&](const Message& s, const Message&) {
        MPI_Send_init(s.buf, s.count, MPI_DOUBLE, s.rank, s.tag, comm_, &req);
        requests_.push_back(req);
    });
    use_pc_ = true;
}

void MeshFieldCommBase::SetGPUAwareMPI(bool on)
{
    if (use_pc_) throw std::logic_error("MeshFieldComm::SetGPUAwareMPI: after PreparePC");
    CheckOrder(false, "MeshFieldComm::SetGPUAwareMPI");
    gpu_aware_ = on;
}

}  // namespace data
}  // namespace FElib
