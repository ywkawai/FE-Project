#include "scale_meshfieldcomm_base.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include "utility/omp_pragma.hpp"
#include "utility/parallel_for.hpp"

namespace FElib {
namespace data {

namespace {

//! Maximum number of fields packed or unpacked by one kernel in Put/Get: the
//! launches, not the memory traffic, bound the time on a GPU for small meshes.
constexpr std::size_t kMaxFusedFields = 16;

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

//! Component (a, b) of the tensor R T R^T, for the matrix R(i, j) = r[i + 2*j] and T(i, j) = t[(i + 2*j) * st].
inline Real RotateTensor(const Real* r, const Real* t, std::size_t st, int a, int b)
{
    return r[a] * (r[b] * t[0] + r[b + 2] * t[2 * st]) + r[a + 2] * (r[b] * t[st] + r[b + 2] * t[3 * st]);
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
    const char* who = "MeshFieldComm";
    Require(sfield_num >= 0 && hvfield_num >= 0 && htensorfield_num >= 0, who, "the numbers of fields must be >= 0");
    Require(field_num_tot_ > 0, who, "there must be at least one field");
    Require(nfaces_comm >= 1 && nfaces_comm <= mesh.NsideTile(), who, "nfaces_comm must be in [1, NsideTile]");
    const int nlocal = mesh.LocalMeshNum();
    Require(static_cast<int>(lcmeshes_.size()) == nlocal, who, "one local mesh per local mesh of the mesh");
    Require(Nnode_face.size() == static_cast<std::size_t>(nfaces_comm) * static_cast<std::size_t>(nlocal), who,
            "Nnode_face must be (nfaces_comm, LocalMeshNum)");

    int size = 0, rank = 0;
    MPI_Comm_size(comm, &size);
    MPI_Comm_rank(comm, &rank);
    Require(size == mesh.PrcNum() && rank == mesh.PrcMyrank(), who,
            "the size and rank of the communicator must equal PrcNum() and PrcMyrank() of the mesh");
    myrank_ = rank;

    // Faces: destinations from the tile maps, and the first node of each face.
    const auto tmap = mesh.TileID_globalMap(), fmap = mesh.TileFaceID_globalMap(), pmap = mesh.TilePanelID_globalMap();
    const auto rev = mesh.TileFaceReversed_globalMap();
    const auto rmap = mesh.PRCrank_globalMap(), lmap = mesh.TileID_global2localMap();
    faces_.resize(Nnode_face.size());
    is_f_.resize(Nnode_face.size());
    off_.resize(Nnode_face.size());
    node_ofs_.assign(static_cast<std::size_t>(nlocal) + 1, 0);
    std::size_t buf_total = 0;
    for (int n = 0; n < nlocal; ++n) {
        const mesh::LocalMeshBase& lc = *lcmeshes_[static_cast<std::size_t>(n)];
        Require(lc.LcdomID() == n, who, "lcmeshes must be the local meshes of the mesh, in order");
        const std::size_t tile = static_cast<std::size_t>(lc.TileID());
        int is = 0;
        for (int f = 0; f < nfaces_comm; ++f) {
            const std::size_t i = FaceIndex(f, n), ff = static_cast<std::size_t>(f);
            LocalMeshCommFace& face = faces_[i];
            face.Nnode = Nnode_face[i];
            Require(face.Nnode >= 0, who, "Nnode_face must be >= 0");
            face.faceID = f;
            face.s_tileID = tmap(ff, tile);
            face.s_faceID = fmap(ff, tile);
            face.s_panelID = pmap(ff, tile);
            face.reversed = rev(ff, tile) != 0;
            const std::size_t s_tile = static_cast<std::size_t>(face.s_tileID);
            face.s_rank = rmap(s_tile);
            face.s_tilelocalID = lmap(s_tile);
            is_f_[i] = is;
            is += face.Nnode;
            off_[i] = buf_total;
            buf_total += static_cast<std::size_t>(face.Nnode) * static_cast<std::size_t>(field_num_tot_);
            if (face.s_rank != myrank_) has_remote_ = true;
        }
        node_ofs_[static_cast<std::size_t>(n) + 1] = node_ofs_[static_cast<std::size_t>(n)] + static_cast<std::size_t>(is);
        Require(is <= bufsize_per_field, who, "the faces have more nodes than bufsize_per_field");
        const std::size_t nvmap = VMapB2_.empty() ? lc.VMapB().extent(0) : VMapB2_.size();
        Require(static_cast<std::size_t>(is) <= nvmap, who, "the faces have more nodes than VMapB");
        const std::size_t np = static_cast<std::size_t>(lc.RefElem().Np());
        Require(static_cast<std::size_t>(is) <= np * static_cast<std::size_t>(lc.NeA() - lc.Ne()), who,
                "the halo of the local mesh is too small for the received nodes");
    }
    // A face received across (n, f) is sent by its neighbor with the tag of (n, f): the
    // destination of the destination must be the face itself.
    for (int n = 0; n < nlocal; ++n) {
        for (int f = 0; f < nfaces_comm; ++f) {
            const LocalMeshCommFace& face = faces_[FaceIndex(f, n)];
            if (face.s_rank != myrank_) continue;
            const LocalMeshCommFace& back = Face(face.s_faceID, face.s_tilelocalID);
            Require(back.Nnode == face.Nnode, who, "a face and its neighbor face must have the same number of nodes");
        }
    }

    Require(buf_total <= static_cast<std::size_t>(std::numeric_limits<int>::max()), who,
            "the buffers are too large for int indices");

    // The nodes to send.
    send_node_ = utility::DualArray<int>(node_ofs_.back());
    for (int n = 0; n < nlocal; ++n) {
        const auto vmapB = lcmeshes_[static_cast<std::size_t>(n)]->VMapB();
        int* const node = send_node_.HostData() + node_ofs_[static_cast<std::size_t>(n)];
        for (int f = 0; f < nfaces_comm; ++f) {
            const LocalMeshCommFace& face = faces_[FaceIndex(f, n)];
            const int is = is_f_[FaceIndex(f, n)];
            Require(!face.reversed || reversed_nodes.size() == HaloNodeNum(n), who,
                    "reversed_nodes must have the nodes sent by a local mesh");
            for (int j = is; j < is + face.Nnode; ++j) {
                const int src = face.reversed ? reversed_nodes[static_cast<std::size_t>(j)] : j;
                Require(src >= is && src < is + face.Nnode, who, "reversed_nodes must permute the nodes of each face");
                node[j] = VMapB2_.empty() ? vmapB(static_cast<std::size_t>(src)) : VMapB2_[static_cast<std::size_t>(src)];
            }
        }
    }
    send_node_.UpdateDevice();

    // Buffers and the maps of the kernels.
    send_buf_ = utility::DualArray<Real>(buf_total);
    recv_buf_ = utility::DualArray<Real>(buf_total);
    node_base_ = utility::DualArray<int>(node_ofs_.back());
    node_stride_ = utility::DualArray<int>(node_ofs_.back());
    std::size_t nlocal_copy = 0;
    for (int n = 0; n < nlocal; ++n) {
        for (int f = 0; f < nfaces_comm; ++f) {
            const std::size_t fi = FaceIndex(f, n);
            const int nn = faces_[fi].Nnode;
            for (int i = 0; i < nn; ++i) {
                const std::size_t j = node_ofs_[static_cast<std::size_t>(n)] + static_cast<std::size_t>(is_f_[fi] + i);
                node_base_.HostData()[j] = static_cast<int>(off_[fi]) + i;
                node_stride_.HostData()[j] = nn;
            }
            if (faces_[fi].s_rank == myrank_) nlocal_copy += static_cast<std::size_t>(nn) * static_cast<std::size_t>(field_num_tot_);
        }
    }
    local_dst_ = utility::DualArray<int>(nlocal_copy);
    local_src_ = utility::DualArray<int>(nlocal_copy);
    std::size_t k = 0;
    for (int n = 0; n < nlocal; ++n) {
        for (int f = 0; f < nfaces_comm; ++f) {
            const std::size_t fi = FaceIndex(f, n);
            const LocalMeshCommFace& face = faces_[fi];
            if (face.s_rank != myrank_) continue;
            const std::size_t di = FaceIndex(face.s_faceID, face.s_tilelocalID);
            const std::size_t nbuf = static_cast<std::size_t>(face.Nnode) * static_cast<std::size_t>(field_num_tot_);
            for (std::size_t m = 0; m < nbuf; ++m, ++k) {
                local_src_.HostData()[k] = static_cast<int>(off_[fi] + m);
                local_dst_.HostData()[k] = static_cast<int>(off_[di] + m);
            }
        }
    }
    node_base_.UpdateDevice();
    node_stride_.UpdateDevice();
    local_dst_.UpdateDevice();
    local_src_.UpdateDevice();

    int tag_ub_flag = 0;
    int* tag_ub = nullptr;
    MPI_Comm_get_attr(MPI_COMM_WORLD, MPI_TAG_UB, &tag_ub, &tag_ub_flag);
    const int ub = (tag_ub_flag && tag_ub != nullptr) ? *tag_ub : 32767;
    Require(Tag(nlocal - 1, nfaces_comm - 1) <= ub, who, "the tags exceed MPI_TAG_UB");

    MPI_Comm_dup(comm, &comm_);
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
    int r = 0, prev = -1;
    for (const int fi : faces) {
        Require(fi > prev && static_cast<std::size_t>(fi) < faces_.size(), who, "invalid face indices");
        prev = fi;
        const std::size_t i = static_cast<std::size_t>(fi);
        int* const node = rot_node_.HostData() + HaloNodeBegin(fi / nfaces_comm_) + is_f_[i];
        rot_face_[i] = r;
        for (int j = 0; j < faces_[i].Nnode; ++j) node[j] = r++;
    }
    Require(mat.size() == 4 * static_cast<std::size_t>(r), who, "mat must have 4 values per node of the faces");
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
    throw std::logic_error(std::string(who) + (pending_expected ? ": Exchange has not been called before Get"
                                                                 : ": Get has not been called after the previous Exchange"));
}

void MeshFieldCommBase::CheckFields(const std::vector<const MeshFieldBase*>& fields, int varid_s, const char* who) const
{
    Require(varid_s >= 0 && varid_s + static_cast<int>(fields.size()) <= field_num_tot_, who,
            "the field slots [varid_s, varid_s + fields.size()) must be in [0, FieldNumTot)");
    for (const MeshFieldBase* fld : fields) {
        Require(fld != nullptr && fld->LocalMeshNum() == LocalMeshNum(), who, "a field is null or on another mesh");
        for (int n = 0; n < LocalMeshNum(); ++n) {
            const LocalMeshFieldBase& lf = fld->LocalField(n);
            Require(&lf.LcMeshBase() == lcmeshes_[static_cast<std::size_t>(n)], who,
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
    Real* const send = send_buf_.DeviceData();
#ifndef _OPENACC
    // Host: face by face and field by field, as the CPU version of Fortran
    // (put_facebuf): the buffer of a field on a face is contiguous, so the
    // loop over its nodes is a vectorizable gather.
    for (int n = 0; n < LocalMeshNum(); ++n) {
        const std::size_t nn = static_cast<std::size_t>(n);
        const int* const node = send_node_.HostData() + node_ofs_[nn];
        const int nf = static_cast<int>(fields.size());
        const int nfc = nfaces_comm_;
        FELIB_OMP(omp parallel for collapse(2) schedule(static) if (nfc * nf > 1))
        for (int f = 0; f < nfc; ++f) {
            for (int m = 0; m < nf; ++m) {
                const std::size_t fi = FaceIndex(f, n);
                const int nnode = faces_[fi].Nnode;
                const Real* __restrict const val = fields[static_cast<std::size_t>(m)]->LocalField(n).DeviceData().val.data();
                const int* __restrict const vm = node + is_f_[fi];
                Real* __restrict const buf = send + off_[fi] + static_cast<std::size_t>(varid_s + m) * static_cast<std::size_t>(nnode);
                for (int i = 0; i < nnode; ++i) buf[i] = val[vm[i]];
            }
        }
    }
#else
    for (int n = 0; n < LocalMeshNum(); ++n) {
        const std::size_t nn = static_cast<std::size_t>(n);
        const std::size_t nall = node_ofs_[nn + 1] - node_ofs_[nn];
        if (nall == 0) continue;
        const int* const node = send_node_.DeviceData() + node_ofs_[nn];
        const int* const base = node_base_.DeviceData() + node_ofs_[nn];
        const int* const stride = node_stride_.DeviceData() + node_ofs_[nn];
        for (std::size_t i0 = 0; i0 < fields.size(); i0 += kMaxFusedFields) {
            const int nf = static_cast<int>(std::min(kMaxFusedFields, fields.size() - i0));
            FieldPtrs<const Real> val{};
            for (int m = 0; m < nf; ++m) val.p[m] = fields[i0 + m]->LocalField(n).DeviceData().val.data();
            const int v0 = varid_s + static_cast<int>(i0);
            utility::ParallelFor(nall, [=](std::size_t j) {
                const int b = base[j], st = stride[j], src = node[j];
                for (int m = 0; m < nf; ++m) send[b + (v0 + m) * st] = val.p[m][src];
            });
        }
    }
#endif
    utility::Fence();
}

void MeshFieldCommBase::StartRequests()
{
    if (use_pc_) {
        if (!requests_.empty()) MPI_Startall(static_cast<int>(requests_.size()), requests_.data());
        return;
    }
    requests_.clear();
    for (int n = 0; n < LocalMeshNum(); ++n) {
        for (int f = 0; f < nfaces_comm_; ++f) {
            const std::size_t fi = FaceIndex(f, n);
            const LocalMeshCommFace& face = faces_[fi];
            if (face.s_rank == myrank_) continue;
            const int count = face.Nnode * field_num_tot_;
            MPI_Request rr, rs;
            MPI_Irecv(MPIBuf(recv_buf_, fi), count, MPI_DOUBLE, face.s_rank, Tag(n, f), comm_, &rr);
            MPI_Isend(MPIBuf(send_buf_, fi), count, MPI_DOUBLE, face.s_rank,
                      Tag(face.s_tilelocalID, face.s_faceID), comm_, &rs);
            requests_.push_back(rr);
            requests_.push_back(rs);
        }
    }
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

    const Real* const send = send_buf_.DeviceData();
    Real* const recv = recv_buf_.DeviceData();
#ifndef _OPENACC
    // Host: face by face and field by field, contiguous copies (Fortran
    // get_facebuf). A face whose neighbor is on this process is read from the
    // send buffer of the neighbor face (the face across it), without the copy
    // into the receive buffer.
    for (int n = 0; n < LocalMeshNum(); ++n) {
        const mesh::LocalMeshBase& lc = *lcmeshes_[static_cast<std::size_t>(n)];
        const std::size_t halo0 = static_cast<std::size_t>(lc.RefElem().Np()) * static_cast<std::size_t>(lc.Ne());
        const int nf = static_cast<int>(fields.size());
        const int nfc = nfaces_comm_;
        FELIB_OMP(omp parallel for collapse(2) schedule(static) if (nfc * nf > 1))
        for (int f = 0; f < nfc; ++f) {
            for (int m = 0; m < nf; ++m) {
                const std::size_t fi = FaceIndex(f, n);
                const LocalMeshCommFace& face = faces_[fi];
                const std::size_t nnode = static_cast<std::size_t>(face.Nnode);
                const Real* const buf = (face.s_rank == myrank_)
                                            ? send + off_[FaceIndex(face.s_faceID, face.s_tilelocalID)]
                                            : recv + off_[fi];
                Real* __restrict const val =
                    fields[static_cast<std::size_t>(m)]->LocalField(n).DeviceData().val.data() + halo0 + is_f_[fi];
                const SlotKind kind = Kind(varid_s + m);
                if (kind.rank == 0 || rot_face_.empty() || rot_face_[fi] < 0) {
                    const Real* __restrict const src = buf + static_cast<std::size_t>(varid_s + m) * nnode;
                    for (std::size_t i = 0; i < nnode; ++i) val[i] = src[i];
                    continue;
                }
                const Real* __restrict const src = buf + static_cast<std::size_t>(kind.first) * nnode;
                const Real* __restrict const r = rot_mat_.HostData() + 4 * static_cast<std::size_t>(rot_face_[fi]);
                const int a = kind.a, b = kind.b;
                if (kind.rank == 1) {
                    for (std::size_t i = 0; i < nnode; ++i) {
                        val[i] = r[4 * i + a] * src[i] + r[4 * i + a + 2] * src[i + nnode];
                    }
                } else {
                    for (std::size_t i = 0; i < nnode; ++i) val[i] = RotateTensor(r + 4 * i, src + i, nnode, a, b);
                }
            }
        }
    }
#else
    if (local_dst_.size() > 0) {
        const int* const dst = local_dst_.DeviceData();
        const int* const src = local_src_.DeviceData();
        utility::ParallelFor(local_dst_.size(), [=](std::size_t k) { recv[dst[k]] = send[src[k]]; });
    }
    for (int n = 0; n < LocalMeshNum(); ++n) {
        const std::size_t nn = static_cast<std::size_t>(n);
        const std::size_t nall = node_ofs_[nn + 1] - node_ofs_[nn];
        if (nall == 0) continue;
        const mesh::LocalMeshBase& lc = *lcmeshes_[nn];
        const std::size_t halo0 = static_cast<std::size_t>(lc.RefElem().Np()) * static_cast<std::size_t>(lc.Ne());
        const int* const base = node_base_.DeviceData() + node_ofs_[nn];
        const int* const stride = node_stride_.DeviceData() + node_ofs_[nn];
        for (std::size_t i0 = 0; i0 < fields.size(); i0 += kMaxFusedFields) {
            const int nf = static_cast<int>(std::min(kMaxFusedFields, fields.size() - i0));
            FieldPtrs<Real> val{};
            for (int m = 0; m < nf; ++m) val.p[m] = fields[i0 + m]->LocalField(n).DeviceData().val.data() + halo0;
            const int v0 = varid_s + static_cast<int>(i0);
            if (!rot_face_.empty() && v0 + nf > sfield_num_) {
                SlotKinds<SlotKind> kind{};
                for (int m = 0; m < nf; ++m) kind.k[m] = Kind(v0 + m);
                const Real* const mat = rot_mat_.DeviceData();
                const int* const rot = rot_node_.DeviceData() + node_ofs_[nn];
                utility::ParallelFor(nall, [=](std::size_t j) {
                    const int b = base[j], st = stride[j];
                    for (int m = 0; m < nf; ++m) {
                        const SlotKind q = kind.k[m];
                        if (q.rank == 0 || rot[j] < 0) {
                            val.p[m][j] = recv[b + (v0 + m) * st];
                            continue;
                        }
                        const Real* const r = mat + 4 * static_cast<std::size_t>(rot[j]);
                        const Real* const src = recv + b + q.first * st;
                        val.p[m][j] = q.rank == 1 ? r[q.a] * src[0] + r[q.a + 2] * src[st]
                                                  : RotateTensor(r, src, static_cast<std::size_t>(st), q.a, q.b);
                    }
                });
                continue;
            }
            utility::ParallelFor(nall, [=](std::size_t j) {
                const int b = base[j], st = stride[j];
                for (int m = 0; m < nf; ++m) val.p[m][j] = recv[b + (v0 + m) * st];
            });
        }
    }
#endif
    utility::Fence();
}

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
    for (int pass = 0; pass < 2; ++pass) {
        for (int n = 0; n < LocalMeshNum(); ++n) {
            for (int f = 0; f < nfaces_comm_; ++f) {
                const std::size_t fi = FaceIndex(f, n);
                const LocalMeshCommFace& face = faces_[fi];
                if (face.s_rank == myrank_) continue;
                const int count = face.Nnode * field_num_tot_;
                MPI_Request r;
                if (pass == 0) {
                    MPI_Recv_init(MPIBuf(recv_buf_, fi), count, MPI_DOUBLE, face.s_rank, Tag(n, f), comm_, &r);
                } else {
                    MPI_Send_init(MPIBuf(send_buf_, fi), count, MPI_DOUBLE, face.s_rank,
                                  Tag(face.s_tilelocalID, face.s_faceID), comm_, &r);
                }
                requests_.push_back(r);
            }
        }
    }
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
