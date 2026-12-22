/*
 * Comparison of the history files written by the C++ layer
 * (FElib/src_cpp/file/scale_file_history_meshfield) with those written by
 * scale_file_history_meshfield of FElib Fortran (compare_file_history_f.F90).
 *
 * The program is run three times (see the Makefile):
 *   compare_file_history cpp test_cpp.conf   C++ layer   -> history_cpp.pe*.nc
 *   compare_file_history f   test_f.conf     Fortran     -> history_f.pe*.nc
 *   compare_file_history cmp NPROCS          compare the files of each process
 * The first two runs build a 1D mesh (MeshLineDom1D, NeG = 8, p = 3, one local
 * mesh; one process, see the Makefile), drive the time manager of the C binding as
 * sample/advect1d does, and put two fields at every step: q (dimension type X,
 * REAL8) and qx (dimension type XT, REAL4). The
 * values are computed in C++ and given to both versions.
 * The comparison requires the same dimensions, variables, attributes (except
 * those with the creation time and the names of the files) and values, bit
 * for bit.
 */

#include <netcdf.h>

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <cstring>
#include <memory>
#include <iostream>
#include <string>
#include <vector>

#include "common/scale_cbind_scalelib.hpp"
#include "cpp_test_harness.hpp"
#include "data/scale_meshfield_base.hpp"
#include "element/scale_element_line.hpp"
#include "file/scale_file_history_meshfield.hpp"
#include "mesh/scale_mesh_linedom1d.hpp"

extern "C" {
void felib_cmp_hist_f_init(int NeG, int PolyOrder);
void felib_cmp_hist_f_put(int ifield, const double* vals, int n);
void felib_cmp_hist_f_final();
}

using namespace FElib;
using namespace FElib::test;

namespace {

constexpr int kNeG = 8;
constexpr int kPolyOrder = 3;

//! Values of q and qx on the local mesh at time t (Np, Ne).
void SetValues(const mesh::LocalMesh1D& lc, double t, int rank, std::vector<double>& q, std::vector<double>& qx)
{
    const auto pos = lc.pos_en();
    const std::size_t np = static_cast<std::size_t>(lc.RefElem().Np());
    const std::size_t ne = static_cast<std::size_t>(lc.Ne());
    q.assign(np * ne, 0.0);
    qx.assign(np * ne, 0.0);
    const double pi = std::acos(-1.0);
    for (std::size_t ke = 0; ke < ne; ++ke) {
        for (std::size_t p = 0; p < np; ++p) {
            const double x = pos(p, ke, 0);
            q[p + ke * np] = std::sin(2.0 * pi * (x - t)) + 0.1 * rank;
            qx[p + ke * np] = x + t;
        }
    }
}

int Write(bool cpp, const std::string& conf)
{
    const std::string app = "compare_file_history";  // H_SOURCE (the attribute "source"): the same in both
    const common::ProcContext proc = common::ScaleSetup(app, conf);
    common::ConstSyncFromFortran();
    const int ret = common::RunScaleMain(app, [&] {
        common::CalendarSetup();
        common::TimeManagerInit();

        const element::LineElement elem(kPolyOrder, false);
        const mesh::MeshLineDom1D mesh(kNeG, 0.0, 1.0, elem, 1, proc.nprocs, proc.myrank);
        const mesh::LocalMesh1D& lc = mesh.LocalMesh(0);
        data::MeshField1D q("q", "1", mesh);
        data::MeshField1D qx("qx", "m", mesh);

        std::unique_ptr<file::FileHistoryMeshField> hist;  // the C++ version only
        int id_q = -1, id_qx = -1;
        if (cpp) {
            hist = std::make_unique<file::FileHistoryMeshField>(mesh);
            id_q = file::FileHistoryMeshField::Reg(q.VarName(), "q", q.Unit(), "X");
            id_qx = file::FileHistoryMeshField::Reg(qx.VarName(), "qx", qx.Unit(), "XT");
        } else {
            felib_cmp_hist_f_init(kNeG, kPolyOrder);
        }

        std::vector<double> vq, vqx;
        const auto put_write = [&](bool write) {
            SetValues(lc, common::TimeManagerState().nowsec, proc.myrank, vq, vqx);
            if (cpp) {
                for (auto* f : {&q, &qx}) {
                    const std::vector<double>& v = (f == &q) ? vq : vqx;
                    auto val = f->Local(0).val();
                    for (int ke = 0; ke < lc.Ne(); ++ke) {
                        for (int p = 0; p < elem.Np(); ++p) val(p, ke) = v[p + ke * elem.Np()];
                    }
                    f->UpdateDevice();
                }
                hist->Put(id_q, q);
                hist->Put(id_qx, qx);
            } else {
                felib_cmp_hist_f_put(1, vq.data(), static_cast<int>(vq.size()));
                felib_cmp_hist_f_put(2, vqx.data(), static_cast<int>(vqx.size()));
            }
            if (write) file::FileHistoryMeshField::Write();
        };

        // the time loop of sample/advect1d
        while (true) {
            common::TimeManagerCheckState();
            if (common::TimeManagerState().doresume) put_write(true);
            common::TimeManagerAdvance();
            file::FileHistoryMeshField::SetNowDate();
            put_write(true);
            if (common::TimeManagerState().doend) break;
        }

        if (cpp) {
            file::FileHistoryMeshField::Finalize();
        } else {
            felib_cmp_hist_f_final();
        }
        common::TimeManagerFinal();
        return 0;
    });
    common::ScaleFinalize();
    return ret;
}

// ---- comparison of the netCDF files -------------------------------------------

#define NC_CHECK(call)                                                                             \
    do {                                                                                           \
        const int st_ = (call);                                                                    \
        if (st_ != NC_NOERR) throw std::runtime_error(std::string(#call) + ": " + nc_strerror(st_)); \
    } while (0)

//! Attributes whose values depend on the run (not compared).
bool SkipAttribute(const std::string& name) { return name == "created_date" || name == "rankid"; }

std::vector<char> AttBytes(int nc, int varid, const char* name, nc_type& type, std::size_t& len)
{
    NC_CHECK(nc_inq_att(nc, varid, name, &type, &len));
    std::size_t tsize = 0;
    NC_CHECK(nc_inq_type(nc, type, nullptr, &tsize));
    std::vector<char> buf(len * tsize + 1, 0);
    NC_CHECK(nc_get_att(nc, varid, name, buf.data()));
    return buf;
}

void CompareAttributes(int nc1, int nc2, int varid1, int varid2, const std::string& where, int& ndiff)
{
    int na1 = 0, na2 = 0;
    NC_CHECK(nc_inq_varnatts(nc1, varid1, &na1));
    NC_CHECK(nc_inq_varnatts(nc2, varid2, &na2));
    if (na1 != na2) {
        std::cerr << "    " << where << ": number of attributes " << na1 << " / " << na2 << "\n";
        ++ndiff;
    }
    for (int a = 0; a < na1; ++a) {
        char name[NC_MAX_NAME + 1];
        NC_CHECK(nc_inq_attname(nc1, varid1, a, name));
        if (SkipAttribute(name)) continue;
        nc_type t1, t2;
        std::size_t l1 = 0, l2 = 0;
        const std::vector<char> b1 = AttBytes(nc1, varid1, name, t1, l1);
        if (nc_inq_att(nc2, varid2, name, &t2, &l2) != NC_NOERR) {
            std::cerr << "    " << where << ": attribute " << name << " is missing\n";
            ++ndiff;
            continue;
        }
        const std::vector<char> b2 = AttBytes(nc2, varid2, name, t2, l2);
        if (t1 != t2 || l1 != l2 || b1 != b2) {
            std::cerr << "    " << where << ": attribute " << name << " differs";
            if (t1 == NC_CHAR) std::cerr << " ('" << b1.data() << "' / '" << b2.data() << "')";
            std::cerr << "\n";
            ++ndiff;
        }
    }
}

void CompareFiles(const std::string& f1, const std::string& f2)
{
    int nc1 = -1, nc2 = -1;
    NC_CHECK(nc_open(f1.c_str(), NC_NOWRITE, &nc1));
    NC_CHECK(nc_open(f2.c_str(), NC_NOWRITE, &nc2));
    int ndiff = 0;

    // dimensions
    int nd1 = 0, nd2 = 0;
    NC_CHECK(nc_inq_ndims(nc1, &nd1));
    NC_CHECK(nc_inq_ndims(nc2, &nd2));
    Check(nd1 == nd2 && nd1 > 0, f1 + ": the same number of dimensions (" + std::to_string(nd1) + ")");
    for (int d = 0; d < nd1; ++d) {
        char name[NC_MAX_NAME + 1];
        std::size_t len1 = 0, len2 = 0;
        int d2 = -1;
        NC_CHECK(nc_inq_dim(nc1, d, name, &len1));
        if (nc_inq_dimid(nc2, name, &d2) != NC_NOERR) {
            std::cerr << "    dimension " << name << " is missing\n";
            ++ndiff;
            continue;
        }
        NC_CHECK(nc_inq_dimlen(nc2, d2, &len2));
        if (len1 != len2) {
            std::cerr << "    dimension " << name << ": " << len1 << " / " << len2 << "\n";
            ++ndiff;
        }
    }

    // global attributes
    CompareAttributes(nc1, nc2, NC_GLOBAL, NC_GLOBAL, "global", ndiff);

    // variables
    int nv1 = 0, nv2 = 0;
    NC_CHECK(nc_inq_nvars(nc1, &nv1));
    NC_CHECK(nc_inq_nvars(nc2, &nv2));
    Check(nv1 == nv2 && nv1 > 0, f1 + ": the same number of variables (" + std::to_string(nv1) + ")");
    std::size_t nvalues = 0;
    for (int v = 0; v < nv1; ++v) {
        char name[NC_MAX_NAME + 1];
        nc_type t1, t2;
        int ndims1 = 0, ndims2 = 0;
        int dims1[NC_MAX_VAR_DIMS], dims2[NC_MAX_VAR_DIMS];
        NC_CHECK(nc_inq_var(nc1, v, name, &t1, &ndims1, dims1, nullptr));
        int v2 = -1;
        if (nc_inq_varid(nc2, name, &v2) != NC_NOERR) {
            std::cerr << "    variable " << name << " is missing\n";
            ++ndiff;
            continue;
        }
        NC_CHECK(nc_inq_var(nc2, v2, nullptr, &t2, &ndims2, dims2, nullptr));
        std::size_t n = 1;
        for (int d = 0; d < ndims1; ++d) {
            std::size_t len = 0;
            NC_CHECK(nc_inq_dimlen(nc1, dims1[d], &len));
            n *= len;
        }
        if (t1 != t2 || ndims1 != ndims2) {
            std::cerr << "    variable " << name << ": type or rank differs\n";
            ++ndiff;
            continue;
        }
        CompareAttributes(nc1, nc2, v, v2, std::string("variable ") + name, ndiff);
        std::size_t tsize = 0;
        NC_CHECK(nc_inq_type(nc1, t1, nullptr, &tsize));
        std::vector<char> b1(n * tsize), b2(n * tsize);
        if (n > 0) {
            NC_CHECK(nc_get_var(nc1, v, b1.data()));
            NC_CHECK(nc_get_var(nc2, v2, b2.data()));
        }
        if (b1 != b2) {
            std::cerr << "    variable " << name << ": the values differ\n";
            ++ndiff;
        }
        nvalues += n;
    }
    NC_CHECK(nc_close(nc1));
    NC_CHECK(nc_close(nc2));
    Check(ndiff == 0, f1 + " == " + f2 + " (dimensions, attributes, " + std::to_string(nv1) + " variables, " +
                          std::to_string(nvalues) + " values, bit for bit)");
}

}  // namespace

int main(int argc, char** argv)
{
    const std::string mode = (argc > 1) ? argv[1] : "";
    if (argc == 3 && (mode == "cpp" || mode == "f")) return Write(mode == "cpp", argv[2]);
    if (argc == 3 && mode == "cmp") {
        const int nprocs = std::stoi(argv[2]);
        return RunTestMain("compare_file_history", [&] {
            for (int r = 0; r < nprocs; ++r) {
                char suffix[32];
                std::snprintf(suffix, sizeof(suffix), ".pe%06d.nc", r);
                try {
                    CompareFiles(std::string("history_cpp") + suffix, std::string("history_f") + suffix);
                } catch (const std::exception& e) {
                    Check(false, e.what());
                }
            }
        });
    }
    std::cerr << "usage: " << argv[0] << " cpp|f CONF  or  " << argv[0] << " cmp NPROCS\n";
    return 2;
}
