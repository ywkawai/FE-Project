/*
 * @par Description
 * Comparison of two netCDF files for the comparison tests of the file layers
 * (FElib/test_cpp/compare/file_*): CompareFiles(f1, f2) checks (with
 * FElib::test::Check) that the files have the same dimensions, variables,
 * attributes (except those with the creation time and the rank) and values,
 * bit for bit. It uses netCDF-C ($(SCALE_NETCDF_INCLUDE), $(SCALE_NETCDF_LIBS)).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <netcdf.h>

#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "cpp_test_harness.hpp"

namespace FElib {
namespace test {
namespace netcdf_compare {

#define NC_CHECK(call)                                                                             \
    do {                                                                                           \
        const int st_ = (call);                                                                    \
        if (st_ != NC_NOERR) throw std::runtime_error(std::string(#call) + ": " + nc_strerror(st_)); \
    } while (0)

//! Attributes whose values depend on the run (not compared).
inline bool SkipAttribute(const std::string& name) { return name == "created_date" || name == "rankid"; }

inline std::vector<char> AttBytes(int nc, int varid, const char* name, nc_type& type, std::size_t& len)
{
    NC_CHECK(nc_inq_att(nc, varid, name, &type, &len));
    std::size_t tsize = 0;
    NC_CHECK(nc_inq_type(nc, type, nullptr, &tsize));
    std::vector<char> buf(len * tsize + 1, 0);
    NC_CHECK(nc_get_att(nc, varid, name, buf.data()));
    return buf;
}

inline void CompareAttributes(int nc1, int nc2, int varid1, int varid2, const std::string& where, int& ndiff)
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

inline void CompareFiles(const std::string& f1, const std::string& f2)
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
        bool same_dims = true;  // the same dimensions in the same order (not only the same sizes)
        for (int d = 0; d < ndims1; ++d) {
            char dn1[NC_MAX_NAME + 1], dn2[NC_MAX_NAME + 1];
            NC_CHECK(nc_inq_dimname(nc1, dims1[d], dn1));
            NC_CHECK(nc_inq_dimname(nc2, dims2[d], dn2));
            if (std::string(dn1) != dn2) same_dims = false;
        }
        if (!same_dims) {
            std::cerr << "    variable " << name << ": dimensions differ\n";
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

}  // namespace netcdf_compare

using netcdf_compare::CompareFiles;

}  // namespace test
}  // namespace FElib
