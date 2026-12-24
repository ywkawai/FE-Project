/*
 * nccompare: compare two netCDF files written by the history output, e.g. those
 * of the C++ and the Fortran versions of a sample.
 *
 * Usage: nccompare [-t TOL] [-a VAR=ATOL]... [-x ATTR]... FILE1 FILE2
 *
 * Checks that the files have the same dimensions, variables and attributes
 * (except created_date, rankid and those given by -x, e.g. -x source (the commit) for files
 * of programs built from different commits), and prints for every numeric variable the
 * maximum absolute difference and that divided by the maximum absolute value
 * in FILE2. The exit status is 0 if every relative difference is <= TOL
 * (default 0: the same values), 1 otherwise, 2 on an error.
 * A variable VAR given by -a also passes if its maximum absolute difference is
 * <= ATOL: for a field that is zero except for rounding errors, whose relative
 * difference has no meaning.
 */

#include <netcdf.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void NcCheck(int st, const std::string& what)
{
    if (st != NC_NOERR) throw std::runtime_error(what + ": " + nc_strerror(st));
}

std::vector<std::string> g_skip_attributes = {"created_date", "rankid"};

bool SkipAttribute(const std::string& name)
{
    return std::find(g_skip_attributes.begin(), g_skip_attributes.end(), name) != g_skip_attributes.end();
}

std::vector<char> AttBytes(int nc, int varid, const char* name, nc_type& type, std::size_t& len)
{
    NcCheck(nc_inq_att(nc, varid, name, &type, &len), name);
    std::size_t tsize = 0;
    NcCheck(nc_inq_type(nc, type, nullptr, &tsize), name);
    std::vector<char> buf(len * tsize + 1, 0);
    NcCheck(nc_get_att(nc, varid, name, buf.data()), name);
    return buf;
}

int CompareAttributes(int nc1, int nc2, int v1, int v2, const std::string& where)
{
    int ndiff = 0, na1 = 0, na2 = 0;
    NcCheck(nc_inq_varnatts(nc1, v1, &na1), where);
    NcCheck(nc_inq_varnatts(nc2, v2, &na2), where);
    if (na1 != na2) {
        std::cout << "  " << where << ": number of attributes " << na1 << " / " << na2 << "\n";
        ++ndiff;
    }
    for (int a = 0; a < na1; ++a) {
        char name[NC_MAX_NAME + 1];
        NcCheck(nc_inq_attname(nc1, v1, a, name), where);
        if (SkipAttribute(name)) continue;
        nc_type t1, t2;
        std::size_t l1 = 0, l2 = 0;
        const auto b1 = AttBytes(nc1, v1, name, t1, l1);
        if (nc_inq_att(nc2, v2, name, &t2, &l2) != NC_NOERR) {
            std::cout << "  " << where << ": attribute " << name << " is missing in FILE2\n";
            ++ndiff;
            continue;
        }
        const auto b2 = AttBytes(nc2, v2, name, t2, l2);
        if (t1 != t2 || l1 != l2 || b1 != b2) {
            std::cout << "  " << where << ": attribute " << name << " differs";
            if (t1 == NC_CHAR) std::cout << " ('" << b1.data() << "' / '" << b2.data() << "')";
            std::cout << "\n";
            ++ndiff;
        }
    }
    return ndiff;
}

}  // namespace

int main(int argc, char** argv)
{
    double tol = 0.0;
    std::map<std::string, double> atol;  // variable -> ATOL
    std::vector<std::string> files;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "-t" && i + 1 < argc) {
            tol = std::atof(argv[++i]);
        } else if (a == "-a" && i + 1 < argc) {
            const std::string s = argv[++i];
            const auto eq = s.find('=');
            if (eq == std::string::npos || eq == 0 || eq + 1 == s.size()) {
                std::cerr << "nccompare: -a needs VAR=ATOL, not " << s << "\n";
                return 2;
            }
            atol[s.substr(0, eq)] = std::atof(s.c_str() + eq + 1);
        } else if (a == "-x" && i + 1 < argc) {
            g_skip_attributes.push_back(argv[++i]);
        } else {
            files.push_back(a);
        }
    }
    if (files.size() != 2) {
        std::cerr << "usage: " << argv[0] << " [-t TOL] [-a VAR=ATOL]... [-x ATTR]... FILE1 FILE2\n";
        return 2;
    }
    try {
        int nc1 = -1, nc2 = -1;
        NcCheck(nc_open(files[0].c_str(), NC_NOWRITE, &nc1), files[0]);
        NcCheck(nc_open(files[1].c_str(), NC_NOWRITE, &nc2), files[1]);
        std::cout << "compare " << files[0] << " with " << files[1] << "\n";
        int nstruct = 0;

        int nd1 = 0, nd2 = 0;
        NcCheck(nc_inq_ndims(nc1, &nd1), "ndims");
        NcCheck(nc_inq_ndims(nc2, &nd2), "ndims");
        if (nd1 != nd2) {
            std::cout << "  number of dimensions " << nd1 << " / " << nd2 << "\n";
            ++nstruct;
        }
        for (int d = 0; d < nd1; ++d) {
            char name[NC_MAX_NAME + 1];
            std::size_t l1 = 0, l2 = 0;
            int d2 = -1;
            NcCheck(nc_inq_dim(nc1, d, name, &l1), "dim");
            if (nc_inq_dimid(nc2, name, &d2) != NC_NOERR) {
                std::cout << "  dimension " << name << " is missing in FILE2\n";
                ++nstruct;
                continue;
            }
            NcCheck(nc_inq_dimlen(nc2, d2, &l2), name);
            if (l1 != l2) {
                std::cout << "  dimension " << name << ": " << l1 << " / " << l2 << "\n";
                ++nstruct;
            }
        }
        nstruct += CompareAttributes(nc1, nc2, NC_GLOBAL, NC_GLOBAL, "global");

        int nv1 = 0, nv2 = 0;
        NcCheck(nc_inq_nvars(nc1, &nv1), "nvars");
        NcCheck(nc_inq_nvars(nc2, &nv2), "nvars");
        if (nv1 != nv2) {
            std::cout << "  number of variables " << nv1 << " / " << nv2 << "\n";
            ++nstruct;
        }
        double worst = 0.0;
        std::printf("  %-16s %8s %14s %14s %12s\n", "variable", "size", "max|FILE2|", "max|diff|", "relative");
        for (int v = 0; v < nv1; ++v) {
            char name[NC_MAX_NAME + 1];
            nc_type t1, t2;
            int r1 = 0, r2 = 0;
            int dims[NC_MAX_VAR_DIMS], dims2[NC_MAX_VAR_DIMS];
            NcCheck(nc_inq_var(nc1, v, name, &t1, &r1, dims, nullptr), "var");
            int v2 = -1;
            if (nc_inq_varid(nc2, name, &v2) != NC_NOERR) {
                std::cout << "  variable " << name << " is missing in FILE2\n";
                ++nstruct;
                continue;
            }
            NcCheck(nc_inq_var(nc2, v2, nullptr, &t2, &r2, dims2, nullptr), name);
            if (t1 != t2 || r1 != r2) {
                std::cout << "  variable " << name << ": the type or the rank differs\n";
                ++nstruct;
                continue;
            }
            bool same_dims = true;  // the same dimensions in the same order (not only the same sizes)
            for (int d = 0; d < r1; ++d) {
                char dn1[NC_MAX_NAME + 1], dn2[NC_MAX_NAME + 1];
                NcCheck(nc_inq_dimname(nc1, dims[d], dn1), name);
                NcCheck(nc_inq_dimname(nc2, dims2[d], dn2), name);
                if (std::string(dn1) != dn2) same_dims = false;
            }
            if (!same_dims) {
                std::cout << "  variable " << name << ": the dimensions differ\n";
                ++nstruct;
                continue;
            }
            nstruct += CompareAttributes(nc1, nc2, v, v2, std::string("variable ") + name);
            std::size_t n = 1;
            for (int d = 0; d < r1; ++d) {
                std::size_t len = 0;
                NcCheck(nc_inq_dimlen(nc1, dims[d], &len), name);
                n *= len;
            }
            if (n == 0) continue;
            if (t1 == NC_CHAR) {
                std::vector<char> b1(n), b2(n);
                NcCheck(nc_get_var_text(nc1, v, b1.data()), name);
                NcCheck(nc_get_var_text(nc2, v2, b2.data()), name);
                if (b1 != b2) {
                    std::cout << "  variable " << name << ": the text differs\n";
                    ++nstruct;
                }
                continue;
            }
            std::vector<double> a(n), b(n);
            NcCheck(nc_get_var_double(nc1, v, a.data()), name);
            NcCheck(nc_get_var_double(nc2, v2, b.data()), name);
            double amax = 0.0, dmax = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                amax = std::max(amax, std::abs(b[i]));
                const double d = std::abs(a[i] - b[i]);
                dmax = (d > dmax || std::isnan(d)) ? d : dmax;
            }
            const double rel = (amax > 0.0) ? dmax / amax : dmax;
            const auto it = atol.find(name);
            const bool abs_ok = !(rel <= tol) && it != atol.end() && dmax <= it->second;
            if (!abs_ok) worst = (rel > worst || std::isnan(rel)) ? rel : worst;
            std::printf("  %-16s %8zu %14.6e %14.6e %12.4e", name, n, amax, dmax, rel);
            if (abs_ok) std::printf("  (absolute difference <= %g)", it->second);
            std::printf("\n");
        }
        nc_close(nc1);
        nc_close(nc2);
        const bool ok = (nstruct == 0) && (worst <= tol);
        std::cout << (nstruct == 0 ? "  the same structure and attributes" : "  the structure or attributes differ")
                  << "; the largest relative difference " << worst << (ok ? " <= " : " > ") << tol << "\n";
        return ok ? 0 : 1;
    } catch (const std::exception& e) {
        std::cerr << "nccompare: " << e.what() << "\n";
        return 2;
    }
}
