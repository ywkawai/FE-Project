/*
 * numerrcompare: compare two logs of the analysis of the numerical errors
 * (LOG_NUMERROR.peall, FElib MeshFieldAnalysisNumerror), e.g. those of the C++
 * and the Fortran versions of a sample.
 *
 * Usage: numerrcompare [-t TOL] FILE1 FILE2
 *
 * Checks that the files have the same header and number of lines, and prints
 * for every column the maximum absolute difference and that divided by the
 * maximum absolute value of the column in FILE2. The exit status is 0 if every
 * relative difference is <= TOL (default 1e-6: the values are written with 9
 * significant digits), 1 otherwise, 2 on an error.
 */

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Log {
    std::vector<std::string> names;          // "tsec" and the column names of the header
    std::vector<std::vector<double>> rows;   // the values of every line
};

// A number of the log. Fortran ES18.8 drops the 'E' of 3-digit exponents
// (1.50000000-120), so a sign after the mantissa starts the exponent.
double ParseNumber(const std::string& tok, const std::string& path)
{
    std::string s = tok;
    const std::size_t k = s.find_first_of("+-", 1);
    if (k != std::string::npos && s.find_first_of("eE") == std::string::npos) s.insert(k, "E");
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0') throw std::runtime_error(path + ": not a number: " + tok);
    return v;
}

Log Read(const std::string& path)
{
    std::ifstream ifs(path);
    if (!ifs) throw std::runtime_error("cannot open " + path);
    Log log;
    std::string line;
    if (!std::getline(ifs, line)) throw std::runtime_error(path + ": no header");
    log.names.push_back("tsec");
    // The header: columns of 25 characters.
    for (std::size_t i = 0; i + 25 <= line.size(); i += 25) {
        std::string s = line.substr(i, 25);
        s.erase(0, s.find_first_not_of(' '));
        log.names.push_back(s);
    }
    while (std::getline(ifs, line)) {
        if (line.compare(0, 5, "tsec=") != 0) throw std::runtime_error(path + ": a line without tsec=: " + line);
        std::istringstream is(line.substr(5));
        std::vector<double> r;
        std::string tok;
        while (is >> tok) r.push_back(ParseNumber(tok, path));
        if (r.size() != log.names.size()) throw std::runtime_error(path + ": a line with a wrong number of values");
        log.rows.push_back(r);
    }
    return log;
}

}  // namespace

int main(int argc, char** argv)
{
    double tol = 1e-6;
    int i = 1;
    if (argc > 2 && std::string(argv[1]) == "-t") {
        tol = std::atof(argv[2]);
        i = 3;
    }
    if (argc - i != 2) {
        std::cerr << "Usage: numerrcompare [-t TOL] FILE1 FILE2\n";
        return 2;
    }
    try {
        const Log a = Read(argv[i]), b = Read(argv[i + 1]);
        std::cout << "compare " << argv[i] << " with " << argv[i + 1] << "\n";
        if (a.names != b.names) throw std::runtime_error("the headers differ");
        if (a.rows.size() != b.rows.size()) throw std::runtime_error("the numbers of lines differ");
        double worst = 0.0;
        std::printf("  %-25s %6s %14s %14s %11s\n", "column", "lines", "max|FILE2|", "max|diff|", "relative");
        for (std::size_t c = 0; c < a.names.size(); ++c) {
            double vmax = 0.0, dmax = 0.0;
            for (std::size_t r = 0; r < a.rows.size(); ++r) {
                vmax = std::max(vmax, std::abs(b.rows[r][c]));
                dmax = std::max(dmax, std::abs(a.rows[r][c] - b.rows[r][c]));
            }
            const double rel = vmax > 0.0 ? dmax / vmax : dmax;
            worst = std::max(worst, rel);
            std::printf("  %-25s %6zu %14.6e %14.6e %11.4e\n", a.names[c].c_str(), a.rows.size(), vmax, dmax, rel);
        }
        std::cout << "  the same header and lines; the largest relative difference " << worst
                  << (worst <= tol ? " <= " : " > ") << tol << "\n";
        return worst <= tol ? 0 : 1;
    } catch (const std::exception& e) {
        std::cerr << "numerrcompare: " << e.what() << "\n";
        return 2;
    }
}
