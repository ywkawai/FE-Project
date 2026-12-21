#include "scale_meshutil_common.hpp"

#include <algorithm>
#include <cstddef>
#include <numeric>
#include <stdexcept>

namespace FElib {
namespace mesh {
namespace meshutil {

void GenConnectivityFromFaces(std::vector<int> face_vertices, int nvf, utility::HostView<int, 2> EToE,
                              utility::HostView<int, 2> EToF)
{
    const std::size_t ne = EToE.extent(0);
    const std::size_t nfaces = EToE.extent(1);
    const std::size_t nrow = ne * nfaces;
    const std::size_t k = static_cast<std::size_t>(nvf);
    if (nvf < 1 || EToF.extent(0) != ne || EToF.extent(1) != nfaces || face_vertices.size() != nrow * k) {
        throw std::invalid_argument("GenConnectivityFromFaces: size mismatch");
    }

    for (std::size_t r = 0; r < nrow; ++r) {
        std::sort(face_vertices.begin() + r * k, face_vertices.begin() + (r + 1) * k);
    }
    for (std::size_t f = 0; f < nfaces; ++f) {
        for (std::size_t ke = 0; ke < ne; ++ke) {
            EToE(ke, f) = static_cast<int>(ke);
            EToF(ke, f) = static_cast<int>(f);
        }
    }

    const auto row_less = [&](std::size_t a, std::size_t b) {
        return std::lexicographical_compare(face_vertices.begin() + a * k, face_vertices.begin() + (a + 1) * k,
                                            face_vertices.begin() + b * k, face_vertices.begin() + (b + 1) * k);
    };
    const auto row_equal = [&](std::size_t a, std::size_t b) {
        return std::equal(face_vertices.begin() + a * k, face_vertices.begin() + (a + 1) * k,
                          face_vertices.begin() + b * k);
    };

    std::vector<std::size_t> order(nrow);
    std::iota(order.begin(), order.end(), std::size_t(0));
    std::stable_sort(order.begin(), order.end(), row_less);

    for (std::size_t i = 0; i + 1 < nrow; ++i) {
        const std::size_t a = order[i], b = order[i + 1];
        if (!row_equal(a, b)) continue;
        // Row r is face r / ne of element r % ne.
        EToE(a % ne, a / ne) = static_cast<int>(b % ne);
        EToF(a % ne, a / ne) = static_cast<int>(b / ne);
        EToE(b % ne, b / ne) = static_cast<int>(a % ne);
        EToF(b % ne, b / ne) = static_cast<int>(a / ne);
    }
}

}  // namespace meshutil
}  // namespace mesh
}  // namespace FElib
