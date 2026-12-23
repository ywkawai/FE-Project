/*
 * @par Description
 * Information on a variable (name, description, unit, ...). Ported from
 * FElib/src/data/scale_variableinfo.F90 (the strings are std::string, not
 * fixed-length characters).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string>

namespace FElib {
namespace data {

struct VariableInfo {
    int keyID = 0;
    std::string NAME;
    std::string DESC;
    std::string UNIT;
    int ndims = 0;
    std::string dim_type;
    std::string STDNAME;
};

}  // namespace data
}  // namespace FElib
