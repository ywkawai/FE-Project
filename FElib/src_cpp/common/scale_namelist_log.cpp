/*
 * @par Description
 * ReadNamelist (scale_namelist.hpp): reading a namelist group with the log of
 * the SCALE library. Kept apart from scale_namelist.cpp, which does not depend on
 * the SCALE library (its unit test links only the C++ library).
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "scale_cbind_scalelib.hpp"
#include "scale_namelist.hpp"

namespace FElib {
namespace common {

bool ReadNamelist(const std::string& path, const std::string& group, const NamelistVars& vars,
                  const std::string& where)
{
    const std::string& w = where.empty() ? group : where;
    const bool found = Namelist::FromFile(path).ReadGroup(group, vars);
    if (!found) LogInfo(w, "Not found namelist. Default used.");
    LogInfo(w, FormatNamelist(group, vars));
    return found;
}

}  // namespace common
}  // namespace FElib
