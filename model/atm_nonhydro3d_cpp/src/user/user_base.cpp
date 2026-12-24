/*
 * @par Description
 * See user_base.hpp.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "user/user_base.hpp"

#include <stdexcept>

namespace ScaleDG {

void UserBase::MkInit(const std::string&, AtmosComponent&)
{
    throw std::logic_error("no initial state is defined: build the programs with user.cpp of a test case (USER_SRC)");
}

bool UserBase::ReadUserDo(const std::string& conf)
{
    bool USER_do = false;
    FElib::common::ReadNamelist(conf, "PARAM_USER", {{"USER_do", USER_do}}, "USER_setup");
    return USER_do;
}

}  // namespace ScaleDG
