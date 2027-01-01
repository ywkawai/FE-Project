/*
 * @par Description
 * The user part used without that of a test case (mod_user of
 * model/atm_nonhydro3d/src/user): it does nothing, and has no initial state.
 *
 * @author Yuta Kawai, Team SCALE
 */
#include "user/user_base.hpp"

namespace ScaleDG {

namespace {

class User : public UserBase {
public:
    explicit User(const std::string& conf) : UserBase(ReadUserDo(conf)) {}
};

}  // namespace

std::unique_ptr<UserBase> MakeUser(const std::string& conf) { return std::make_unique<User>(conf); }

}  // namespace ScaleDG
