#include "scale_time_manager.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace FElib {
namespace common {

namespace {

constexpr double kEps = 1.0e-6;  // eps of scale_time_manager.F90 [s]

void CheckPositive(double dt, const std::string& name)
{
    if (!(dt > 0.0) || !std::isfinite(dt)) {
        throw std::invalid_argument("TimeManagerComponent: delta t(" + name + ") must be positive: " + std::to_string(dt));
    }
}

//! Fortran nint, for a number of steps.
int NearestInt(double x, const std::string& name)
{
    if (!(x < static_cast<double>(std::numeric_limits<int>::max()))) {
        throw std::invalid_argument("TimeManagerComponent: too many steps for delta t(" + name + ")");
    }
    return static_cast<int>(std::lround(x));
}

//! Checks inner * dt == dstep * dt_main, with at least one step.
void CheckMultiple(double dt, int inner, int dstep, double dt_main, const std::string& name)
{
    if (dstep < 1 || !(std::abs(inner * dt - dstep * dt_main) <= kEps)) {
        throw std::invalid_argument("TimeManagerComponent: delta t(" + name + ") must be a multiple of delta t " +
                                    std::to_string(dt) + ", " + std::to_string(dstep * dt_main));
    }
}

//! Counts a step; true at every dstep-th one (never if dstep is 0).
bool Count(int& res_step, int dstep)
{
    if (dstep == 0 || ++res_step != dstep) return false;
    res_step = 0;
    return true;
}

}  // namespace

TimeManagerComponent::TimeManagerComponent(std::string name, const TimeBase& base, std::optional<double> dt,
                                           std::optional<double> dt_restart)
    : name_(std::move(name)),
      base_(base),
      dtsec_(dt.value_or(base.dtsec)),
      dtsec_restart_(dt_restart.value_or(base.durationsec))
{
    const std::string rst_name = name_ + "_RESTART";
    CheckPositive(base.dtsec, "main");
    CheckPositive(dtsec_, name_);
    CheckPositive(dtsec_restart_, rst_name);
    dstep_ = NearestInt(dtsec_ / base.dtsec, name_);
    CheckMultiple(dtsec_, 1, dstep_, base.dtsec, name_);
    dstep_restart_ = NearestInt(dtsec_restart_ / base.dtsec, rst_name);
    CheckMultiple(dtsec_restart_, 1, dstep_restart_, base.dtsec, rst_name);
}

TimeManagerComponent::TimeManagerComponent(std::string name) : name_(std::move(name)) {}

int TimeManagerComponent::RegistProcess(std::string name, std::optional<double> dt)
{
    ProcessState p;
    p.name = std::move(name);
    if (base_) {
        p.dtsec = dt.value_or(base_->dtsec);
        CheckPositive(p.dtsec, p.name);
        p.inner_itr_num = std::max(NearestInt(base_->dtsec / p.dtsec, p.name), 1);
        p.dstep = NearestInt(p.dtsec / base_->dtsec * p.inner_itr_num, p.name);
        CheckMultiple(p.dtsec, p.inner_itr_num, p.dstep, base_->dtsec, p.name);
    }
    process_.push_back(std::move(p));
    return ProcessNum() - 1;
}

void TimeManagerComponent::CheckState()
{
    if (process_.empty()) {
        do_step_ = Count(res_step_, dstep_);
    } else {
        do_step_ = false;
        for (auto& p : process_) {
            p.do_step = Count(p.res_step, p.dstep);
            do_step_ = do_step_ || p.do_step;
        }
    }
    do_restart_ = Count(res_step_restart_, dstep_restart_);
}

const TimeManagerComponent::ProcessState& TimeManagerComponent::Process(int id) const
{
    if (id < 0 || id >= ProcessNum()) {
        throw std::out_of_range("TimeManagerComponent(" + name_ + "): no process of ID " + std::to_string(id));
    }
    return process_[static_cast<std::size_t>(id)];
}

}  // namespace common
}  // namespace FElib
