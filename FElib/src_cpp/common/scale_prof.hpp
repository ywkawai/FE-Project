/*
 * @par Description
 * Time measurement of the C++ version of FElib: the entry points that the
 * library calls (ProfStart, ProfEnd, ProfScope), without a dependency on the
 * SCALE library. The measurement itself is done by a backend registered at
 * run time: common::ScaleSetup / ProfSyncFromFortran (scale_cbind_scalelib.hpp)
 * registers PROF_rapstart / PROF_rapend of the SCALE library (scale_prof) and
 * the copy of PROF_rap_level. So the library (e.g. the dynamical-core driver)
 * can be measured with the same items as the Fortran FElib, and programs that
 * do not use the SCALE library (the C++ unit tests) still link without it.
 *
 * Without a backend, nothing is measured: ProfStart and ProfEnd return at once
 * (inline comparison of the level; no fence, no call).
 *
 * An item is measured if level <= the level of the backend (PROF_rap_level,
 * PARAM_PROF, default 2). Item names are truncated to H_SHORT (32) characters
 * by the SCALE library, as for the Fortran callers; use the same names as the
 * Fortran FElib to compare the reports.
 *
 * The kernels of the library run asynchronously on the device. With fence =
 * true (default), ProfStart and ProfEnd of a measured item wait for all the
 * device queues (utility::FenceAll) before reading the clock, so that an item
 * contains the device work launched inside it (the GPU versions of the Fortran
 * FElib wait at the end of their routines, e.g. !$acc wait in cal_tend).
 * Without a device, the fence does nothing.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <string_view>

#include "utility/device.hpp"

namespace FElib {
namespace common {

//! A backend of the time measurement: start/end of an item (name, its length, level).
struct ProfBackend {
    void (*start)(const char* name, int name_len, int level) = nullptr;
    void (*end)(const char* name, int name_len, int level) = nullptr;
};

namespace prof_detail {
//! Items with a level above this are not measured (-1: no backend, nothing is measured).
inline int g_rap_level = -1;
inline ProfBackend g_backend{};
}  // namespace prof_detail

//! Registers the backend and the level up to which the items are measured
//! (a backend with a null function disables the measurement).
inline void SetProfBackend(const ProfBackend& backend, int rap_level)
{
    prof_detail::g_backend = backend;
    prof_detail::g_rap_level = (backend.start != nullptr && backend.end != nullptr) ? rap_level : -1;
}

//! The level up to which the items are measured (-1 without a backend).
inline int ProfRapLevel() { return prof_detail::g_rap_level; }

inline void ProfStart(std::string_view name, int level = 2, bool fence = true)
{
    if (level > prof_detail::g_rap_level) return;
    if (fence) utility::FenceAll();
    prof_detail::g_backend.start(name.data(), static_cast<int>(name.size()), level);
}

inline void ProfEnd(std::string_view name, int level = 2, bool fence = true)
{
    if (level > prof_detail::g_rap_level) return;
    if (fence) utility::FenceAll();
    prof_detail::g_backend.end(name.data(), static_cast<int>(name.size()), level);
}

//! Measures the scope: ProfStart in the constructor, ProfEnd in the destructor.
//! The name is not copied: it must outlive the scope (a string literal does).
class ProfScope {
public:
    explicit ProfScope(std::string_view name, int level = 2, bool fence = true)
        : name_(name), level_(level), fence_(fence)
    {
        ProfStart(name_, level_, fence_);
    }
    ~ProfScope() { ProfEnd(name_, level_, fence_); }
    ProfScope(const ProfScope&) = delete;
    ProfScope& operator=(const ProfScope&) = delete;

private:
    std::string_view name_;
    int level_;
    bool fence_;
};

}  // namespace common
}  // namespace FElib
