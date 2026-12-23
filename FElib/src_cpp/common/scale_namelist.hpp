/*
 * @par Description
 * Reader of Fortran namelist groups in a configuration file, for the C++
 * programs that share their configuration file with the SCALE library (which
 * reads its own groups, such as PARAM_TIME, in Fortran).
 *
 * Supported syntax (the subset used by the configuration files of FE-Project):
 *   &PARAM_TEST
 *     NeGX = 16, PolyOrder = 3,           ! comments run to the end of the line
 *     InitShapeName = 'gaussian-hill',    ! strings in '...' or "..." ('' and "" escape the quote)
 *     InitShapeParams = 0.5D0, 0.1D0,     ! a list of values (an array)
 *     Coef(2) = 1.0E-3,                   ! an element of an array, from 1, and the elements after it
 *     Do_X = .true.,                      ! logicals: .true./.false., T/F, .t./.f.
 *   /
 * Names are case-insensitive; a group may appear several times (Groups()).
 * Not supported: repeat counts (3*1.0), null values (a=1,,3), complex numbers
 * and derived types; they are reported as errors.
 *
 * Usage, as a Fortran `namelist /PARAM_TEST/ ...; read(fid, nml=PARAM_TEST)`:
 *   int NeGX = 2;                                    // the defaults
 *   std::array<double, 2> params = {1.0, 0.0};       // at most 2 values (std::vector: any number)
 *   common::ReadNamelist(conf_file, "PARAM_TEST", {{"NeGX", NeGX}, {"InitShapeParams", params}});
 *     // reads the group (unknown keys are errors) and logs the values as LOG_NML; or, without the log,
 *   const bool found = common::Namelist::FromFile(conf_file).ReadGroup("PARAM_TEST", vars);
 * or key by key:
 *   const auto nml = common::Namelist::FromFile(conf_file);
 *   const auto& g = nml.Group("PARAM_TEST");        // empty if the group is absent
 *   g.CheckKeys({"NeGX", "PolyOrder", ...});        // unknown keys are errors, as in Fortran
 *   int NeGX = g.Get("NeGX", 2);                     // the default if the key is absent
 *   std::vector<double> p = g.GetArray("InitShapeParams", std::vector<double>{1.0, 0.0});
 *
 * Errors throw NamelistError (std::runtime_error) with the group, the key and the value.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <array>
#include <initializer_list>
#include <map>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>

namespace FElib {
namespace common {

class NamelistError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

//! One occurrence of a namelist group.
class NamelistGroup {
public:
    NamelistGroup() = default;
    explicit NamelistGroup(std::string name) : name_(std::move(name)) {}

    //! Name of the group as written in the file.
    const std::string& Name() const noexcept { return name_; }
    //! Whether the key is given (case-insensitive).
    bool Has(const std::string& key) const;
    //! Keys given, in upper case.
    std::vector<std::string> Keys() const;

    //! @throws NamelistError if a key is not in allowed (case-insensitive).
    void CheckKeys(std::initializer_list<const char*> allowed) const;

    //! Scalar value of a key, or def if the key is absent.
    //! @throws NamelistError if the value cannot be read as T or is a list.
    int Get(const std::string& key, int def) const;
    double Get(const std::string& key, double def) const;
    bool Get(const std::string& key, bool def) const;
    std::string Get(const std::string& key, const std::string& def) const;
    std::string Get(const std::string& key, const char* def) const { return Get(key, std::string(def)); }

    //! Array value of a key: the elements given replace those of def from the
    //! index given (key(i) = ..., from 1; key = ... means from 1), and the
    //! array is extended if needed, as Fortran does for an array of that size.
    //! @throws NamelistError if a value cannot be read as T.
    std::vector<int> GetArray(const std::string& key, std::vector<int> def) const;
    std::vector<double> GetArray(const std::string& key, std::vector<double> def) const;
    std::vector<bool> GetArray(const std::string& key, std::vector<bool> def) const;
    std::vector<std::string> GetArray(const std::string& key, std::vector<std::string> def) const;

    //! Add values of a key (used by the parser).
    //! @param start index of the first value (0-based).
    void Add(const std::string& key, std::size_t start, std::vector<std::string> values, bool quoted);

private:
    struct Entry {
        std::string key;            //!< as written
        std::size_t start = 0;      //!< index of the first value
        std::vector<std::string> values;
        bool quoted = false;        //!< whether the values were quoted strings
    };
    const std::vector<Entry>* Find(const std::string& key) const;
    const std::string& Scalar(const std::string& key) const;
    template <typename T, typename Conv>
    std::vector<T> Array(const std::string& key, std::vector<T> def, Conv conv) const;

    std::string name_;
    std::map<std::string, std::vector<Entry>> entries_;  //!< upper-case key -> assignments in order
};

//! A fixed-size array bound to a key (std::array): more values than its size are an error.
template <typename T>
struct NamelistFixedArray {
    using value_type = T;
    T* data;
    std::size_t size;
};

//! A variable bound to a key of a namelist group (Fortran `namelist /GROUP/ var`);
//! its current value is the default. The variable must outlive the binding.
//! A std::vector grows to the values given; a std::array keeps its size, as a Fortran array.
struct NamelistVar {
    using Ptr = std::variant<int*, double*, bool*, std::string*, std::vector<int>*, std::vector<double>*,
                             std::vector<bool>*, std::vector<std::string>*, NamelistFixedArray<int>,
                             NamelistFixedArray<double>, NamelistFixedArray<bool>, NamelistFixedArray<std::string>>;
    template <typename T>
    NamelistVar(const char* key_, T& var) : key(key_), ptr(&var)
    {
    }
    template <typename T, std::size_t N>
    NamelistVar(const char* key_, std::array<T, N>& var) : key(key_), ptr(NamelistFixedArray<T>{var.data(), N})
    {
    }
    const char* key;
    Ptr ptr;
};
using NamelistVars = std::vector<NamelistVar>;

//! The values of the variables as a namelist group, e.g.
//! "&PARAM_TEST NeGX=16, InitShapeName='sin', InitShapeParams=1,0, Flag=T /" (for the log).
std::string FormatNamelist(const std::string& group, const NamelistVars& vars);

//! Read the group from the file into the variables and write them to the log,
//! as Fortran `read(fid, nml=GROUP)` followed by LOG_NML(GROUP); if the group is
//! absent, the variables are unchanged and "Not found namelist. Default used." is logged.
//! Defined in scale_namelist_log.cpp, as it writes to the log of the SCALE library.
//! @param where the category of the log messages (the group name if empty).
//! @return whether the group was found.
//! @throws NamelistError as Namelist::FromFile and Namelist::ReadGroup.
bool ReadNamelist(const std::string& path, const std::string& group, const NamelistVars& vars,
                  const std::string& where = "");

//! All namelist groups of a file.
class Namelist {
public:
    //! @throws NamelistError if the file cannot be opened or has a syntax error.
    static Namelist FromFile(const std::string& path);
    //! @throws NamelistError on a syntax error.
    static Namelist FromString(const std::string& text);

    //! Whether the group appears (case-insensitive).
    bool HasGroup(const std::string& name) const;
    //! First occurrence of the group, or an empty group if it does not appear.
    const NamelistGroup& Group(const std::string& name) const;
    //! Read the first occurrence of the group into the variables (the keys
    //! absent keep their values), as a Fortran namelist read.
    //! @return false if the group does not appear (the variables are unchanged).
    //! @throws NamelistError for a key not in vars or a value that cannot be read.
    bool ReadGroup(const std::string& name, const NamelistVars& vars) const;

    //! All occurrences of the group in order.
    std::vector<const NamelistGroup*> Groups(const std::string& name) const;

private:
    std::vector<NamelistGroup> groups_;
    NamelistGroup empty_;
};

}  // namespace common
}  // namespace FElib
