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
 * Usage:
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

#include <initializer_list>
#include <map>
#include <stdexcept>
#include <string>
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
    //! All occurrences of the group in order.
    std::vector<const NamelistGroup*> Groups(const std::string& name) const;

private:
    std::vector<NamelistGroup> groups_;
    NamelistGroup empty_;
};

}  // namespace common
}  // namespace FElib
