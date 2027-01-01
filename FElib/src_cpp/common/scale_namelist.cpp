#include "scale_namelist.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <type_traits>

namespace FElib {
namespace common {

namespace {

std::string Upper(std::string s)
{
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return s;
}

std::string Lower(std::string s)
{
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return s;
}

bool IsSpace(char c) { return std::isspace(static_cast<unsigned char>(c)) != 0; }

[[noreturn]] void Fail(const std::string& msg) { throw NamelistError("namelist: " + msg); }

int ToInt(const std::string& s, const std::string& where)
{
    errno = 0;
    char* end = nullptr;
    const long v = std::strtol(s.c_str(), &end, 10);
    if (s.empty() || end != s.c_str() + s.size() || errno == ERANGE || v < std::numeric_limits<int>::min() ||
        v > std::numeric_limits<int>::max()) {
        Fail(where + ": cannot read '" + s + "' as an integer");
    }
    return static_cast<int>(v);
}

double ToReal(const std::string& s, const std::string& where)
{
    std::string t = s;
    for (char& c : t) {
        if (c == 'd' || c == 'D') c = 'e';  // Fortran double precision exponent
    }
    errno = 0;
    char* end = nullptr;
    const double v = std::strtod(t.c_str(), &end);
    if (t.empty() || end != t.c_str() + t.size() || errno == ERANGE) {
        Fail(where + ": cannot read '" + s + "' as a real number");
    }
    return v;
}

bool ToLogical(const std::string& s, const std::string& where)
{
    // Fortran list-directed input: an optional '.', then T or F, then anything.
    const std::string t = Lower(s);
    const std::size_t i = (!t.empty() && t[0] == '.') ? 1 : 0;
    if (i < t.size()) {
        if (t[i] == 't') return true;
        if (t[i] == 'f') return false;
    }
    Fail(where + ": cannot read '" + s + "' as a logical");
}

// ---- tokenizer of a group body ----------------------------------------------

enum class Tok { kWord, kString, kEq, kComma, kEnd, kEof };

struct Token {
    Tok type = Tok::kEof;
    std::string text;
    int line = 0;
};

class Lexer {
public:
    Lexer(const std::string& text, std::size_t pos, int line) : s_(text), pos_(pos), line_(line) {}

    Token Next()
    {
        SkipSpaceAndComments();
        Token t;
        t.line = line_;
        if (pos_ >= s_.size()) return t;
        const char c = s_[pos_];
        if (c == '=') {
            ++pos_;
            t.type = Tok::kEq;
            t.text = "=";
        } else if (c == ',') {
            ++pos_;
            t.type = Tok::kComma;
            t.text = ",";
        } else if (c == '/') {
            ++pos_;
            t.type = Tok::kEnd;
            t.text = "/";
        } else if (c == '\'' || c == '"') {
            t.type = Tok::kString;
            t.text = ReadString(c);
        } else {
            const std::size_t b = pos_;
            while (pos_ < s_.size() && !IsSpace(s_[pos_]) && s_[pos_] != '=' && s_[pos_] != ',' &&
                   s_[pos_] != '/' && s_[pos_] != '!' && s_[pos_] != '\'' && s_[pos_] != '"') {
                ++pos_;
            }
            t.text = s_.substr(b, pos_ - b);
            // the old-style end of a group
            t.type = (Upper(t.text) == "&END") ? Tok::kEnd : Tok::kWord;
        }
        return t;
    }

    std::size_t Pos() const noexcept { return pos_; }
    int Line() const noexcept { return line_; }

private:
    void SkipSpaceAndComments()
    {
        while (pos_ < s_.size()) {
            const char c = s_[pos_];
            if (c == '\n') {
                ++line_;
                ++pos_;
            } else if (IsSpace(c)) {
                ++pos_;
            } else if (c == '!') {
                while (pos_ < s_.size() && s_[pos_] != '\n') ++pos_;
            } else {
                break;
            }
        }
    }

    std::string ReadString(char q)
    {
        const int line0 = line_;
        std::string out;
        ++pos_;
        while (true) {
            if (pos_ >= s_.size()) Fail("line " + std::to_string(line0) + ": unterminated string");
            const char c = s_[pos_++];
            if (c == q) {
                if (pos_ < s_.size() && s_[pos_] == q) {  // doubled quote
                    out.push_back(q);
                    ++pos_;
                    continue;
                }
                return out;
            }
            if (c == '\n') ++line_;
            out.push_back(c);
        }
    }

    const std::string& s_;
    std::size_t pos_;
    int line_;
};

//! Split "KEY(3)" into "KEY" and the 0-based index 2; "KEY" gives index 0.
void SplitKey(const std::string& word, int line, std::string& key, std::size_t& start)
{
    const std::size_t lp = word.find('(');
    if (lp == std::string::npos) {
        key = word;
        start = 0;
        return;
    }
    const std::string where = "line " + std::to_string(line);
    if (word.back() != ')') Fail(where + ": cannot read the key '" + word + "'");
    key = word.substr(0, lp);
    const std::string idx = word.substr(lp + 1, word.size() - lp - 2);
    if (idx.find_first_of(",:") != std::string::npos) {
        Fail(where + ": only a single index is supported in '" + word + "'");
    }
    const int i = ToInt(idx, where);
    if (i < 1) Fail(where + ": the index of '" + word + "' must be >= 1");
    start = i - 1;
}

//! Skip the text outside the groups to the next '&' of a group (as Fortran skips the lines between groups), and read
//! the name of the group. pos is then after the name, and line is the line of the '&'.
//! @return false at the end of the text.
bool FindGroup(const std::string& text, std::size_t& pos, int& line, std::string& gname)
{
    while (pos < text.size()) {
        const char c = text[pos];
        if (c == '!') {
            while (pos < text.size() && text[pos] != '\n') ++pos;
        } else if (c == '&') {
            const std::size_t b = ++pos;
            const auto in_name = [](unsigned char ch) { return std::isalnum(ch) || ch == '_'; };
            while (pos < text.size() && in_name(text[pos])) ++pos;
            gname = text.substr(b, pos - b);
            if (!gname.empty() && Upper(gname) != "END") return true;
        } else {
            if (c == '\n') ++line;
            ++pos;
        }
    }
    return false;
}

//! Read the values of key up to the next key (a word followed by '=') or the end of the group.
//! t is then the first token after the values.
//! @param where the group, for the messages of the errors.
//! @param quoted whether a value is a quoted string.
std::vector<std::string> ReadValues(Lexer& lex, Token& t, const std::string& key, const std::string& where,
                                    bool& quoted)
{
    std::vector<std::string> values;
    bool after_value = false;
    quoted = false;
    t = lex.Next();
    while (true) {
        if (t.type == Tok::kString || t.type == Tok::kWord) {
            if (t.type == Tok::kWord) {
                Lexer peek = lex;
                if (peek.Next().type == Tok::kEq) break;  // the next key
                if (t.text.find('*') != std::string::npos) {
                    Fail(where + ": repeat counts are not supported ('" + t.text + "' at line " +
                         std::to_string(t.line) + ")");
                }
            }
            // (values separated only by blanks are allowed, as in Fortran)
            quoted = quoted || (t.type == Tok::kString);
            values.push_back(t.text);
            after_value = true;
            t = lex.Next();
        } else if (t.type == Tok::kComma) {
            if (!after_value) {
                Fail(where + ": null values are not supported ('" + key + "' at line " + std::to_string(t.line) + ")");
            }
            after_value = false;
            t = lex.Next();
        } else {
            break;  // '/', end of file, or a stray '='
        }
    }
    return values;
}

//! Read the assignments "key = values" of a group up to its end.
NamelistGroup ReadGroupBody(Lexer& lex, const std::string& gname, const std::string& where)
{
    NamelistGroup g(gname);
    Token t = lex.Next();
    while (t.type != Tok::kEnd) {
        if (t.type == Tok::kEof) Fail(where + ": the group is not closed with '/'");
        if (t.type == Tok::kComma) {
            t = lex.Next();
            continue;
        }
        if (t.type != Tok::kWord) Fail(where + ": a key is expected at line " + std::to_string(t.line));
        std::string key;
        std::size_t start = 0;
        SplitKey(t.text, t.line, key, start);
        const Token eq = lex.Next();
        if (eq.type != Tok::kEq) {
            Fail(where + ": '=' is expected after '" + t.text + "' at line " + std::to_string(t.line));
        }

        bool quoted = false;
        std::vector<std::string> values = ReadValues(lex, t, key, where, quoted);
        if (values.empty()) Fail(where + ": no value for '" + key + "' at line " + std::to_string(eq.line));
        if (t.type == Tok::kEq) Fail(where + ": unexpected '=' at line " + std::to_string(t.line));
        g.Add(key, start, std::move(values), quoted);
    }
    return g;
}

}  // namespace

// ---- NamelistGroup ------------------------------------------------------------

void NamelistGroup::Add(const std::string& key, std::size_t start, std::vector<std::string> values, bool quoted)
{
    entries_[Upper(key)].push_back(Entry{key, start, std::move(values), quoted});
}

const std::vector<NamelistGroup::Entry>* NamelistGroup::Find(const std::string& key) const
{
    const auto it = entries_.find(Upper(key));
    return (it == entries_.end()) ? nullptr : &it->second;
}

bool NamelistGroup::Has(const std::string& key) const { return Find(key) != nullptr; }

std::vector<std::string> NamelistGroup::Keys() const
{
    std::vector<std::string> keys;
    for (const auto& kv : entries_) keys.push_back(kv.first);
    return keys;
}

void NamelistGroup::CheckKeys(std::initializer_list<const char*> allowed) const
{
    for (const auto& kv : entries_) {
        const bool ok = std::any_of(allowed.begin(), allowed.end(),
                                    [&](const char* a) { return Upper(a) == kv.first; });
        if (!ok) Fail("&" + name_ + ": unknown key '" + kv.second.front().key + "'");
    }
}

const std::string& NamelistGroup::Scalar(const std::string& key) const
{
    const auto& es = *Find(key);
    const Entry& e = es.back();  // the last assignment wins
    if (e.start != 0 || e.values.size() != 1) {
        Fail("&" + name_ + ": '" + e.key + "' must be a single value");
    }
    return e.values.front();
}

int NamelistGroup::Get(const std::string& key, int def) const
{
    return Has(key) ? ToInt(Scalar(key), "&" + name_ + " " + key) : def;
}

double NamelistGroup::Get(const std::string& key, double def) const
{
    return Has(key) ? ToReal(Scalar(key), "&" + name_ + " " + key) : def;
}

bool NamelistGroup::Get(const std::string& key, bool def) const
{
    return Has(key) ? ToLogical(Scalar(key), "&" + name_ + " " + key) : def;
}

std::string NamelistGroup::Get(const std::string& key, const std::string& def) const
{
    return Has(key) ? Scalar(key) : def;
}

template <typename T, typename Conv>
std::vector<T> NamelistGroup::Array(const std::string& key, std::vector<T> def, Conv conv) const
{
    const auto* es = Find(key);
    if (es == nullptr) return def;
    const std::string where = "&" + name_ + " " + key;
    for (const Entry& e : *es) {
        if (def.size() < e.start + e.values.size()) def.resize(e.start + e.values.size());
        for (std::size_t i = 0; i < e.values.size(); ++i) def[e.start + i] = conv(e.values[i], where);
    }
    return def;
}

std::vector<int> NamelistGroup::GetArray(const std::string& key, std::vector<int> def) const
{
    return Array(key, std::move(def), ToInt);
}

std::vector<double> NamelistGroup::GetArray(const std::string& key, std::vector<double> def) const
{
    return Array(key, std::move(def), ToReal);
}

std::vector<bool> NamelistGroup::GetArray(const std::string& key, std::vector<bool> def) const
{
    return Array(key, std::move(def), ToLogical);
}

std::vector<std::string> NamelistGroup::GetArray(const std::string& key, std::vector<std::string> def) const
{
    return Array(key, std::move(def), [](const std::string& s, const std::string&) { return s; });
}

// ---- Namelist -------------------------------------------------------------------

Namelist Namelist::FromFile(const std::string& path)
{
    std::ifstream ifs(path);
    if (!ifs) Fail("cannot open the file '" + path + "'");
    std::ostringstream ss;
    ss << ifs.rdbuf();
    try {
        return FromString(ss.str());
    } catch (const NamelistError& e) {
        throw NamelistError(std::string(e.what()) + " (in " + path + ")");
    }
}

Namelist Namelist::FromString(const std::string& text)
{
    Namelist nml;
    std::size_t pos = 0;
    int line = 1;
    std::string gname;
    while (FindGroup(text, pos, line, gname)) {
        Lexer lex(text, pos, line);
        nml.groups_.push_back(ReadGroupBody(lex, gname, "&" + gname + " (line " + std::to_string(line) + ")"));
        pos = lex.Pos();
        line = lex.Line();
    }
    return nml;
}

bool Namelist::HasGroup(const std::string& name) const
{
    const std::string u = Upper(name);
    return std::any_of(groups_.begin(), groups_.end(), [&](const NamelistGroup& g) { return Upper(g.Name()) == u; });
}

const NamelistGroup& Namelist::Group(const std::string& name) const
{
    const std::string u = Upper(name);
    for (const auto& g : groups_) {
        if (Upper(g.Name()) == u) return g;
    }
    return empty_;
}

bool Namelist::ReadGroup(const std::string& name, const NamelistVars& vars) const
{
    if (!HasGroup(name)) return false;
    const NamelistGroup& g = Group(name);
    for (const std::string& key : g.Keys()) {
        const bool known = std::any_of(vars.begin(), vars.end(), [&](const NamelistVar& v) { return Upper(v.key) == key; });
        if (!known) Fail("&" + g.Name() + ": unknown key '" + key + "'");
    }
    for (const NamelistVar& v : vars) {
        std::visit(
            [&](auto p) {
                using P = decltype(p);
                if constexpr (std::is_pointer_v<P>) {
                    using T = std::remove_pointer_t<P>;
                    if constexpr (std::is_same_v<T, int> || std::is_same_v<T, double> || std::is_same_v<T, bool> ||
                                  std::is_same_v<T, std::string>) {
                        *p = g.Get(v.key, *p);
                    } else {
                        *p = g.GetArray(v.key, *p);
                    }
                } else {  // NamelistFixedArray
                    using T = typename P::value_type;
                    const std::vector<T> a = g.GetArray(v.key, std::vector<T>(p.data, p.data + p.size));
                    if (a.size() > p.size) {
                        Fail("&" + g.Name() + ": " + v.key + " has more values than its size " + std::to_string(p.size));
                    }
                    std::copy(a.begin(), a.end(), p.data);
                }
            },
            v.ptr);
    }
    return true;
}

namespace {

void FormatValue(std::ostringstream& os, int v) { os << v; }
void FormatValue(std::ostringstream& os, double v) { os << v; }
void FormatValue(std::ostringstream& os, bool v) { os << (v ? 'T' : 'F'); }
void FormatValue(std::ostringstream& os, const std::string& v) { os << '\'' << v << '\''; }

}  // namespace

std::string FormatNamelist(const std::string& group, const NamelistVars& vars)
{
    std::ostringstream os;
    os << std::setprecision(15) << '&' << group;
    for (std::size_t i = 0; i < vars.size(); ++i) {
        os << (i == 0 ? " " : ", ") << vars[i].key << '=';
        std::visit(
            [&](auto p) {
                using P = decltype(p);
                auto list = [&](const auto* data, std::size_t n) {
                    for (std::size_t k = 0; k < n; ++k) {
                        if (k > 0) os << ',';
                        FormatValue(os, data[k]);
                    }
                };
                if constexpr (!std::is_pointer_v<P>) {  // NamelistFixedArray
                    list(p.data, p.size);
                } else {
                    using T = std::remove_pointer_t<P>;
                    if constexpr (std::is_same_v<T, int> || std::is_same_v<T, double> || std::is_same_v<T, bool> ||
                                  std::is_same_v<T, std::string>) {
                        FormatValue(os, *p);
                    } else {
                        for (std::size_t k = 0; k < p->size(); ++k) {
                            if (k > 0) os << ',';
                            FormatValue(os, static_cast<typename T::value_type>((*p)[k]));
                        }
                    }
                }
            },
            vars[i].ptr);
    }
    os << " /";
    return os.str();
}

std::vector<const NamelistGroup*> Namelist::Groups(const std::string& name) const
{
    const std::string u = Upper(name);
    std::vector<const NamelistGroup*> out;
    for (const auto& g : groups_) {
        if (Upper(g.Name()) == u) out.push_back(&g);
    }
    return out;
}

}  // namespace common
}  // namespace FElib
