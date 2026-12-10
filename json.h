#pragma once

// A small JSON value: enough to read the marker library's tables and to write
// the reports of a run. Objects keep the order in which members were added.
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace rabbit_tree { namespace json {

class Value {
public:
    enum Kind { Null, Bool, Integer, Real, String, Array, Object };
    Value() = default;
    Value(bool value) : kind_(Bool), flag_(value) {}
    template<class T, typename std::enable_if<std::is_integral<T>::value && !std::is_same<T, bool>::value, int>::type = 0>
    Value(T value) : kind_(Integer), integer_(static_cast<long long>(value)) {}
    Value(double value) : kind_(Real), real_(value) {}
    Value(const char* value) : kind_(String), text_(value) {}
    Value(std::string value) : kind_(String), text_(std::move(value)) {}
    static Value array() { Value v; v.kind_ = Array; return v; }
    static Value object() { Value v; v.kind_ = Object; return v; }
    template<class T> static Value list(const std::vector<T>& items) { Value v = array(); for (const auto& item : items) v.push(Value(item)); return v; }

    Kind kind() const { return kind_; }
    bool is_null() const { return kind_ == Null; }
    bool boolean() const { need(Bool); return flag_; }
    long long integer() const { need(Integer); return integer_; }
    double number() const { if (kind_ == Integer) return double(integer_); need(Real); return real_; }
    const std::string& text() const { need(String); return text_; }
    const std::vector<Value>& items() const { need(Array); return items_; }
    const std::vector<std::pair<std::string, Value>>& members() const { need(Object); return members_; }

    Value& push(Value value) { need(Array); items_.push_back(std::move(value)); return items_.back(); }
    // Adds a member, or replaces the one of that name.
    Value& set(const std::string& key, Value value) {
        need(Object);
        for (auto& member : members_) if (member.first == key) { member.second = std::move(value); return member.second; }
        members_.emplace_back(key, std::move(value));
        return members_.back().second;
    }
    // Adds a member whose name the object is known not to hold yet.
    Value& add(const std::string& key, Value value) { need(Object); members_.emplace_back(key, std::move(value)); return members_.back().second; }
    const Value* find(const std::string& key) const {
        need(Object);
        for (const auto& member : members_) if (member.first == key) return &member.second;
        return nullptr;
    }
    const Value& at(const std::string& key) const {
        const Value* found = find(key);
        if (!found) throw std::runtime_error("Missing JSON member: " + key);
        return *found;
    }

private:
    Kind kind_ = Null;
    bool flag_ = false;
    long long integer_ = 0;
    double real_ = 0;
    std::string text_;
    std::vector<Value> items_;
    std::vector<std::pair<std::string, Value>> members_;
    void need(Kind kind) const { if (kind_ != kind) throw std::runtime_error("Unexpected JSON value type"); }
};

namespace detail {

inline void quote(const std::string& text, std::string& out) {
    out.push_back('"');
    for (unsigned char c : text) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) { char buffer[8]; std::snprintf(buffer, sizeof buffer, "\\u%04x", c); out += buffer; }
                else out.push_back(char(c));
        }
    }
    out.push_back('"');
}

// The shortest of 15, 16 or 17 significant digits that reads back as the same double.
inline void real(double value, std::string& out) {
    if (!std::isfinite(value)) throw std::runtime_error("JSON cannot hold a non-finite number");
    char buffer[40];
    for (int digits = 15; digits <= 17; ++digits) {
        std::snprintf(buffer, sizeof buffer, "%.*g", digits, value);
        if (digits == 17 || std::strtod(buffer, nullptr) == value) break;
    }
    out += buffer;
    if (!std::strpbrk(buffer, ".eEn")) out += ".0";
}

inline void write(const Value& v, int indent, int depth, std::string& out) {
    auto line = [&](int level) { if (indent >= 0) { out.push_back('\n'); out.append(size_t(indent) * size_t(level), ' '); } };
    switch (v.kind()) {
        case Value::Null: out += "null"; break;
        case Value::Bool: out += v.boolean() ? "true" : "false"; break;
        case Value::Integer: out += std::to_string(v.integer()); break;
        case Value::Real: real(v.number(), out); break;
        case Value::String: quote(v.text(), out); break;
        case Value::Array: {
            if (v.items().empty()) { out += "[]"; break; }
            out.push_back('[');
            for (size_t i = 0; i < v.items().size(); ++i) {
                if (i) out += indent >= 0 ? "," : ", ";
                line(depth + 1); write(v.items()[i], indent, depth + 1, out);
            }
            line(depth); out.push_back(']');
            break;
        }
        case Value::Object: {
            if (v.members().empty()) { out += "{}"; break; }
            out.push_back('{');
            for (size_t i = 0; i < v.members().size(); ++i) {
                if (i) out += indent >= 0 ? "," : ", ";
                line(depth + 1); quote(v.members()[i].first, out); out += ": ";
                write(v.members()[i].second, indent, depth + 1, out);
            }
            line(depth); out.push_back('}');
            break;
        }
    }
}

class Parser {
    const std::string& text_;
    size_t at_ = 0;
    [[noreturn]] void fail(const char* what) const { throw std::runtime_error(std::string("Malformed JSON: ") + what + " at byte " + std::to_string(at_)); }
    void space() { while (at_ < text_.size() && (text_[at_] == ' ' || text_[at_] == '\n' || text_[at_] == '\t' || text_[at_] == '\r')) ++at_; }
    bool take(char c) { space(); if (at_ < text_.size() && text_[at_] == c) { ++at_; return true; } return false; }
    void word(const char* expected) {
        const size_t n = std::strlen(expected);
        if (text_.compare(at_, n, expected) != 0) fail("unknown literal");
        at_ += n;
    }
    static void utf8(unsigned code, std::string& out) {
        if (code < 0x80) out.push_back(char(code));
        else if (code < 0x800) { out.push_back(char(0xc0 | (code >> 6))); out.push_back(char(0x80 | (code & 0x3f))); }
        else if (code < 0x10000) { out.push_back(char(0xe0 | (code >> 12))); out.push_back(char(0x80 | ((code >> 6) & 0x3f))); out.push_back(char(0x80 | (code & 0x3f))); }
        else { out.push_back(char(0xf0 | (code >> 18))); out.push_back(char(0x80 | ((code >> 12) & 0x3f)));
               out.push_back(char(0x80 | ((code >> 6) & 0x3f))); out.push_back(char(0x80 | (code & 0x3f))); }
    }
    unsigned hex4() {
        if (at_ + 4 > text_.size()) fail("short escape");
        unsigned code = 0;
        for (int i = 0; i < 4; ++i) {
            const char c = text_[at_++]; code <<= 4;
            if (c >= '0' && c <= '9') code |= unsigned(c - '0');
            else if (c >= 'a' && c <= 'f') code |= unsigned(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') code |= unsigned(c - 'A' + 10);
            else fail("bad escape");
        }
        return code;
    }
    std::string string() {
        std::string out;
        for (;;) {
            if (at_ >= text_.size()) fail("unterminated string");
            const char c = text_[at_++];
            if (c == '"') return out;
            if (c != '\\') { out.push_back(c); continue; }
            if (at_ >= text_.size()) fail("unterminated escape");
            const char e = text_[at_++];
            switch (e) {
                case '"': case '\\': case '/': out.push_back(e); break;
                case 'n': out.push_back('\n'); break;
                case 't': out.push_back('\t'); break;
                case 'r': out.push_back('\r'); break;
                case 'b': out.push_back('\b'); break;
                case 'f': out.push_back('\f'); break;
                case 'u': {
                    unsigned code = hex4();
                    if (code >= 0xd800 && code < 0xdc00 && text_.compare(at_, 2, "\\u") == 0) {
                        at_ += 2; const unsigned low = hex4();
                        if (low < 0xdc00 || low > 0xdfff) fail("bad surrogate pair");
                        code = 0x10000 + ((code - 0xd800) << 10) + (low - 0xdc00);
                    }
                    utf8(code, out); break;
                }
                default: fail("unknown escape");
            }
        }
    }
    Value number() {
        const size_t begin = at_;
        bool real = false;
        if (at_ < text_.size() && text_[at_] == '-') ++at_;
        while (at_ < text_.size() && (std::isdigit(static_cast<unsigned char>(text_[at_])) || text_[at_] == '.' || text_[at_] == 'e' ||
                                      text_[at_] == 'E' || text_[at_] == '+' || text_[at_] == '-')) {
            real = real || text_[at_] == '.' || text_[at_] == 'e' || text_[at_] == 'E';
            ++at_;
        }
        const std::string token = text_.substr(begin, at_ - begin);
        if (token.empty() || token == "-") fail("number expected");
        char* end = nullptr;
        if (!real) {
            errno = 0;
            const long long value = std::strtoll(token.c_str(), &end, 10);
            if (!*end && errno == 0) return Value(value);
        }
        const double value = std::strtod(token.c_str(), &end);
        if (*end) fail("bad number");
        return Value(value);
    }
public:
    explicit Parser(const std::string& text) : text_(text) {}
    Value value() {
        space();
        if (at_ >= text_.size()) fail("value expected");
        const char c = text_[at_];
        if (c == '{') {
            ++at_; Value object = Value::object();
            if (take('}')) return object;
            for (;;) {
                if (!take('"')) fail("member name expected");
                std::string key = string();
                if (!take(':')) fail("':' expected");
                object.set(key, value());
                if (take(',')) continue;
                if (take('}')) return object;
                fail("',' or '}' expected");
            }
        }
        if (c == '[') {
            ++at_; Value array = Value::array();
            if (take(']')) return array;
            for (;;) {
                array.push(value());
                if (take(',')) continue;
                if (take(']')) return array;
                fail("',' or ']' expected");
            }
        }
        if (c == '"') { ++at_; return Value(string()); }
        if (c == 't') { word("true"); return Value(true); }
        if (c == 'f') { word("false"); return Value(false); }
        if (c == 'n') { word("null"); return Value(); }
        return number();
    }
    void finish() { space(); if (at_ != text_.size()) fail("trailing text"); }
};

}  // namespace detail

inline Value parse(const std::string& text) {
    detail::Parser parser(text);
    Value value = parser.value();
    parser.finish();
    return value;
}

// indent < 0: one line. Otherwise that many spaces per level.
inline std::string dump(const Value& value, int indent = -1) {
    std::string out;
    detail::write(value, indent, 0, out);
    return out;
}

inline std::string read_file(const std::string& path) {
    std::string text;
    FILE* file = std::fopen(path.c_str(), "rb");
    if (!file) throw std::runtime_error("Cannot open " + path);
    char buffer[1 << 16];
    size_t got;
    while ((got = std::fread(buffer, 1, sizeof buffer, file)) > 0) text.append(buffer, got);
    const bool failed = std::ferror(file);
    std::fclose(file);
    if (failed) throw std::runtime_error("Cannot read " + path);
    return text;
}

// Whole files only: written beside the target and renamed over it.
inline void write_file(const std::string& path, const std::string& text) {
    const std::string pending = path + ".tmp";
    FILE* file = std::fopen(pending.c_str(), "wb");
    if (!file) throw std::runtime_error("Cannot create " + path);
    const bool good = std::fwrite(text.data(), 1, text.size(), file) == text.size();
    if (std::fclose(file) != 0 || !good || std::rename(pending.c_str(), path.c_str()) != 0) throw std::runtime_error("Cannot write " + path);
}

inline void put(const std::string& path, const Value& value) { write_file(path, dump(value, 2) + "\n"); }

}}  // namespace rabbit_tree::json
