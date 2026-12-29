#include "mini_json.hpp"

#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdlib>

namespace mini_json {

namespace {

void appendUtf8(std::string &out, uint32_t cp) {
    if (cp <= 0x7Fu) {
        out.push_back(static_cast<char>(cp));
    } else if (cp <= 0x7FFu) {
        out.push_back(static_cast<char>(0xC0u | (cp >> 6)));
        out.push_back(static_cast<char>(0x80u | (cp & 0x3Fu)));
    } else if (cp <= 0xFFFFu) {
        out.push_back(static_cast<char>(0xE0u | (cp >> 12)));
        out.push_back(static_cast<char>(0x80u | ((cp >> 6) & 0x3Fu)));
        out.push_back(static_cast<char>(0x80u | (cp & 0x3Fu)));
    } else if (cp <= 0x10FFFFu) {
        out.push_back(static_cast<char>(0xF0u | (cp >> 18)));
        out.push_back(static_cast<char>(0x80u | ((cp >> 12) & 0x3Fu)));
        out.push_back(static_cast<char>(0x80u | ((cp >> 6) & 0x3Fu)));
        out.push_back(static_cast<char>(0x80u | (cp & 0x3Fu)));
    }
}

class Parser {
  public:
    explicit Parser(const std::string &src) : src_(src) {}

    bool parse(JsonValue &out) {
        skipWs();
        if (!parseValue(out, 0)) return false;
        skipWs();
        return pos_ == src_.size();
    }

  private:
    static constexpr int kMaxDepth = 64;

    void skipWs() {
        while (pos_ < src_.size()) {
            const char c = src_[pos_];
            if (c == ' ' || c == '\t' || c == '\r' || c == '\n') {
                ++pos_;
            } else {
                break;
            }
        }
    }

    bool parseValue(JsonValue &out, int depth) {
        if (depth > kMaxDepth) return false;
        skipWs();
        if (pos_ >= src_.size()) return false;
        const char c = src_[pos_];
        if (c == '{') return parseObject(out, depth + 1);
        if (c == '[') return parseArray(out, depth + 1);
        if (c == '"') {
            std::string s;
            if (!parseString(s)) return false;
            out.data = std::move(s);
            return true;
        }
        if (c == 't' && src_.compare(pos_, 4, "true") == 0) {
            pos_ += 4;
            out.data = true;
            return true;
        }
        if (c == 'f' && src_.compare(pos_, 5, "false") == 0) {
            pos_ += 5;
            out.data = false;
            return true;
        }
        if (c == 'n' && src_.compare(pos_, 4, "null") == 0) {
            pos_ += 4;
            out.data = nullptr;
            return true;
        }
        if (c == '-' || (c >= '0' && c <= '9')) {
            return parseNumber(out);
        }
        return false;
    }

    bool parseString(std::string &out) {
        if (pos_ >= src_.size() || src_[pos_] != '"') return false;
        ++pos_;
        out.clear();
        while (pos_ < src_.size()) {
            const char c = src_[pos_++];
            if (c == '"') return true;
            if (c == '\\') {
                if (pos_ >= src_.size()) return false;
                const char esc = src_[pos_++];
                switch (esc) {
                case '"':
                case '\\':
                case '/':
                    out.push_back(esc);
                    break;
                case 'b':
                    out.push_back('\b');
                    break;
                case 'f':
                    out.push_back('\f');
                    break;
                case 'n':
                    out.push_back('\n');
                    break;
                case 'r':
                    out.push_back('\r');
                    break;
                case 't':
                    out.push_back('\t');
                    break;
                case 'u': {
                    auto parseHex4 = [&](uint32_t &cpOut) -> bool {
                        if (pos_ + 4 > src_.size()) return false;
                        uint32_t cp = 0;
                        for (int i = 0; i < 4; ++i) {
                            const char h = src_[pos_++];
                            cp <<= 4;
                            if (h >= '0' && h <= '9')
                                cp |= static_cast<uint32_t>(h - '0');
                            else if (h >= 'a' && h <= 'f')
                                cp |= static_cast<uint32_t>(h - 'a' + 10);
                            else if (h >= 'A' && h <= 'F')
                                cp |= static_cast<uint32_t>(h - 'A' + 10);
                            else
                                return false;
                        }
                        cpOut = cp;
                        return true;
                    };
                    uint32_t cp = 0;
                    if (!parseHex4(cp)) return false;
                    if (cp >= 0xD800u && cp <= 0xDBFFu) {
                        // High surrogate must be followed by \uDC00..\uDFFF
                        if (pos_ + 2 > src_.size() || src_[pos_] != '\\' ||
                            src_[pos_ + 1] != 'u') {
                            return false;
                        }
                        pos_ += 2;
                        uint32_t low = 0;
                        if (!parseHex4(low) || low < 0xDC00u || low > 0xDFFFu) {
                            return false;
                        }
                        cp = 0x10000u + (((cp - 0xD800u) << 10) | (low - 0xDC00u));
                    } else if (cp >= 0xDC00u && cp <= 0xDFFFu) {
                        // Lone low surrogate is invalid
                        return false;
                    }
                    appendUtf8(out, cp);
                    break;
                }
                default:
                    return false;
                }
            } else {
                out.push_back(c);
            }
        }
        return false;
    }

    bool parseNumber(JsonValue &out) {
        size_t p = pos_;
        if (p < src_.size() && src_[p] == '-') ++p;
        if (p >= src_.size()) return false;
        if (src_[p] == '0') {
            ++p;
            if (p < src_.size() && src_[p] >= '0' && src_[p] <= '9') {
                return false; // Leading zero (e.g. 01) invalid in RFC 8259
            }
        } else if (src_[p] >= '1' && src_[p] <= '9') {
            while (p < src_.size() && src_[p] >= '0' && src_[p] <= '9') ++p;
        } else {
            return false;
        }
        if (p < src_.size() && src_[p] == '.') {
            ++p;
            if (p >= src_.size() || src_[p] < '0' || src_[p] > '9') {
                return false;
            }
            while (p < src_.size() && src_[p] >= '0' && src_[p] <= '9') ++p;
        }
        if (p < src_.size() && (src_[p] == 'e' || src_[p] == 'E')) {
            ++p;
            if (p < src_.size() && (src_[p] == '+' || src_[p] == '-')) ++p;
            if (p >= src_.size() || src_[p] < '0' || src_[p] > '9') {
                return false;
            }
            while (p < src_.size() && src_[p] >= '0' && src_[p] <= '9') ++p;
        }
        const std::string numStr = src_.substr(pos_, p - pos_);
        char *end = nullptr;
        errno = 0;
        const double val = std::strtod(numStr.c_str(), &end);
        if (end != numStr.c_str() + numStr.size() || !std::isfinite(val)) {
            return false;
        }
        pos_ = p;
        out.data = val;
        return true;
    }

    bool parseArray(JsonValue &out, int depth) {
        ++pos_; // '['
        JsonValue::Array arr;
        skipWs();
        if (pos_ < src_.size() && src_[pos_] == ']') {
            ++pos_;
            out.data = std::move(arr);
            return true;
        }
        while (pos_ < src_.size()) {
            JsonValue elem;
            if (!parseValue(elem, depth)) return false;
            arr.push_back(std::move(elem));
            skipWs();
            if (pos_ < src_.size() && src_[pos_] == ',') {
                ++pos_;
                continue;
            }
            if (pos_ < src_.size() && src_[pos_] == ']') {
                ++pos_;
                out.data = std::move(arr);
                return true;
            }
            return false;
        }
        return false;
    }

    bool parseObject(JsonValue &out, int depth) {
        ++pos_; // '{'
        JsonValue::Object obj;
        skipWs();
        if (pos_ < src_.size() && src_[pos_] == '}') {
            ++pos_;
            out.data = std::move(obj);
            return true;
        }
        while (pos_ < src_.size()) {
            skipWs();
            std::string key;
            if (!parseString(key)) return false;
            skipWs();
            if (pos_ >= src_.size() || src_[pos_] != ':') return false;
            ++pos_;
            JsonValue val;
            if (!parseValue(val, depth)) return false;
            obj[std::move(key)] = std::move(val);
            skipWs();
            if (pos_ < src_.size() && src_[pos_] == ',') {
                ++pos_;
                continue;
            }
            if (pos_ < src_.size() && src_[pos_] == '}') {
                ++pos_;
                out.data = std::move(obj);
                return true;
            }
            return false;
        }
        return false;
    }

    const std::string &src_;
    size_t pos_{0};
};

} // namespace

const JsonValue *JsonValue::atPath(const std::string &dotPath) const {
    if (dotPath.empty()) return this;
    const JsonValue *cur = this;
    size_t start = 0;
    while (start < dotPath.size() && cur != nullptr) {
        const size_t dot = dotPath.find('.', start);
        const std::string seg =
            (dot == std::string::npos)
                ? dotPath.substr(start)
                : dotPath.substr(start, dot - start);
        if (cur->isObject()) {
            cur = cur->field(seg);
        } else if (cur->isArray()) {
            const auto *arr = cur->asArray();
            try {
                size_t idx = std::stoull(seg);
                cur = (idx < arr->size()) ? &(*arr)[idx] : nullptr;
            } catch (...) {
                return nullptr;
            }
        } else {
            return nullptr;
        }
        if (dot == std::string::npos) break;
        start = dot + 1;
    }
    return cur;
}

bool parseJson(const std::string &src, JsonValue &out) {
    Parser p(src);
    return p.parse(out);
}

} // namespace mini_json
