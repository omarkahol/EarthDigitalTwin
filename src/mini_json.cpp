#include "mini_json.hpp"

#include <cstdlib>

namespace mini_json {

namespace {

class Parser {
  public:
    explicit Parser(const std::string &src) : src_(src) {}

    bool parse(JsonValue &out) {
        skipWs();
        if (!parseValue(out, 0)) return false;
        skipWs();
        return true;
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
                    if (pos_ + 4 > src_.size()) return false;
                    unsigned int cp = 0;
                    for (int i = 0; i < 4; ++i) {
                        const char h = src_[pos_++];
                        cp <<= 4;
                        if (h >= '0' && h <= '9')
                            cp |= static_cast<unsigned int>(h - '0');
                        else if (h >= 'a' && h <= 'f')
                            cp |= static_cast<unsigned int>(h - 'a' + 10);
                        else if (h >= 'A' && h <= 'F')
                            cp |= static_cast<unsigned int>(h - 'A' + 10);
                        else
                            return false;
                    }
                    out.push_back(cp < 0x80 ? static_cast<char>(cp) : '?');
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
        const char *start = src_.c_str() + pos_;
        char *end = nullptr;
        const double val = std::strtod(start, &end);
        if (end == start) return false;
        pos_ = static_cast<size_t>(end - src_.c_str());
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
            obj.emplace(std::move(key), std::move(val));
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
