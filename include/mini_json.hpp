#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <variant>
#include <vector>

namespace mini_json {

struct JsonValue {
    using Array = std::vector<JsonValue>;
    using Object = std::unordered_map<std::string, JsonValue>;

    std::variant<std::nullptr_t, bool, double, std::string, Array, Object> data{
        nullptr};

    bool isNull() const { return std::holds_alternative<std::nullptr_t>(data); }
    bool isBool() const { return std::holds_alternative<bool>(data); }
    bool isNumber() const { return std::holds_alternative<double>(data); }
    bool isString() const { return std::holds_alternative<std::string>(data); }
    bool isArray() const { return std::holds_alternative<Array>(data); }
    bool isObject() const { return std::holds_alternative<Object>(data); }

    bool asBool(bool fallback = false) const {
        if (const auto *b = std::get_if<bool>(&data)) return *b;
        return fallback;
    }

    double asDouble(double fallback = 0.0) const {
        if (const auto *d = std::get_if<double>(&data)) return *d;
        if (const auto *s = std::get_if<std::string>(&data)) {
            try {
                size_t idx = 0;
                double v = std::stod(*s, &idx);
                if (idx > 0) return v;
            } catch (...) {
            }
        }
        return fallback;
    }

    int64_t asInt64(int64_t fallback = 0) const {
        if (const auto *d = std::get_if<double>(&data)) {
            return static_cast<int64_t>(*d);
        }
        if (const auto *s = std::get_if<std::string>(&data)) {
            try {
                size_t idx = 0;
                long long v = std::stoll(*s, &idx);
                if (idx > 0) return static_cast<int64_t>(v);
            } catch (...) {
            }
        }
        return fallback;
    }

    const std::string &asString() const {
        static const std::string kEmpty;
        if (const auto *s = std::get_if<std::string>(&data)) return *s;
        return kEmpty;
    }

    const Array *asArray() const { return std::get_if<Array>(&data); }
    const Object *asObject() const { return std::get_if<Object>(&data); }

    const JsonValue *field(const std::string &key) const {
        const auto *obj = asObject();
        if (!obj) return nullptr;
        const auto it = obj->find(key);
        return (it != obj->end()) ? &it->second : nullptr;
    }

    // Traverses dot-separated keys, e.g. "properties.parameterId" or "0.lat".
    const JsonValue *atPath(const std::string &dotPath) const;
};

bool parseJson(const std::string &src, JsonValue &out);

} // namespace mini_json
