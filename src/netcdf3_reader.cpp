#include "netcdf3_reader.hpp"

#include <zlib.h>

#include <algorithm>
#include <cmath>
#include <cstring>

namespace {

constexpr uint32_t kNcAbsent = 0u;
constexpr uint32_t kNcDimension = 10u;
constexpr uint32_t kNcVariable = 11u;
constexpr uint32_t kNcAttribute = 12u;
constexpr uint32_t kNcStreaming = 0xFFFFFFFFu;
constexpr size_t kMaxInflatedBytes = 1024u * 1024u * 1024u; // 1 GiB safety cap

uint16_t readBE16(const uint8_t *p) {
    return static_cast<uint16_t>((static_cast<uint16_t>(p[0]) << 8) |
                                 static_cast<uint16_t>(p[1]));
}

uint32_t readBE32(const uint8_t *p) {
    return (static_cast<uint32_t>(p[0]) << 24) |
           (static_cast<uint32_t>(p[1]) << 16) |
           (static_cast<uint32_t>(p[2]) << 8) |
           static_cast<uint32_t>(p[3]);
}

uint64_t readBE64(const uint8_t *p) {
    return (static_cast<uint64_t>(readBE32(p)) << 32) |
           static_cast<uint64_t>(readBE32(p + 4));
}

float readBEFloat(const uint8_t *p) {
    const uint32_t u = readBE32(p);
    float f = 0.0f;
    std::memcpy(&f, &u, sizeof(f));
    return f;
}

double readBEDouble(const uint8_t *p) {
    const uint64_t u = readBE64(p);
    double d = 0.0;
    std::memcpy(&d, &u, sizeof(d));
    return d;
}

struct Cursor {
    const uint8_t *data{nullptr};
    size_t size{0};
    size_t pos{0};

    bool has(size_t n) const { return n <= size && pos <= size - n; }

    bool readU32(uint32_t &out) {
        if (!has(4)) return false;
        out = readBE32(data + pos);
        pos += 4;
        return true;
    }

    bool readU64(uint64_t &out) {
        if (!has(8)) return false;
        out = readBE64(data + pos);
        pos += 8;
        return true;
    }

    bool readString(std::string &out) {
        uint32_t len = 0;
        if (!readU32(len)) return false;
        const uint64_t padded = (static_cast<uint64_t>(len) + 3u) & ~uint64_t{3u};
        if (padded > size || !has(static_cast<size_t>(padded))) return false;
        out.assign(reinterpret_cast<const char *>(data + pos), len);
        pos += static_cast<size_t>(padded);
        return true;
    }

    bool skip(uint64_t n) {
        if (n > size || !has(static_cast<size_t>(n))) return false;
        pos += static_cast<size_t>(n);
        return true;
    }
};

bool validNcType(uint32_t t) { return t >= 1u && t <= 6u; }

size_t ncTypeSize(uint32_t t) {
    switch (t) {
    case 1u: return 1; // NC_BYTE
    case 2u: return 1; // NC_CHAR
    case 3u: return 2; // NC_SHORT
    case 4u: return 4; // NC_INT
    case 5u: return 4; // NC_FLOAT
    case 6u: return 8; // NC_DOUBLE
    default: return 0;
    }
}

bool parseAttrList(Cursor &c, std::optional<double> *outFillValue) {
    uint32_t tag = 0;
    uint32_t nelems = 0;
    if (!c.readU32(tag) || !c.readU32(nelems)) return false;
    if (tag == kNcAbsent) {
        return nelems == 0;
    }
    if (tag != kNcAttribute) return false;

    for (uint32_t i = 0; i < nelems; ++i) {
        std::string name;
        uint32_t type = 0;
        uint32_t count = 0;
        if (!c.readString(name) || !c.readU32(type) || !c.readU32(count)) {
            return false;
        }
        if (!validNcType(type)) return false;
        const uint64_t rawBytes =
            static_cast<uint64_t>(count) * ncTypeSize(type);
        const uint64_t paddedBytes = (rawBytes + 3u) & ~uint64_t{3u};
        if (paddedBytes > c.size || !c.has(static_cast<size_t>(paddedBytes))) {
            return false;
        }

        if (outFillValue && count == 1 &&
            (name == "_FillValue" || name == "missing_value")) {
            const uint8_t *p = c.data + c.pos;
            switch (type) {
            case 1u:
                *outFillValue = static_cast<double>(static_cast<int8_t>(p[0]));
                break;
            case 3u:
                *outFillValue =
                    static_cast<double>(static_cast<int16_t>(readBE16(p)));
                break;
            case 4u:
                *outFillValue =
                    static_cast<double>(static_cast<int32_t>(readBE32(p)));
                break;
            case 5u:
                *outFillValue = static_cast<double>(readBEFloat(p));
                break;
            case 6u:
                *outFillValue = readBEDouble(p);
                break;
            default:
                break;
            }
        }

        c.pos += static_cast<size_t>(paddedBytes);
    }
    return true;
}

} // namespace

size_t Netcdf3Reader::typeSize(Nc3Type t) {
    return ncTypeSize(static_cast<uint32_t>(t));
}

bool Netcdf3Reader::gunzipBuffer(const uint8_t *src, size_t srcLen,
                                 std::vector<uint8_t> &dst) {
    dst.clear();
    if (!src || srcLen < 2) return false;

    z_stream zs{};
    if (inflateInit2(&zs, 16 + MAX_WBITS) != Z_OK) {
        return false;
    }

    zs.next_in = const_cast<Bytef *>(reinterpret_cast<const Bytef *>(src));
    zs.avail_in = static_cast<uInt>(srcLen);

    // Heuristic pre-allocation (MADIS NetCDF-3 gzip ratio is ~10-14x).
    dst.reserve(std::min<size_t>(srcLen * 12u, 512u * 1024u * 1024u));

    uint8_t chunk[65536];
    int ret = Z_OK;
    while (ret == Z_OK) {
        zs.next_out = chunk;
        zs.avail_out = sizeof(chunk);
        ret = inflate(&zs, Z_NO_FLUSH);
        if (ret != Z_OK && ret != Z_STREAM_END) {
            inflateEnd(&zs);
            dst.clear();
            return false;
        }
        const size_t produced = sizeof(chunk) - zs.avail_out;
        if (dst.size() + produced > kMaxInflatedBytes) {
            inflateEnd(&zs);
            dst.clear();
            return false;
        }
        dst.insert(dst.end(), chunk, chunk + produced);
    }

    inflateEnd(&zs);
    return ret == Z_STREAM_END && !dst.empty();
}

bool Netcdf3Reader::openBuffer(const uint8_t *data, size_t size) {
    buf_.clear();
    dims_.clear();
    vars_.clear();
    varIndex_.clear();
    numRecs_ = 0;
    recordStride_ = 0;
    is64Bit_ = false;

    if (!data || size < 8) return false;

    // Auto-detect gzip stream (magic 0x1F 0x8B) and inflate in RAM.
    if (data[0] == 0x1Fu && data[1] == 0x8Bu) {
        if (!gunzipBuffer(data, size, buf_)) return false;
    } else {
        buf_.assign(data, data + size);
    }

    return parseHeader();
}

bool Netcdf3Reader::parseHeader() {
    if (buf_.size() < 8) return false;
    if (buf_[0] != 'C' || buf_[1] != 'D' || buf_[2] != 'F') return false;
    if (buf_[3] == 0x01u) {
        is64Bit_ = false;
    } else if (buf_[3] == 0x02u) {
        is64Bit_ = true;
    } else {
        return false;
    }

    Cursor c{buf_.data(), buf_.size(), 4};
    if (!c.readU32(numRecs_)) return false;

    // 1. Dimensions
    {
        uint32_t tag = 0;
        uint32_t ndims = 0;
        if (!c.readU32(tag) || !c.readU32(ndims)) return false;
        if (tag == kNcDimension) {
            dims_.reserve(ndims);
            for (uint32_t i = 0; i < ndims; ++i) {
                Nc3Dim d;
                if (!c.readString(d.name) || !c.readU32(d.length)) return false;
                dims_.push_back(std::move(d));
            }
        } else if (tag != kNcAbsent || ndims != 0) {
            return false;
        }
    }

    // 2. Global attributes
    if (!parseAttrList(c, nullptr)) return false;

    // 3. Variables
    uint32_t recordVarCount = 0;
    uint64_t firstRecordBegin = UINT64_MAX;
    {
        uint32_t tag = 0;
        uint32_t nvars = 0;
        if (!c.readU32(tag) || !c.readU32(nvars)) return false;
        if (tag == kNcVariable) {
            vars_.reserve(nvars);
            varIndex_.reserve(nvars);
            for (uint32_t i = 0; i < nvars; ++i) {
                Nc3Var v;
                uint32_t nd = 0;
                if (!c.readString(v.name) || !c.readU32(nd)) return false;
                v.dimIds.resize(nd);
                for (uint32_t d = 0; d < nd; ++d) {
                    if (!c.readU32(v.dimIds[d])) return false;
                    if (v.dimIds[d] >= dims_.size()) return false;
                }
                if (!parseAttrList(c, &v.fillValue)) return false;

                uint32_t vtype = 0;
                if (!c.readU32(vtype) || !validNcType(vtype)) return false;
                v.type = static_cast<Nc3Type>(vtype);

                if (!c.readU32(v.vsize)) return false;
                if (is64Bit_) {
                    if (!c.readU64(v.begin)) return false;
                } else {
                    uint32_t b32 = 0;
                    if (!c.readU32(b32)) return false;
                    v.begin = b32;
                }

                // Determine record vs non-record and elements per record.
                uint64_t elems = 1;
                if (!v.dimIds.empty() && dims_[v.dimIds[0]].length == 0) {
                    v.isRecord = true;
                    ++recordVarCount;
                    if (v.begin < firstRecordBegin) firstRecordBegin = v.begin;
                    for (size_t d = 1; d < v.dimIds.size(); ++d) {
                        elems *= dims_[v.dimIds[d]].length;
                    }
                } else {
                    v.isRecord = false;
                    for (uint32_t did : v.dimIds) {
                        elems *= dims_[did].length;
                    }
                }
                v.elemsPerRecord = elems;

                const size_t idx = vars_.size();
                varIndex_[v.name] = idx;
                vars_.push_back(std::move(v));
            }
        } else if (tag != kNcAbsent || nvars != 0) {
            return false;
        }
    }

    // 4. Compute record stride across all record variables.
    recordStride_ = 0;
    for (const Nc3Var &v : vars_) {
        if (!v.isRecord) continue;
        const uint64_t rawSlice = v.elemsPerRecord * typeSize(v.type);
        if (recordVarCount == 1) {
            // NetCDF-3 spec special case: single record variable of byte/char/short
            // is not padded to a 4-byte boundary.
            recordStride_ += rawSlice;
        } else {
            const uint64_t paddedSlice = pad4(rawSlice);
            recordStride_ +=
                (v.vsize != kNcStreaming && v.vsize >= paddedSlice)
                    ? static_cast<uint64_t>(v.vsize)
                    : paddedSlice;
        }
    }

    // Handle streaming numrecs == 0xFFFFFFFF if encountered.
    if (numRecs_ == kNcStreaming) {
        if (recordStride_ > 0 && firstRecordBegin < buf_.size()) {
            numRecs_ = static_cast<uint32_t>(
                (buf_.size() - firstRecordBegin) / recordStride_);
        } else {
            numRecs_ = 0;
        }
    }

    return true;
}

bool Netcdf3Reader::hasVariable(const std::string &varName) const {
    return varIndex_.find(varName) != varIndex_.end();
}

const Nc3Var *Netcdf3Reader::findVariable(const std::string &varName) const {
    auto it = varIndex_.find(varName);
    if (it == varIndex_.end()) return nullptr;
    return &vars_[it->second];
}

uint64_t Netcdf3Reader::recordOffset(const Nc3Var &var, size_t recIdx) const {
    if (var.isRecord) {
        return var.begin + static_cast<uint64_t>(recIdx) * recordStride_;
    }
    return var.begin +
           static_cast<uint64_t>(recIdx) * var.elemsPerRecord *
               typeSize(var.type);
}

std::optional<float> Netcdf3Reader::readRecordFloat(const Nc3Var &var,
                                                    size_t recIdx) const {
    if (var.isRecord && recIdx >= numRecs_) return std::nullopt;
    const uint64_t off = recordOffset(var, recIdx);
    const size_t tsz = typeSize(var.type);
    if (off + tsz > buf_.size()) return std::nullopt;

    const uint8_t *p = buf_.data() + off;
    auto isFill = [&](double val) -> bool {
        if (!var.fillValue.has_value()) return false;
        const double fv = *var.fillValue;
        return std::abs(val - fv) <= 1e-6 * std::max(1.0, std::abs(fv));
    };
    switch (var.type) {
    case Nc3Type::Float: {
        const float f = readBEFloat(p);
        return (std::isfinite(f) && !isFill(static_cast<double>(f)))
                   ? std::optional<float>(f)
                   : std::nullopt;
    }
    case Nc3Type::Double: {
        const double d = readBEDouble(p);
        return (std::isfinite(d) && !isFill(d))
                   ? std::optional<float>(static_cast<float>(d))
                   : std::nullopt;
    }
    case Nc3Type::Int: {
        const float f = static_cast<float>(static_cast<int32_t>(readBE32(p)));
        return isFill(static_cast<double>(f)) ? std::nullopt
                                              : std::optional<float>(f);
    }
    case Nc3Type::Short: {
        const float f = static_cast<float>(static_cast<int16_t>(readBE16(p)));
        return isFill(static_cast<double>(f)) ? std::nullopt
                                              : std::optional<float>(f);
    }
    case Nc3Type::Byte: {
        const float f = static_cast<float>(static_cast<int8_t>(p[0]));
        return isFill(static_cast<double>(f)) ? std::nullopt
                                              : std::optional<float>(f);
    }
    case Nc3Type::Char:
        return std::nullopt;
    }
    return std::nullopt;
}

std::optional<double> Netcdf3Reader::readRecordDouble(const Nc3Var &var,
                                                      size_t recIdx) const {
    if (var.isRecord && recIdx >= numRecs_) return std::nullopt;
    const uint64_t off = recordOffset(var, recIdx);
    const size_t tsz = typeSize(var.type);
    if (off + tsz > buf_.size()) return std::nullopt;

    const uint8_t *p = buf_.data() + off;
    auto isFill = [&](double val) -> bool {
        if (!var.fillValue.has_value()) return false;
        const double fv = *var.fillValue;
        return std::abs(val - fv) <= 1e-6 * std::max(1.0, std::abs(fv));
    };
    switch (var.type) {
    case Nc3Type::Double: {
        const double d = readBEDouble(p);
        return (std::isfinite(d) && !isFill(d)) ? std::optional<double>(d)
                                              : std::nullopt;
    }
    case Nc3Type::Float: {
        const float f = readBEFloat(p);
        const double d = static_cast<double>(f);
        return (std::isfinite(f) && !isFill(d)) ? std::optional<double>(d)
                                              : std::nullopt;
    }
    case Nc3Type::Int: {
        const double d = static_cast<double>(static_cast<int32_t>(readBE32(p)));
        return isFill(d) ? std::nullopt : std::optional<double>(d);
    }
    case Nc3Type::Short: {
        const double d = static_cast<double>(static_cast<int16_t>(readBE16(p)));
        return isFill(d) ? std::nullopt : std::optional<double>(d);
    }
    case Nc3Type::Byte: {
        const double d = static_cast<double>(static_cast<int8_t>(p[0]));
        return isFill(d) ? std::nullopt : std::optional<double>(d);
    }
    case Nc3Type::Char:
        return std::nullopt;
    }
    return std::nullopt;
}

std::optional<int32_t> Netcdf3Reader::readRecordInt(const Nc3Var &var,
                                                    size_t recIdx) const {
    if (var.isRecord && recIdx >= numRecs_) return std::nullopt;
    const uint64_t off = recordOffset(var, recIdx);
    const size_t tsz = typeSize(var.type);
    if (off + tsz > buf_.size()) return std::nullopt;

    const uint8_t *p = buf_.data() + off;
    switch (var.type) {
    case Nc3Type::Int:
        return static_cast<int32_t>(readBE32(p));
    case Nc3Type::Short:
        return static_cast<int32_t>(static_cast<int16_t>(readBE16(p)));
    case Nc3Type::Byte:
        return static_cast<int32_t>(static_cast<int8_t>(p[0]));
    default:
        return std::nullopt;
    }
}

std::optional<std::string> Netcdf3Reader::readRecordString(const Nc3Var &var,
                                                           size_t recIdx) const {
    if (var.type != Nc3Type::Char && var.type != Nc3Type::Byte) {
        return std::nullopt;
    }
    if (var.isRecord && recIdx >= numRecs_) return std::nullopt;
    const uint64_t off = recordOffset(var, recIdx);
    const uint64_t len = var.elemsPerRecord;
    if (off + len > buf_.size()) return std::nullopt;

    const char *p = reinterpret_cast<const char *>(buf_.data() + off);
    size_t actualLen = 0;
    while (actualLen < len && p[actualLen] != '\0') {
        ++actualLen;
    }
    while (actualLen > 0 &&
           (p[actualLen - 1] == ' ' || p[actualLen - 1] == '\t' ||
            p[actualLen - 1] == '\r' || p[actualLen - 1] == '\n')) {
        --actualLen;
    }
    size_t start = 0;
    while (start < actualLen &&
           (p[start] == ' ' || p[start] == '\t')) {
        ++start;
    }
    return std::string(p + start, actualLen - start);
}

std::optional<char> Netcdf3Reader::readRecordByte(const Nc3Var &var,
                                                  size_t recIdx) const {
    if (var.type != Nc3Type::Char && var.type != Nc3Type::Byte) {
        return std::nullopt;
    }
    if (var.isRecord && recIdx >= numRecs_) return std::nullopt;
    const uint64_t off = recordOffset(var, recIdx);
    if (off + 1 > buf_.size()) return std::nullopt;
    return static_cast<char>(buf_[off]);
}

std::optional<float> Netcdf3Reader::readRecordFloat(const std::string &varName,
                                                    size_t recIdx) const {
    const Nc3Var *v = findVariable(varName);
    return v ? readRecordFloat(*v, recIdx) : std::nullopt;
}

std::optional<double> Netcdf3Reader::readRecordDouble(
    const std::string &varName, size_t recIdx) const {
    const Nc3Var *v = findVariable(varName);
    return v ? readRecordDouble(*v, recIdx) : std::nullopt;
}

std::optional<int32_t> Netcdf3Reader::readRecordInt(const std::string &varName,
                                                    size_t recIdx) const {
    const Nc3Var *v = findVariable(varName);
    return v ? readRecordInt(*v, recIdx) : std::nullopt;
}

std::optional<std::string> Netcdf3Reader::readRecordString(
    const std::string &varName, size_t recIdx) const {
    const Nc3Var *v = findVariable(varName);
    return v ? readRecordString(*v, recIdx) : std::nullopt;
}

std::optional<char> Netcdf3Reader::readRecordByte(const std::string &varName,
                                                  size_t recIdx) const {
    const Nc3Var *v = findVariable(varName);
    return v ? readRecordByte(*v, recIdx) : std::nullopt;
}
