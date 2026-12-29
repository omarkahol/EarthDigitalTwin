#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

enum class Nc3Type : uint32_t {
    Byte = 1,   // NC_BYTE (int8_t)
    Char = 2,   // NC_CHAR (char)
    Short = 3,  // NC_SHORT (int16_t)
    Int = 4,    // NC_INT (int32_t)
    Float = 5,  // NC_FLOAT (float)
    Double = 6  // NC_DOUBLE (double)
};

struct Nc3Dim {
    std::string name;
    uint32_t length{0}; // 0 indicates unlimited (record) dimension
};

struct Nc3Var {
    std::string name;
    std::vector<uint32_t> dimIds;
    Nc3Type type{Nc3Type::Float};
    uint32_t vsize{0};
    uint64_t begin{0};
    bool isRecord{false};
    uint64_t elemsPerRecord{1}; // product of non-record dimension lengths
    std::optional<double> fillValue;
};

// Pure C++20 zero-dependency NetCDF-3 Classic (CDF\x01) and 64-bit Offset
// (CDF\x02) reader with transparent in-RAM zlib gzip inflation.
class Netcdf3Reader {
  public:
    Netcdf3Reader() = default;

    // Opens a raw NetCDF-3 buffer or a gzip-compressed (.gz) NetCDF-3 buffer.
    // Returns true on valid CDF\x01 / CDF\x02 header parse.
    bool openBuffer(const uint8_t *data, size_t size);
    bool openBuffer(const std::string &bytes) {
        return openBuffer(reinterpret_cast<const uint8_t *>(bytes.data()),
                          bytes.size());
    }

    // Utility: inflates a gzip buffer in RAM using zlib.
    static bool gunzipBuffer(const uint8_t *src, size_t srcLen,
                             std::vector<uint8_t> &dst);

    uint32_t numRecords() const { return numRecs_; }
    uint64_t recordStride() const { return recordStride_; }
    const std::vector<Nc3Dim> &dimensions() const { return dims_; }
    const std::vector<Nc3Var> &variables() const { return vars_; }

    bool hasVariable(const std::string &varName) const;
    const Nc3Var *findVariable(const std::string &varName) const;

    // Record accessors by variable name.
    std::optional<float> readRecordFloat(const std::string &varName,
                                         size_t recIdx) const;
    std::optional<double> readRecordDouble(const std::string &varName,
                                           size_t recIdx) const;
    std::optional<int32_t> readRecordInt(const std::string &varName,
                                         size_t recIdx) const;
    std::optional<std::string> readRecordString(const std::string &varName,
                                                size_t recIdx) const;
    std::optional<char> readRecordByte(const std::string &varName,
                                       size_t recIdx) const;

    // Fast record accessors using a pre-resolved Nc3Var pointer.
    std::optional<float> readRecordFloat(const Nc3Var &var,
                                         size_t recIdx) const;
    std::optional<double> readRecordDouble(const Nc3Var &var,
                                           size_t recIdx) const;
    std::optional<int32_t> readRecordInt(const Nc3Var &var,
                                         size_t recIdx) const;
    std::optional<std::string> readRecordString(const Nc3Var &var,
                                                size_t recIdx) const;
    std::optional<char> readRecordByte(const Nc3Var &var,
                                       size_t recIdx) const;

  private:
    static size_t typeSize(Nc3Type t);
    static uint64_t pad4(uint64_t n) { return (n + 3u) & ~uint64_t{3u}; }

    bool parseHeader();
    uint64_t recordOffset(const Nc3Var &var, size_t recIdx) const;

    std::vector<uint8_t> buf_;
    uint32_t numRecs_{0};
    uint64_t recordStride_{0};
    bool is64Bit_{false};
    std::vector<Nc3Dim> dims_;
    std::vector<Nc3Var> vars_;
    std::unordered_map<std::string, size_t> varIndex_;
};
