#include "mvt.hpp"

#include <zlib.h>

#include <cmath>
#include <cstring>

namespace {

constexpr size_t kMaxMvtGunzipBytes = 16ULL * 1024ULL * 1024ULL; // 16 MiB

bool gunzipIfNeeded(const uint8_t *data, size_t size,
                    std::vector<uint8_t> &out) {
    if (size < 2 || data[0] != 0x1f || data[1] != 0x8b) {
        return false; // Not gzip
    }

    z_stream zs{};
    if (inflateInit2(&zs, 16 + MAX_WBITS) != Z_OK) {
        return false;
    }

    zs.next_in = const_cast<Bytef *>(data);
    zs.avail_in = static_cast<uInt>(size);

    out.clear();
    uint8_t buf[16384];
    int ret = Z_OK;
    while (ret == Z_OK) {
        zs.next_out = buf;
        zs.avail_out = sizeof(buf);
        ret = inflate(&zs, 0);
        const size_t produced = sizeof(buf) - zs.avail_out;
        if (produced > 0) {
            if (out.size() + produced > kMaxMvtGunzipBytes) {
                out.clear();
                inflateEnd(&zs);
                return false;
            }
            out.insert(out.end(), buf, buf + produced);
        }
    }

    inflateEnd(&zs);
    return ret == Z_STREAM_END;
}

struct ProtoReader {
    const uint8_t *cur;
    const uint8_t *end;

    bool eof() const { return cur >= end; }

    bool readVarint(uint64_t &out) {
        out = 0;
        unsigned shift = 0;
        while (cur < end && shift < 64) {
            const uint8_t b = *cur++;
            out |= static_cast<uint64_t>(b & 0x7Fu) << shift;
            if ((b & 0x80u) == 0) return true;
            shift += 7;
        }
        return false;
    }

    bool readBytes(const uint8_t *&ptr, size_t &len) {
        uint64_t n = 0;
        if (!readVarint(n) || n > static_cast<uint64_t>(end - cur)) {
            return false;
        }
        ptr = cur;
        len = static_cast<size_t>(n);
        cur += len;
        return true;
    }

    bool skipField(uint32_t wireType) {
        uint64_t dummy = 0;
        const uint8_t *p = nullptr;
        size_t len = 0;
        switch (wireType) {
        case 0: return readVarint(dummy);
        case 1:
            if (static_cast<size_t>(end - cur) < 8) return false;
            cur += 8;
            return true;
        case 2: return readBytes(p, len);
        case 5:
            if (cur + 4 > end) return false;
            cur += 4;
            return true;
        default: return false;
        }
    }
};

inline int32_t decodeZigZag32(uint32_t n) {
    return static_cast<int32_t>((n >> 1) ^ (~(n & 1u) + 1u));
}

inline int64_t decodeZigZag64(uint64_t n) {
    return static_cast<int64_t>((n >> 1) ^ (~(n & 1ull) + 1ull));
}

struct MvtValue {
    enum class Kind : uint8_t { None, String, Int, Double, Bool };
    Kind kind{Kind::None};
    std::string strVal;
    int64_t intVal{0};
    double doubleVal{0.0};
    bool boolVal{false};
};

MvtValue parseValue(const uint8_t *data, size_t size) {
    MvtValue v;
    ProtoReader r{data, data + size};
    while (!r.eof()) {
        uint64_t tag = 0;
        if (!r.readVarint(tag)) break;
        const uint32_t field = static_cast<uint32_t>(tag >> 3);
        const uint32_t wire = static_cast<uint32_t>(tag & 0x7u);

        if (field == 1 && wire == 2) {
            const uint8_t *p = nullptr;
            size_t len = 0;
            if (r.readBytes(p, len)) {
                v.kind = MvtValue::Kind::String;
                v.strVal.assign(reinterpret_cast<const char *>(p), len);
            }
        } else if (field == 2 && wire == 5 && r.cur + 4 <= r.end) {
            float f = 0.0f;
            std::memcpy(&f, r.cur, 4);
            r.cur += 4;
            v.kind = MvtValue::Kind::Double;
            v.doubleVal = f;
        } else if (field == 3 && wire == 1 && r.cur + 8 <= r.end) {
            double d = 0.0;
            std::memcpy(&d, r.cur, 8);
            r.cur += 8;
            v.kind = MvtValue::Kind::Double;
            v.doubleVal = d;
        } else if ((field == 4 || field == 5) && wire == 0) {
            uint64_t u = 0;
            if (r.readVarint(u)) {
                v.kind = MvtValue::Kind::Int;
                v.intVal = static_cast<int64_t>(u);
            }
        } else if (field == 6 && wire == 0) {
            uint64_t u = 0;
            if (r.readVarint(u)) {
                v.kind = MvtValue::Kind::Int;
                v.intVal = decodeZigZag64(u);
            }
        } else if (field == 7 && wire == 0) {
            uint64_t u = 0;
            if (r.readVarint(u)) {
                v.kind = MvtValue::Kind::Bool;
                v.boolVal = (u != 0);
            }
        } else {
            if (!r.skipField(wire)) break;
        }
    }
    return v;
}

double ringSignedArea(const MvtRing &ring) {
    if (ring.size() < 3) return 0.0;
    double area = 0.0;
    for (size_t i = 0; i < ring.size(); ++i) {
        const auto &a = ring[i];
        const auto &b = ring[(i + 1) % ring.size()];
        area += static_cast<double>(a.x) * b.y - static_cast<double>(b.x) * a.y;
    }
    return area * 0.5;
}

void decodeGeometry(const std::vector<uint32_t> &geom, MvtFeature::GeomType type,
                    float invExtent, MvtFeature &feat) {
    int64_t cx = 0;
    int64_t cy = 0;
    size_t i = 0;
    MvtRing currentRing;

    auto flushRing = [&]() {
        if (currentRing.empty()) return;
        if (type == MvtFeature::GeomType::LineString) {
            if (currentRing.size() >= 2) {
                feat.lines.push_back(std::move(currentRing));
            }
        } else if (type == MvtFeature::GeomType::Polygon) {
            if (currentRing.size() >= 3) {
                const double area = ringSignedArea(currentRing);
                if (area > 0.0 || feat.polygons.empty()) {
                    MvtPolygon poly;
                    poly.rings.push_back(std::move(currentRing));
                    feat.polygons.push_back(std::move(poly));
                } else {
                    feat.polygons.back().rings.push_back(std::move(currentRing));
                }
            }
        }
        currentRing.clear();
    };

    while (i < geom.size()) {
        const uint32_t cmdInt = geom[i++];
        const uint32_t cmd = cmdInt & 0x7u;
        const uint32_t count = cmdInt >> 3;

        if (cmd == 1) { // MoveTo
            for (uint32_t k = 0; k < count && i + 1 < geom.size(); ++k) {
                flushRing();
                cx += static_cast<int64_t>(decodeZigZag32(geom[i++]));
                cy += static_cast<int64_t>(decodeZigZag32(geom[i++]));
                const MvtPoint pt{static_cast<float>(cx) * invExtent,
                                  static_cast<float>(cy) * invExtent};
                if (type == MvtFeature::GeomType::Point) {
                    feat.points.push_back(pt);
                } else {
                    currentRing.push_back(pt);
                }
            }
        } else if (cmd == 2) { // LineTo
            for (uint32_t k = 0; k < count && i + 1 < geom.size(); ++k) {
                cx += static_cast<int64_t>(decodeZigZag32(geom[i++]));
                cy += static_cast<int64_t>(decodeZigZag32(geom[i++]));
                currentRing.push_back({static_cast<float>(cx) * invExtent,
                                       static_cast<float>(cy) * invExtent});
            }
        } else if (cmd == 7) { // ClosePath
            flushRing();
        } else {
            break;
        }
    }
    flushRing();
}

bool isInterestingLayer(const std::string &name) {
    return name == "water" || name == "waterway" || name == "landcover" ||
           name == "landuse" || name == "park" || name == "boundary" ||
           name == "transportation" || name == "transportation_name" ||
           name == "building" || name == "place" || name == "water_name";
}

void parseLayer(const uint8_t *data, size_t size, MvtTile &outTile) {
    // First pass: collect name, extent, keys, values, and raw feature slices
    std::string layerName;
    uint32_t extent = 4096;
    std::vector<std::string> keys;
    std::vector<MvtValue> values;
    std::vector<std::pair<const uint8_t *, size_t>> rawFeatures;

    ProtoReader r{data, data + size};
    while (!r.eof()) {
        uint64_t tag = 0;
        if (!r.readVarint(tag)) break;
        const uint32_t field = static_cast<uint32_t>(tag >> 3);
        const uint32_t wire = static_cast<uint32_t>(tag & 0x7u);

        if (field == 1 && wire == 2) {
            const uint8_t *p = nullptr;
            size_t len = 0;
            if (r.readBytes(p, len)) {
                layerName.assign(reinterpret_cast<const char *>(p), len);
            }
        } else if (field == 2 && wire == 2) {
            const uint8_t *p = nullptr;
            size_t len = 0;
            if (r.readBytes(p, len)) rawFeatures.emplace_back(p, len);
        } else if (field == 3 && wire == 2) {
            const uint8_t *p = nullptr;
            size_t len = 0;
            if (r.readBytes(p, len)) {
                keys.emplace_back(reinterpret_cast<const char *>(p), len);
            }
        } else if (field == 4 && wire == 2) {
            const uint8_t *p = nullptr;
            size_t len = 0;
            if (r.readBytes(p, len)) values.push_back(parseValue(p, len));
        } else if (field == 5 && wire == 0) {
            uint64_t ext = 4096;
            if (r.readVarint(ext) && ext > 0) {
                extent = static_cast<uint32_t>(ext);
            }
        } else {
            if (!r.skipField(wire)) break;
        }
    }

    if (!isInterestingLayer(layerName)) {
        return;
    }

    MvtLayer layer;
    layer.name = layerName;
    layer.extent = extent;
    layer.features.reserve(rawFeatures.size());
    const float invExtent = 1.0f / static_cast<float>(extent);

    for (const auto &[fp, flen] : rawFeatures) {
        MvtFeature feat;
        std::vector<uint32_t> tagIndices;
        std::vector<uint32_t> geomCmds;

        ProtoReader fr{fp, fp + flen};
        while (!fr.eof()) {
            uint64_t tag = 0;
            if (!fr.readVarint(tag)) break;
            const uint32_t field = static_cast<uint32_t>(tag >> 3);
            const uint32_t wire = static_cast<uint32_t>(tag & 0x7u);

            if (field == 2 && wire == 2) {
                const uint8_t *p = nullptr;
                size_t len = 0;
                if (fr.readBytes(p, len)) {
                    ProtoReader pr{p, p + len};
                    uint64_t v = 0;
                    while (!pr.eof() && pr.readVarint(v)) {
                        tagIndices.push_back(static_cast<uint32_t>(v));
                    }
                }
            } else if (field == 3 && wire == 0) {
                uint64_t t = 0;
                if (fr.readVarint(t) && t <= 3) {
                    feat.type = static_cast<MvtFeature::GeomType>(t);
                }
            } else if (field == 4 && wire == 2) {
                const uint8_t *p = nullptr;
                size_t len = 0;
                if (fr.readBytes(p, len)) {
                    ProtoReader pr{p, p + len};
                    uint64_t v = 0;
                    while (!pr.eof() && pr.readVarint(v)) {
                        geomCmds.push_back(static_cast<uint32_t>(v));
                    }
                }
            } else {
                if (!fr.skipField(wire)) break;
            }
        }

        // Resolve relevant tags
        for (size_t ti = 0; ti + 1 < tagIndices.size(); ti += 2) {
            const uint32_t ki = tagIndices[ti];
            const uint32_t vi = tagIndices[ti + 1];
            if (ki >= keys.size() || vi >= values.size()) continue;
            const std::string &k = keys[ki];
            const MvtValue &val = values[vi];
            if (k == "class" && val.kind == MvtValue::Kind::String) {
                feat.className = val.strVal;
            } else if (k == "name" && val.kind == MvtValue::Kind::String) {
                feat.name = val.strVal;
            } else if (k == "name:en" && val.kind == MvtValue::Kind::String) {
                feat.nameEn = val.strVal;
            } else if (k == "name:latin" && val.kind == MvtValue::Kind::String) {
                feat.nameLatin = val.strVal;
            } else if (k == "admin_level" && val.kind == MvtValue::Kind::Int) {
                feat.adminLevel = val.intVal;
            } else if (k == "maritime" && val.kind == MvtValue::Kind::Int) {
                feat.maritime = val.intVal;
            } else if (k == "rank" && val.kind == MvtValue::Kind::Int) {
                feat.rank = val.intVal;
            }
        }

        if (!geomCmds.empty() && feat.type != MvtFeature::GeomType::Unknown) {
            decodeGeometry(geomCmds, feat.type, invExtent, feat);
            layer.features.push_back(std::move(feat));
        }
    }

    outTile.layers.emplace(layerName, std::move(layer));
}

} // namespace

bool decodeMvtTile(const uint8_t *data, size_t size, MvtTile &outTile) {
    outTile.layers.clear();
    if (!data || size == 0) {
        return true; // Empty tile is valid
    }

    std::vector<uint8_t> decompressed;
    const uint8_t *buf = data;
    size_t len = size;
    if (size >= 2 && data[0] == 0x1f && data[1] == 0x8b) {
        if (!gunzipIfNeeded(data, size, decompressed)) {
            return false;
        }
        buf = decompressed.data();
        len = decompressed.size();
    }

    ProtoReader r{buf, buf + len};
    while (!r.eof()) {
        uint64_t tag = 0;
        if (!r.readVarint(tag)) return false;
        const uint32_t field = static_cast<uint32_t>(tag >> 3);
        const uint32_t wire = static_cast<uint32_t>(tag & 0x7u);

        if (field == 3 && wire == 2) {
            const uint8_t *p = nullptr;
            size_t l = 0;
            if (!r.readBytes(p, l)) return false;
            parseLayer(p, l, outTile);
        } else {
            if (!r.skipField(wire)) return false;
        }
    }

    return true;
}
