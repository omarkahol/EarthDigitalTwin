#include "pmtiles_source.hpp"

#include <curl/curl.h>
#include <zlib.h>

#include <algorithm>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <mutex>

namespace {

constexpr const char *kUserAgent = "EarthMeteoViewer/0.1 (SDL3-GPU-PMTiles)";

void hilbertRotate(int64_t n, int64_t &x, int64_t &y, int64_t rx, int64_t ry) {
    if (ry == 0) {
        if (rx == 1) {
            x = n - 1 - x;
            y = n - 1 - y;
        }
        std::swap(x, y);
    }
}

uint64_t readLE64(const uint8_t *p) {
    uint64_t v = 0;
    for (int i = 0; i < 8; ++i) {
        v |= static_cast<uint64_t>(p[i]) << (8 * i);
    }
    return v;
}

bool readVarint(const uint8_t *&cur, const uint8_t *end, uint64_t &out) {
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

bool gunzipBuffer(const uint8_t *data, size_t size, std::vector<uint8_t> &out) {
    z_stream zs{};
    if (inflateInit2(&zs, 16 + MAX_WBITS) != Z_OK) return false;
    zs.next_in = const_cast<Bytef *>(data);
    zs.avail_in = static_cast<uInt>(size);

    out.clear();
    uint8_t buf[16384];
    int ret = Z_OK;
    while (ret == Z_OK) {
        zs.next_out = buf;
        zs.avail_out = sizeof(buf);
        ret = inflate(&zs, 0);
        const size_t n = sizeof(buf) - zs.avail_out;
        if (n > 0) out.insert(out.end(), buf, buf + n);
    }
    inflateEnd(&zs);
    return ret == Z_STREAM_END;
}

size_t curlRangeWrite(void *ptr, size_t size, size_t nmemb, void *userdata) {
    const size_t total = size * nmemb;
    auto *out = static_cast<std::vector<uint8_t> *>(userdata);
    const auto *bytes = static_cast<const uint8_t *>(ptr);
    out->insert(out->end(), bytes, bytes + total);
    return total;
}

CURL *threadLocalCurl() {
    thread_local struct Guard {
        CURL *h{nullptr};
        Guard() { h = curl_easy_init(); }
        ~Guard() {
            if (h) curl_easy_cleanup(h);
        }
    } guard;
    return guard.h;
}

} // namespace

uint64_t pmtilesZxyToTileId(uint8_t z, uint32_t x, uint32_t y) {
    if (z == 0) return 0;
    const uint64_t base = ((1ull << (2u * z)) - 1ull) / 3ull;
    const int64_t n = 1ll << z;
    int64_t tx = static_cast<int64_t>(x);
    int64_t ty = static_cast<int64_t>(y);
    uint64_t d = 0;

    for (int64_t s = n / 2; s > 0; s /= 2) {
        const int64_t rx = (tx & s) > 0 ? 1 : 0;
        const int64_t ry = (ty & s) > 0 ? 1 : 0;
        d += static_cast<uint64_t>(s) * static_cast<uint64_t>(s) *
             static_cast<uint64_t>((3 * rx) ^ ry);
        hilbertRotate(s, tx, ty, rx, ry);
    }

    return base + d;
}

PMTilesSource::PMTilesSource(const std::string &pathOrUrl) : uri_(pathOrUrl) {
    static std::once_flag curlFlag;
    std::call_once(curlFlag, []() { curl_global_init(CURL_GLOBAL_DEFAULT); });

    isRemote_ = uri_.rfind("http://", 0) == 0 || uri_.rfind("https://", 0) == 0;
    namespace_ = "pmtiles_" + std::to_string(std::hash<std::string>{}(uri_));

    std::vector<uint8_t> hdr;
    if (!readRange(0, 127, hdr) || hdr.size() < 127) {
        std::cerr << "PMTilesSource: failed to read 127-byte header from "
                  << uri_ << '\n';
        return;
    }

    if (std::memcmp(hdr.data(), "PMTiles", 7) != 0 || hdr[7] != 3) {
        std::cerr << "PMTilesSource: invalid PMTiles v3 magic in " << uri_
                  << '\n';
        return;
    }

    rootDirOffset_ = readLE64(hdr.data() + 8);
    rootDirLength_ = readLE64(hdr.data() + 16);
    leafDirsOffset_ = readLE64(hdr.data() + 40);
    tileDataOffset_ = readLE64(hdr.data() + 56);
    internalCompression_ = hdr[97];
    minZoom_ = hdr[100];
    maxZoom_ = hdr[101];

    if (!loadDirectory(rootDirOffset_, rootDirLength_, rootDir_)) {
        std::cerr << "PMTilesSource: failed to parse root directory\n";
        return;
    }

    valid_ = true;
}

bool PMTilesSource::readRange(uint64_t offset, uint64_t length,
                              std::vector<uint8_t> &out) const {
    if (length == 0) {
        out.clear();
        return true;
    }

    if (isRemote_) {
        CURL *curl = threadLocalCurl();
        if (!curl) return false;

        out.clear();
        const std::string rangeStr =
            std::to_string(offset) + "-" + std::to_string(offset + length - 1);

        curl_easy_reset(curl);
        curl_easy_setopt(curl, CURLOPT_URL, uri_.c_str());
        curl_easy_setopt(curl, CURLOPT_USERAGENT, kUserAgent);
        curl_easy_setopt(curl, CURLOPT_RANGE, rangeStr.c_str());
        curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
        curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 5L);
        curl_easy_setopt(curl, CURLOPT_TIMEOUT, 15L);
        curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, curlRangeWrite);
        curl_easy_setopt(curl, CURLOPT_WRITEDATA, &out);
        curl_easy_setopt(curl, CURLOPT_NOSIGNAL, 1L);

        const CURLcode res = curl_easy_perform(curl);
        long code = 0;
        curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &code);
        return (res == CURLE_OK) && (code == 206 || code == 200);
    }

    std::ifstream in(uri_, std::ios::binary);
    if (!in) return false;
    in.seekg(static_cast<std::streamoff>(offset), std::ios::beg);
    out.resize(static_cast<size_t>(length));
    in.read(reinterpret_cast<char *>(out.data()),
            static_cast<std::streamsize>(length));
    return static_cast<bool>(in);
}

bool PMTilesSource::loadDirectory(uint64_t offset, uint64_t length,
                                  std::vector<DirEntry> &out) const {
    std::vector<uint8_t> raw;
    if (!readRange(offset, length, raw)) return false;

    std::vector<uint8_t> buf;
    const uint8_t *cur = raw.data();
    const uint8_t *end = raw.data() + raw.size();
    if (internalCompression_ == 2) {
        if (!gunzipBuffer(raw.data(), raw.size(), buf)) return false;
        cur = buf.data();
        end = buf.data() + buf.size();
    }

    uint64_t numEntries = 0;
    if (!readVarint(cur, end, numEntries)) return false;

    out.assign(static_cast<size_t>(numEntries), {});

    uint64_t lastId = 0;
    for (uint64_t i = 0; i < numEntries; ++i) {
        uint64_t delta = 0;
        if (!readVarint(cur, end, delta)) return false;
        lastId += delta;
        out[i].tileId = lastId;
    }
    for (uint64_t i = 0; i < numEntries; ++i) {
        uint64_t rl = 0;
        if (!readVarint(cur, end, rl)) return false;
        out[i].runLength = static_cast<uint32_t>(rl);
    }
    for (uint64_t i = 0; i < numEntries; ++i) {
        uint64_t len = 0;
        if (!readVarint(cur, end, len)) return false;
        out[i].length = static_cast<uint32_t>(len);
    }
    for (uint64_t i = 0; i < numEntries; ++i) {
        uint64_t off = 0;
        if (!readVarint(cur, end, off)) return false;
        if (off == 0 && i > 0) {
            out[i].offset = out[i - 1].offset + out[i - 1].length;
        } else {
            out[i].offset = off - 1;
        }
    }

    return true;
}

bool PMTilesSource::fetchTile(TileId id, std::vector<uint8_t> &outBytes) {
    if (!valid_) return false;
    if (id.z < minZoom_ || id.z > maxZoom_) {
        outBytes.clear();
        return true;
    }

    const uint64_t targetId = pmtilesZxyToTileId(id.z, id.x, id.y);
    const std::vector<DirEntry> *dir = &rootDir_;
    std::vector<DirEntry> leafLocal;

    for (int depth = 0; depth <= 3; ++depth) {
        if (dir->empty()) {
            outBytes.clear();
            return true;
        }

        // Binary search for largest entry.tileId <= targetId
        auto it = std::upper_bound(
            dir->begin(), dir->end(), targetId,
            [](uint64_t val, const DirEntry &e) { return val < e.tileId; });
        if (it == dir->begin()) {
            outBytes.clear();
            return true;
        }
        const DirEntry &e = *(it - 1);

        if (e.runLength > 0) {
            if (targetId < e.tileId + e.runLength) {
                return readRange(tileDataOffset_ + e.offset, e.length, outBytes);
            }
            outBytes.clear();
            return true;
        }

        // Leaf directory lookup (cached in RAM)
        const uint64_t leafOff = leafDirsOffset_ + e.offset;
        {
            std::lock_guard<std::mutex> lock(leafMutex_);
            if (const auto cit = leafCache_.find(leafOff);
                cit != leafCache_.end()) {
                leafLocal = cit->second;
                dir = &leafLocal;
                continue;
            }
        }

        if (!loadDirectory(leafOff, e.length, leafLocal)) return false;
        {
            std::lock_guard<std::mutex> lock(leafMutex_);
            leafCache_[leafOff] = leafLocal;
        }
        dir = &leafLocal;
    }

    outBytes.clear();
    return true;
}
