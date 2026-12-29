#include "cog_reader.hpp"

#include <curl/curl.h>
#include <zlib.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <thread>

namespace {

namespace fs = std::filesystem;

constexpr uint32_t kMetaCacheMagic = 0x434F474D;   // "COGM"
constexpr uint32_t kMetaCacheVersion = 1;
constexpr uint32_t kCoarseCacheMagic = 0x434F4743; // "COGC"
constexpr uint32_t kCoarseCacheVersion = 1;

std::atomic<uint64_t> gTmpCounter{0};

std::string uniqueTmpPath(const std::string &targetPath) {
    const uint64_t id = gTmpCounter.fetch_add(1, std::memory_order_relaxed);
    return targetPath + ".tmp." + std::to_string(id);
}

void writeFileAtomic(const std::string &path, const uint8_t *data,
                     size_t len) {
    const std::string tmp = uniqueTmpPath(path);
    std::ofstream os(tmp, std::ios::binary);
    if (!os) {
        return;
    }
    os.write(reinterpret_cast<const char *>(data),
             static_cast<std::streamsize>(len));
    os.close();
    if (!os) {
        std::error_code ec;
        fs::remove(tmp, ec);
        return;
    }
    std::error_code ec;
    fs::rename(tmp, path, ec);
    if (ec) {
        fs::remove(tmp, ec);
    }
}

std::string fnv1aHex(const std::string &s) {
    uint64_t h = 14695981039346656037ULL;
    for (unsigned char c : s) {
        h ^= static_cast<uint64_t>(c);
        h *= 1099511628211ULL;
    }
    std::ostringstream oss;
    oss << std::hex << std::setw(16) << std::setfill('0') << h;
    return oss.str();
}

size_t curlWriteCallback(void *contents, size_t size, size_t nmemb,
                         void *userp) {
    const size_t total = size * nmemb;
    auto *buf = static_cast<std::vector<uint8_t> *>(userp);
    const auto *bytes = static_cast<const uint8_t *>(contents);
    buf->insert(buf->end(), bytes, bytes + total);
    return total;
}

bool httpFetchRange(const std::string &url, uint64_t offset, uint64_t length,
                    std::vector<uint8_t> &out) {
    if (length == 0) {
        out.clear();
        return true;
    }

    // Thread-local persistent CURL handle for HTTP keep-alive & TLS session reuse.
    struct ThreadCurl {
        CURL *handle{nullptr};
        ThreadCurl() { handle = curl_easy_init(); }
        ~ThreadCurl() {
            if (handle) {
                curl_easy_cleanup(handle);
            }
        }
    };
    thread_local ThreadCurl tc;
    CURL *curl = tc.handle;
    if (!curl) {
        return false;
    }
    curl_easy_reset(curl);

    out.clear();
    out.reserve(static_cast<size_t>(std::min<uint64_t>(length, 16ULL << 20)));

    const std::string rangeStr =
        std::to_string(offset) + "-" + std::to_string(offset + length - 1);

    curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl, CURLOPT_RANGE, rangeStr.c_str());
    curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
    curl_easy_setopt(curl, CURLOPT_MAXREDIRS, 5L);
    curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 5L);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, 10L);
    curl_easy_setopt(curl, CURLOPT_NOSIGNAL, 1L);
    curl_easy_setopt(curl, CURLOPT_USERAGENT, "earth-cog-reader/1.0");
    const curl_off_t maxBytes =
        static_cast<curl_off_t>(std::max<uint64_t>(length * 2ULL, 32ULL << 20));
    curl_easy_setopt(curl, CURLOPT_MAXFILESIZE_LARGE, maxBytes);
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, curlWriteCallback);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &out);

    const CURLcode rc = curl_easy_perform(curl);
    long httpCode = 0;
    curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &httpCode);

    if (rc != CURLE_OK) {
        return false;
    }
    if (httpCode != 206 && httpCode != 200) {
        return false;
    }
    if (httpCode == 200 && out.size() > static_cast<size_t>(maxBytes)) {
        out.clear();
        return false;
    }
    return !out.empty();
}

uint16_t readU16(const uint8_t *p, bool le) {
    if (le) {
        return static_cast<uint16_t>(p[0]) |
               (static_cast<uint16_t>(p[1]) << 8);
    }
    return (static_cast<uint16_t>(p[0]) << 8) | static_cast<uint16_t>(p[1]);
}

uint32_t readU32(const uint8_t *p, bool le) {
    if (le) {
        return static_cast<uint32_t>(p[0]) |
               (static_cast<uint32_t>(p[1]) << 8) |
               (static_cast<uint32_t>(p[2]) << 16) |
               (static_cast<uint32_t>(p[3]) << 24);
    }
    return (static_cast<uint32_t>(p[0]) << 24) |
           (static_cast<uint32_t>(p[1]) << 16) |
           (static_cast<uint32_t>(p[2]) << 8) | static_cast<uint32_t>(p[3]);
}

uint64_t readU64(const uint8_t *p, bool le) {
    uint64_t v = 0;
    if (le) {
        for (int i = 0; i < 8; ++i) {
            v |= static_cast<uint64_t>(p[i]) << (8 * i);
        }
    } else {
        for (int i = 0; i < 8; ++i) {
            v = (v << 8) | static_cast<uint64_t>(p[i]);
        }
    }
    return v;
}

float readF32(const uint8_t *p, bool le) {
    const uint32_t u = readU32(p, le);
    float f = 0.0f;
    std::memcpy(&f, &u, sizeof(f));
    return f;
}

double readF64(const uint8_t *p, bool le) {
    const uint64_t u = readU64(p, le);
    double d = 0.0;
    std::memcpy(&d, &u, sizeof(d));
    return d;
}

size_t tiffTypeSize(uint16_t t) {
    switch (t) {
    case 1:
    case 2:
    case 6:
    case 7:
        return 1;
    case 3:
    case 8:
        return 2;
    case 4:
    case 9:
    case 11:
        return 4;
    case 5:
    case 10:
    case 12:
    case 16:
    case 17:
    case 18:
        return 8;
    default:
        return 1;
    }
}

bool inflateBuffer(const uint8_t *src, size_t srcLen, size_t expectedOutLen,
                   std::vector<uint8_t> &dst) {
    dst.resize(expectedOutLen);
    z_stream strm{};
    strm.next_in = const_cast<Bytef *>(src);
    strm.avail_in = static_cast<uInt>(srcLen);
    strm.next_out = dst.data();
    strm.avail_out = static_cast<uInt>(dst.size());

    if (inflateInit(&strm) != Z_OK) {
        return false;
    }
    int ret = inflate(&strm, Z_FINISH);
    if (ret == Z_BUF_ERROR && strm.avail_out == 0) {
        while (ret == Z_BUF_ERROR || ret == Z_OK) {
            const size_t prevSize = dst.size();
            dst.resize(prevSize * 2);
            strm.next_out = dst.data() + strm.total_out;
            strm.avail_out = static_cast<uInt>(dst.size() - strm.total_out);
            ret = inflate(&strm, Z_FINISH);
            if (ret == Z_STREAM_END) {
                break;
            }
            if (dst.size() > (64ULL << 20)) {
                break;
            }
        }
    }
    const size_t totalOut = strm.total_out;
    inflateEnd(&strm);
    if (ret != Z_STREAM_END && totalOut < expectedOutLen) {
        return false;
    }
    dst.resize(totalOut);
    return true;
}

bool parseXmlTagDouble(const std::string &xml, const std::string &roleName,
                       double &outVal) {
    const std::string needle = "role=\"" + roleName + "\"";
    const size_t pos = xml.find(needle);
    if (pos == std::string::npos) {
        return false;
    }
    const size_t gt = xml.find('>', pos);
    if (gt == std::string::npos) {
        return false;
    }
    const size_t lt = xml.find('<', gt + 1);
    if (lt == std::string::npos) {
        return false;
    }
    try {
        outVal = std::stod(xml.substr(gt + 1, lt - gt - 1));
        return std::isfinite(outVal);
    } catch (...) {
        return false;
    }
}

template <typename T>
void writePod(std::ofstream &os, const T &v) {
    os.write(reinterpret_cast<const char *>(&v), sizeof(T));
}

template <typename T>
bool readPod(std::ifstream &is, T &v) {
    return static_cast<bool>(
        is.read(reinterpret_cast<char *>(&v), sizeof(T)));
}

} // namespace

void CogReader::setExtraNoData(double val) {
    hasExtraNoData_ = true;
    extraNoDataValue_ = val;
}

bool CogReader::open(const std::string &urlOrPath,
                     const std::string &cacheDir) {
    open_ = false;
    coarseState_.store(0, std::memory_order_relaxed);
    urlOrPath_ = urlOrPath;
    isRemote_ = (urlOrPath.rfind("http://", 0) == 0 ||
                 urlOrPath.rfind("https://", 0) == 0);

    const std::string key = fnv1aHex(urlOrPath);
    blockCacheDir_ = (fs::path(cacheDir) / key).string();
    std::error_code ec;
    fs::create_directories(blockCacheDir_, ec);

    const std::string metaPath =
        (fs::path(blockCacheDir_) / "meta.bin").string();
    if (loadMetaCache(metaPath)) {
        open_ = true;
        return true;
    }

    if (!parseTiffHeader()) {
        return false;
    }

    saveMetaCache(metaPath);
    open_ = true;
    return true;
}

bool CogReader::readBytes(uint64_t offset, uint64_t length,
                          std::vector<uint8_t> &out) const {
    if (isRemote_) {
        return httpFetchRange(urlOrPath_, offset, length, out);
    }
    std::ifstream is(urlOrPath_, std::ios::binary);
    if (!is) {
        return false;
    }
    is.seekg(static_cast<std::streamoff>(offset), std::ios::beg);
    if (!is) {
        return false;
    }
    out.resize(static_cast<size_t>(length));
    is.read(reinterpret_cast<char *>(out.data()),
            static_cast<std::streamsize>(length));
    const std::streamsize got = is.gcount();
    if (got <= 0) {
        out.clear();
        return false;
    }
    out.resize(static_cast<size_t>(got));
    return true;
}

bool CogReader::parseTiffHeader() {
    std::vector<uint8_t> hdr;
    if (!readBytes(0, 65536, hdr) || hdr.size() < 16) {
        return false;
    }

    if (hdr[0] == 'I' && hdr[1] == 'I') {
        littleEndian_ = true;
    } else if (hdr[0] == 'M' && hdr[1] == 'M') {
        littleEndian_ = false;
    } else {
        return false;
    }

    const uint16_t magic = readU16(hdr.data() + 2, littleEndian_);
    uint64_t ifdOffset = 0;
    if (magic == 42) {
        isBigTiff_ = false;
        ifdOffset = readU32(hdr.data() + 4, littleEndian_);
    } else if (magic == 43) {
        isBigTiff_ = true;
        ifdOffset = readU64(hdr.data() + 8, littleEndian_);
    } else {
        return false;
    }

    std::vector<uint8_t> ifdBuf;
    const uint64_t ifdBase = ifdOffset;
    if (ifdOffset + 4096 <= hdr.size()) {
        ifdBuf.assign(hdr.begin() + static_cast<std::ptrdiff_t>(ifdOffset),
                      hdr.end());
    } else {
        if (!readBytes(ifdOffset, 16384, ifdBuf) || ifdBuf.size() < 16) {
            return false;
        }
    }

    uint64_t numEntries = 0;
    size_t pos = 0;
    if (!isBigTiff_) {
        numEntries = readU16(ifdBuf.data(), littleEndian_);
        pos = 2;
    } else {
        numEntries = readU64(ifdBuf.data(), littleEndian_);
        pos = 8;
    }

    const size_t entrySize = isBigTiff_ ? 20 : 12;
    if (pos + numEntries * entrySize > ifdBuf.size()) {
        if (!readBytes(ifdBase, pos + numEntries * entrySize + 64, ifdBuf)) {
            return false;
        }
    }

    struct RawTag {
        uint16_t tag;
        uint16_t type;
        uint64_t count;
        uint8_t inlineBytes[8];
        uint64_t valueOrOffset;
    };

    std::vector<RawTag> tags;
    tags.reserve(static_cast<size_t>(numEntries));
    for (uint64_t i = 0; i < numEntries; ++i) {
        const uint8_t *e = ifdBuf.data() + pos + i * entrySize;
        RawTag rt{};
        rt.tag = readU16(e, littleEndian_);
        rt.type = readU16(e + 2, littleEndian_);
        if (!isBigTiff_) {
            rt.count = readU32(e + 4, littleEndian_);
            std::memcpy(rt.inlineBytes, e + 8, 4);
            rt.valueOrOffset = readU32(e + 8, littleEndian_);
        } else {
            rt.count = readU64(e + 4, littleEndian_);
            std::memcpy(rt.inlineBytes, e + 12, 8);
            rt.valueOrOffset = readU64(e + 12, littleEndian_);
        }
        tags.push_back(rt);
    }

    auto readTagData = [&](const RawTag &rt,
                           std::vector<uint8_t> &out) -> bool {
        const size_t totalBytes =
            static_cast<size_t>(rt.count) * tiffTypeSize(rt.type);
        const size_t inlineLimit = isBigTiff_ ? 8 : 4;
        if (totalBytes <= inlineLimit) {
            out.assign(rt.inlineBytes, rt.inlineBytes + totalBytes);
            return true;
        }
        if (rt.valueOrOffset + totalBytes <= hdr.size()) {
            out.assign(
                hdr.begin() + static_cast<std::ptrdiff_t>(rt.valueOrOffset),
                hdr.begin() +
                    static_cast<std::ptrdiff_t>(rt.valueOrOffset + totalBytes));
            return true;
        }
        return readBytes(rt.valueOrOffset, totalBytes, out);
    };

    auto readTagUIntArray = [&](const RawTag &rt,
                                std::vector<uint64_t> &out) -> bool {
        std::vector<uint8_t> raw;
        if (!readTagData(rt, raw)) {
            return false;
        }
        out.resize(static_cast<size_t>(rt.count));
        const size_t elemSz = tiffTypeSize(rt.type);
        if (raw.size() < out.size() * elemSz) {
            return false;
        }
        for (size_t i = 0; i < out.size(); ++i) {
            const uint8_t *p = raw.data() + i * elemSz;
            if (elemSz == 1) {
                out[i] = p[0];
            } else if (elemSz == 2) {
                out[i] = readU16(p, littleEndian_);
            } else if (elemSz == 4) {
                out[i] = readU32(p, littleEndian_);
            } else {
                out[i] = readU64(p, littleEndian_);
            }
        }
        return true;
    };

    auto readTagScalarU64 = [&](const RawTag &rt) -> uint64_t {
        std::vector<uint64_t> vals;
        if (readTagUIntArray(rt, vals) && !vals.empty()) {
            return vals[0];
        }
        return rt.valueOrOffset;
    };

    uint32_t rowsPerStrip = 0;
    uint32_t tileWidth = 0;
    uint32_t tileLength = 0;
    std::vector<uint64_t> stripOffsets;
    std::vector<uint64_t> stripByteCounts;
    std::vector<uint64_t> tileOffsets;
    std::vector<uint64_t> tileByteCounts;

    for (const auto &rt : tags) {
        switch (rt.tag) {
        case 256:
            width_ = static_cast<uint32_t>(readTagScalarU64(rt));
            break;
        case 257:
            height_ = static_cast<uint32_t>(readTagScalarU64(rt));
            break;
        case 258:
            bitsPerSample_ = static_cast<uint16_t>(readTagScalarU64(rt));
            break;
        case 259:
            compression_ = static_cast<uint16_t>(readTagScalarU64(rt));
            break;
        case 273:
            readTagUIntArray(rt, stripOffsets);
            break;
        case 277:
            samplesPerPixel_ = static_cast<uint16_t>(readTagScalarU64(rt));
            break;
        case 278:
            rowsPerStrip = static_cast<uint32_t>(readTagScalarU64(rt));
            break;
        case 279:
            readTagUIntArray(rt, stripByteCounts);
            break;
        case 317:
            predictor_ = static_cast<uint16_t>(readTagScalarU64(rt));
            break;
        case 322:
            tileWidth = static_cast<uint32_t>(readTagScalarU64(rt));
            break;
        case 323:
            tileLength = static_cast<uint32_t>(readTagScalarU64(rt));
            break;
        case 324:
            readTagUIntArray(rt, tileOffsets);
            break;
        case 325:
            readTagUIntArray(rt, tileByteCounts);
            break;
        case 339:
            sampleFormat_ = static_cast<uint16_t>(readTagScalarU64(rt));
            break;
        case 33550: {
            std::vector<uint8_t> raw;
            if (readTagData(rt, raw) && raw.size() >= 16) {
                scaleX_ = readF64(raw.data(), littleEndian_);
                scaleY_ = readF64(raw.data() + 8, littleEndian_);
            }
            break;
        }
        case 33922: {
            std::vector<uint8_t> raw;
            if (readTagData(rt, raw) && raw.size() >= 48) {
                tiePixelX_ = readF64(raw.data() + 0, littleEndian_);
                tiePixelY_ = readF64(raw.data() + 8, littleEndian_);
                tieGeoX_ = readF64(raw.data() + 24, littleEndian_);
                tieGeoY_ = readF64(raw.data() + 32, littleEndian_);
            }
            break;
        }
        case 42112: {
            std::vector<uint8_t> raw;
            if (readTagData(rt, raw) && !raw.empty()) {
                std::string xml(reinterpret_cast<const char *>(raw.data()),
                                raw.size());
                double sc = 1.0;
                double off = 0.0;
                const bool hasSc = parseXmlTagDouble(xml, "scale", sc);
                const bool hasOff = parseXmlTagDouble(xml, "offset", off);
                if (hasSc || hasOff) {
                    gdalScale_ = hasSc ? sc : 1.0;
                    gdalOffset_ = hasOff ? off : 0.0;
                    hasGdalScaleOffset_ = true;
                }
            }
            break;
        }
        case 42113: {
            std::vector<uint8_t> raw;
            if (readTagData(rt, raw) && !raw.empty()) {
                std::string s(reinterpret_cast<const char *>(raw.data()),
                              raw.size());
                while (!s.empty() &&
                       (s.back() == '\0' || s.back() == '\n' ||
                        s.back() == '\r' || s.back() == ' ')) {
                    s.pop_back();
                }
                if (!s.empty()) {
                    try {
                        noDataValue_ = std::stod(s);
                        hasNoData_ = true;
                    } catch (...) {
                    }
                }
            }
            break;
        }
        default:
            break;
        }
    }

    if (width_ == 0 || height_ == 0 || scaleX_ <= 0.0 || scaleY_ <= 0.0) {
        return false;
    }

    if (tileWidth > 0 && tileLength > 0 && !tileOffsets.empty() &&
        tileOffsets.size() == tileByteCounts.size()) {
        isTiled_ = true;
        blockWidth_ = tileWidth;
        blockHeight_ = tileLength;
        blocksAcross_ = (width_ + blockWidth_ - 1) / blockWidth_;
        blocksDown_ = (height_ + blockHeight_ - 1) / blockHeight_;
        blockOffsets_ = std::move(tileOffsets);
        blockByteCounts_ = std::move(tileByteCounts);
    } else if (!stripOffsets.empty() &&
               stripOffsets.size() == stripByteCounts.size()) {
        isTiled_ = false;
        blockWidth_ = width_;
        blockHeight_ = (rowsPerStrip > 0) ? rowsPerStrip : height_;
        blocksAcross_ = 1;
        blocksDown_ = (height_ + blockHeight_ - 1) / blockHeight_;
        blockOffsets_ = std::move(stripOffsets);
        blockByteCounts_ = std::move(stripByteCounts);
    } else {
        return false;
    }

    const double lonSpan = static_cast<double>(width_) * scaleX_;
    wrapsLongitude_ = (lonSpan >= 359.0);
    return true;
}

void CogReader::saveMetaCache(const std::string &metaPath) const {
    const std::string tmpPath = uniqueTmpPath(metaPath);
    std::ofstream os(tmpPath, std::ios::binary);
    if (!os) {
        return;
    }
    writePod(os, kMetaCacheMagic);
    writePod(os, kMetaCacheVersion);
    writePod(os, littleEndian_);
    writePod(os, isBigTiff_);
    writePod(os, width_);
    writePod(os, height_);
    writePod(os, blockWidth_);
    writePod(os, blockHeight_);
    writePod(os, blocksAcross_);
    writePod(os, blocksDown_);
    writePod(os, isTiled_);
    writePod(os, bitsPerSample_);
    writePod(os, sampleFormat_);
    writePod(os, samplesPerPixel_);
    writePod(os, compression_);
    writePod(os, predictor_);
    writePod(os, scaleX_);
    writePod(os, scaleY_);
    writePod(os, tiePixelX_);
    writePod(os, tiePixelY_);
    writePod(os, tieGeoX_);
    writePod(os, tieGeoY_);
    writePod(os, wrapsLongitude_);
    writePod(os, hasNoData_);
    writePod(os, noDataValue_);
    writePod(os, hasGdalScaleOffset_);
    writePod(os, gdalScale_);
    writePod(os, gdalOffset_);

    const uint64_t nBlocks = blockOffsets_.size();
    writePod(os, nBlocks);
    if (nBlocks > 0) {
        os.write(reinterpret_cast<const char *>(blockOffsets_.data()),
                 static_cast<std::streamsize>(nBlocks * sizeof(uint64_t)));
        os.write(reinterpret_cast<const char *>(blockByteCounts_.data()),
                 static_cast<std::streamsize>(nBlocks * sizeof(uint64_t)));
    }
    os.close();

    std::error_code ec;
    fs::rename(tmpPath, metaPath, ec);
    if (ec) {
        fs::remove(tmpPath, ec);
    }
}

bool CogReader::loadMetaCache(const std::string &metaPath) {
    std::ifstream is(metaPath, std::ios::binary);
    if (!is) {
        return false;
    }
    uint32_t magic = 0;
    uint32_t version = 0;
    if (!readPod(is, magic) || !readPod(is, version) ||
        magic != kMetaCacheMagic || version != kMetaCacheVersion) {
        return false;
    }
    if (!readPod(is, littleEndian_) || !readPod(is, isBigTiff_) ||
        !readPod(is, width_) || !readPod(is, height_) ||
        !readPod(is, blockWidth_) || !readPod(is, blockHeight_) ||
        !readPod(is, blocksAcross_) || !readPod(is, blocksDown_) ||
        !readPod(is, isTiled_) || !readPod(is, bitsPerSample_) ||
        !readPod(is, sampleFormat_) || !readPod(is, samplesPerPixel_) ||
        !readPod(is, compression_) || !readPod(is, predictor_) ||
        !readPod(is, scaleX_) || !readPod(is, scaleY_) ||
        !readPod(is, tiePixelX_) || !readPod(is, tiePixelY_) ||
        !readPod(is, tieGeoX_) || !readPod(is, tieGeoY_) ||
        !readPod(is, wrapsLongitude_) || !readPod(is, hasNoData_) ||
        !readPod(is, noDataValue_) || !readPod(is, hasGdalScaleOffset_) ||
        !readPod(is, gdalScale_) || !readPod(is, gdalOffset_)) {
        return false;
    }
    uint64_t nBlocks = 0;
    if (!readPod(is, nBlocks) || nBlocks == 0 || nBlocks > 10000000ULL) {
        return false;
    }
    blockOffsets_.resize(static_cast<size_t>(nBlocks));
    blockByteCounts_.resize(static_cast<size_t>(nBlocks));
    if (!is.read(reinterpret_cast<char *>(blockOffsets_.data()),
                 static_cast<std::streamsize>(nBlocks * sizeof(uint64_t))) ||
        !is.read(reinterpret_cast<char *>(blockByteCounts_.data()),
                 static_cast<std::streamsize>(nBlocks * sizeof(uint64_t)))) {
        return false;
    }
    return width_ > 0 && height_ > 0 && scaleX_ > 0.0 && scaleY_ > 0.0;
}

bool CogReader::loadOrFetchCompressedBlock(
    uint32_t blockIdx, std::vector<uint8_t> &outComp) const {
    if (blockIdx >= blockOffsets_.size()) {
        return false;
    }
    const uint64_t off = blockOffsets_[blockIdx];
    const uint64_t cnt = blockByteCounts_[blockIdx];
    if (cnt == 0) {
        return false;
    }

    auto tryReadDisk = [&](uint32_t idx, std::vector<uint8_t> &buf) -> bool {
        const std::string p =
            (fs::path(blockCacheDir_) / ("b_" + std::to_string(idx) + ".bin"))
                .string();
        std::ifstream is(p, std::ios::binary | std::ios::ate);
        if (!is) {
            return false;
        }
        const std::streamsize sz = is.tellg();
        if (sz != static_cast<std::streamsize>(blockByteCounts_[idx])) {
            return false;
        }
        is.seekg(0, std::ios::beg);
        buf.resize(static_cast<size_t>(sz));
        return static_cast<bool>(
            is.read(reinterpret_cast<char *>(buf.data()), sz));
    };

    if (tryReadDisk(blockIdx, outComp)) {
        return true;
    }

    // For single-row strip rasters (CHELSA), coalesce up to 4 adjacent strips
    // (capped at 128 KB) in ONE HTTP Range request so bilinear (y0, y1) and
    // neighbors are fetched together with minimal bandwidth overhead.
    if (isRemote_ && !isTiled_ && blockHeight_ == 1) {
        constexpr uint32_t kSlabCount = 4;
        constexpr uint64_t kMaxSlabBytes = 128ULL * 1024ULL;
        const uint32_t slabStart = (blockIdx / kSlabCount) * kSlabCount;
        const uint32_t slabEnd =
            std::min<uint32_t>(slabStart + kSlabCount,
                               static_cast<uint32_t>(blockOffsets_.size()));

        uint64_t minOff = blockOffsets_[slabStart];
        uint64_t maxEnd = minOff + blockByteCounts_[slabStart];
        bool validSlab = (blockByteCounts_[slabStart] > 0);
        for (uint32_t i = slabStart + 1; i < slabEnd; ++i) {
            if (blockByteCounts_[i] == 0) {
                validSlab = false;
                break;
            }
            minOff = std::min(minOff, blockOffsets_[i]);
            maxEnd = std::max(maxEnd, blockOffsets_[i] + blockByteCounts_[i]);
        }

        if (validSlab && maxEnd > minOff && (maxEnd - minOff) <= kMaxSlabBytes) {
            std::vector<uint8_t> slabBuf;
            if (readBytes(minOff, maxEnd - minOff, slabBuf) &&
                slabBuf.size() >= (maxEnd - minOff)) {
                for (uint32_t i = slabStart; i < slabEnd; ++i) {
                    const uint64_t rel = blockOffsets_[i] - minOff;
                    const uint64_t len = blockByteCounts_[i];
                    const std::string p =
                        (fs::path(blockCacheDir_) /
                         ("b_" + std::to_string(i) + ".bin"))
                            .string();
                    writeFileAtomic(p, slabBuf.data() + rel,
                                    static_cast<size_t>(len));
                    if (i == blockIdx) {
                        outComp.assign(
                            slabBuf.begin() + static_cast<std::ptrdiff_t>(rel),
                            slabBuf.begin() +
                                static_cast<std::ptrdiff_t>(rel + len));
                    }
                }
                return !outComp.empty();
            }
        }
    }

    if (!readBytes(off, cnt, outComp) || outComp.size() < cnt) {
        return false;
    }
    const std::string diskPath =
        (fs::path(blockCacheDir_) / ("b_" + std::to_string(blockIdx) + ".bin"))
            .string();
    writeFileAtomic(diskPath, outComp.data(), static_cast<size_t>(cnt));
    return true;
}

bool CogReader::decodeBlockBytes(uint32_t blockIdx,
                                 const std::vector<uint8_t> &compBytes,
                                 std::vector<float> &outPixels) const {
    const uint32_t bRow = blockIdx / blocksAcross_;
    const uint32_t actualRows =
        isTiled_
            ? blockHeight_
            : std::min<uint32_t>(blockHeight_, height_ - bRow * blockHeight_);
    const size_t bytesPerSample = bitsPerSample_ / 8;
    const size_t pixelCount =
        static_cast<size_t>(blockWidth_) * static_cast<size_t>(actualRows);
    const size_t expectedBytes =
        pixelCount * static_cast<size_t>(samplesPerPixel_) * bytesPerSample;

    std::vector<uint8_t> rawBytes;
    if (compression_ == 1) {
        rawBytes = compBytes;
    } else if (compression_ == 8 || compression_ == 32946) {
        if (!inflateBuffer(compBytes.data(), compBytes.size(), expectedBytes,
                           rawBytes)) {
            return false;
        }
    } else {
        return false;
    }

    if (rawBytes.size() < expectedBytes) {
        return false;
    }

    if (predictor_ == 2) {
        const size_t stride =
            static_cast<size_t>(blockWidth_) * samplesPerPixel_;
        for (uint32_t r = 0; r < actualRows; ++r) {
            uint8_t *rowPtr = rawBytes.data() + r * stride * bytesPerSample;
            if (bitsPerSample_ == 8) {
                for (size_t c = samplesPerPixel_; c < stride; ++c) {
                    rowPtr[c] = static_cast<uint8_t>(
                        rowPtr[c] + rowPtr[c - samplesPerPixel_]);
                }
            } else if (bitsPerSample_ == 16) {
                for (size_t c = samplesPerPixel_; c < stride; ++c) {
                    const uint16_t prev = readU16(
                        rowPtr + (c - samplesPerPixel_) * 2, littleEndian_);
                    const uint16_t cur =
                        readU16(rowPtr + c * 2, littleEndian_);
                    const uint16_t sum = static_cast<uint16_t>(prev + cur);
                    if (littleEndian_) {
                        rowPtr[c * 2] = static_cast<uint8_t>(sum & 0xFF);
                        rowPtr[c * 2 + 1] =
                            static_cast<uint8_t>((sum >> 8) & 0xFF);
                    } else {
                        rowPtr[c * 2] = static_cast<uint8_t>((sum >> 8) & 0xFF);
                        rowPtr[c * 2 + 1] = static_cast<uint8_t>(sum & 0xFF);
                    }
                }
            } else if (bitsPerSample_ == 32) {
                for (size_t c = samplesPerPixel_; c < stride; ++c) {
                    const uint32_t prev = readU32(
                        rowPtr + (c - samplesPerPixel_) * 4, littleEndian_);
                    const uint32_t cur =
                        readU32(rowPtr + c * 4, littleEndian_);
                    const uint32_t sum = prev + cur;
                    if (littleEndian_) {
                        rowPtr[c * 4 + 0] = static_cast<uint8_t>(sum & 0xFF);
                        rowPtr[c * 4 + 1] =
                            static_cast<uint8_t>((sum >> 8) & 0xFF);
                        rowPtr[c * 4 + 2] =
                            static_cast<uint8_t>((sum >> 16) & 0xFF);
                        rowPtr[c * 4 + 3] =
                            static_cast<uint8_t>((sum >> 24) & 0xFF);
                    } else {
                        rowPtr[c * 4 + 0] =
                            static_cast<uint8_t>((sum >> 24) & 0xFF);
                        rowPtr[c * 4 + 1] =
                            static_cast<uint8_t>((sum >> 16) & 0xFF);
                        rowPtr[c * 4 + 2] =
                            static_cast<uint8_t>((sum >> 8) & 0xFF);
                        rowPtr[c * 4 + 3] = static_cast<uint8_t>(sum & 0xFF);
                    }
                }
            }
        }
    }

    outPixels.resize(pixelCount);
    const size_t pixelStrideBytes = samplesPerPixel_ * bytesPerSample;
    for (size_t i = 0; i < pixelCount; ++i) {
        const uint8_t *p = rawBytes.data() + i * pixelStrideBytes;
        double v = 0.0;
        if (sampleFormat_ == 3) {
            if (bitsPerSample_ == 32) {
                v = static_cast<double>(readF32(p, littleEndian_));
            } else if (bitsPerSample_ == 64) {
                v = readF64(p, littleEndian_);
            }
        } else if (sampleFormat_ == 2) {
            if (bitsPerSample_ == 8) {
                v = static_cast<double>(static_cast<int8_t>(p[0]));
            } else if (bitsPerSample_ == 16) {
                v = static_cast<double>(
                    static_cast<int16_t>(readU16(p, littleEndian_)));
            } else if (bitsPerSample_ == 32) {
                v = static_cast<double>(
                    static_cast<int32_t>(readU32(p, littleEndian_)));
            }
        } else {
            if (bitsPerSample_ == 8) {
                v = static_cast<double>(p[0]);
            } else if (bitsPerSample_ == 16) {
                v = static_cast<double>(readU16(p, littleEndian_));
            } else if (bitsPerSample_ == 32) {
                v = static_cast<double>(readU32(p, littleEndian_));
            }
        }
        outPixels[i] = static_cast<float>(v);
    }

    return true;
}

bool CogReader::fetchAndDecodeBlock(uint32_t blockIdx,
                                    std::vector<float> &outPixels) const {
    std::vector<uint8_t> compBytes;
    if (!loadOrFetchCompressedBlock(blockIdx, compBytes)) {
        return false;
    }
    return decodeBlockBytes(blockIdx, compBytes, outPixels);
}

bool CogReader::isNoDataPixel(double v) const {
    if (!std::isfinite(v)) {
        return true;
    }
    if (hasNoData_) {
        if (std::isnan(noDataValue_)) {
            return std::isnan(v);
        }
        if (std::abs(v - noDataValue_) <=
            1e-6 * std::max(1.0, std::abs(noDataValue_))) {
            return true;
        }
    }
    if (hasExtraNoData_) {
        if (std::abs(v - extraNoDataValue_) <=
            1e-6 * std::max(1.0, std::abs(extraNoDataValue_))) {
            return true;
        }
    }
    return false;
}

bool CogReader::samplePixelRaw(int64_t px, int64_t py, double &outVal) const {
    if (py < 0 || py >= static_cast<int64_t>(height_)) {
        return false;
    }
    if (wrapsLongitude_) {
        px %= static_cast<int64_t>(width_);
        if (px < 0) {
            px += static_cast<int64_t>(width_);
        }
    } else if (px < 0 || px >= static_cast<int64_t>(width_)) {
        return false;
    }

    const uint32_t bx = static_cast<uint32_t>(px) / blockWidth_;
    const uint32_t by = static_cast<uint32_t>(py) / blockHeight_;
    const uint32_t blockIdx = by * blocksAcross_ + bx;
    const uint32_t lx = static_cast<uint32_t>(px) % blockWidth_;
    const uint32_t ly = static_cast<uint32_t>(py) % blockHeight_;
    const size_t localIdx =
        static_cast<size_t>(ly) * static_cast<size_t>(blockWidth_) +
        static_cast<size_t>(lx);

    auto lookupRam = [&]() -> int {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        auto it = lruMap_.find(blockIdx);
        if (it == lruMap_.end()) {
            return 0; // miss
        }
        lruList_.splice(lruList_.begin(), lruList_, it->second);
        const auto &pixels = it->second->pixels;
        if (localIdx >= pixels.size()) {
            return -1;
        }
        outVal = static_cast<double>(pixels[localIdx]);
        return isNoDataPixel(outVal) ? -1 : 1;
    };

    if (const int r = lookupRam(); r != 0) {
        return r > 0;
    }

    // Deduplicate concurrent fetches for the same blockIdx
    std::shared_ptr<InFlight> flight;
    bool isLeader = false;
    {
        std::lock_guard<std::mutex> lock(inFlightMutex_);
        auto it = inFlight_.find(blockIdx);
        if (it != inFlight_.end()) {
            flight = it->second;
        } else {
            flight = std::make_shared<InFlight>();
            inFlight_[blockIdx] = flight;
            isLeader = true;
        }
    }

    if (!isLeader) {
        std::unique_lock<std::mutex> lk(flight->mtx);
        flight->cv.wait(lk, [&]() { return flight->done; });
        return lookupRam() > 0;
    }

    std::vector<float> decoded;
    const bool fetched = fetchAndDecodeBlock(blockIdx, decoded) &&
                         localIdx < decoded.size();
    bool ok = false;
    if (fetched) {
        outVal = static_cast<double>(decoded[localIdx]);
        ok = !isNoDataPixel(outVal);

        std::lock_guard<std::mutex> lock(cacheMutex_);
        if (lruMap_.find(blockIdx) == lruMap_.end()) {
            if (lruList_.size() >= kMaxCachedBlocks) {
                const uint32_t evictIdx = lruList_.back().blockIdx;
                lruMap_.erase(evictIdx);
                lruList_.pop_back();
            }
            lruList_.push_front(CacheNode{blockIdx, std::move(decoded)});
            lruMap_[blockIdx] = lruList_.begin();
        }
    }

    {
        std::lock_guard<std::mutex> lk(flight->mtx);
        flight->done = true;
    }
    flight->cv.notify_all();
    {
        std::lock_guard<std::mutex> lock(inFlightMutex_);
        inFlight_.erase(blockIdx);
    }

    return ok;
}

bool CogReader::sampleRawWithDist(double latDeg, double lonDeg, double &outVal,
                                  double &outEdgeDistPx) const {
    outEdgeDistPx = 0.0;
    if (!open_) {
        return false;
    }

    const double fx = (lonDeg - tieGeoX_) / scaleX_ + tiePixelX_ - 0.5;
    const double fy = (tieGeoY_ - latDeg) / scaleY_ + tiePixelY_ - 0.5;

    if (fy < -0.5 || fy > static_cast<double>(height_) - 0.5) {
        return false;
    }

    const double fyClamped =
        std::clamp(fy, 0.0, static_cast<double>(height_ - 1));
    const int64_t x0 = static_cast<int64_t>(std::floor(fx));
    const int64_t y0 = static_cast<int64_t>(std::floor(fyClamped));
    const int64_t x1 = x0 + 1;
    const int64_t y1 =
        std::min<int64_t>(y0 + 1, static_cast<int64_t>(height_) - 1);

    const double wx = fx - static_cast<double>(x0);
    const double wy = fyClamped - static_cast<double>(y0);

    const double w[4] = {(1.0 - wx) * (1.0 - wy), wx * (1.0 - wy),
                         (1.0 - wx) * wy, wx * wy};
    const int64_t xs[4] = {x0, x1, x0, x1};
    const int64_t ys[4] = {y0, y0, y1, y1};

    double sumW = 0.0;
    double sumV = 0.0;
    for (int i = 0; i < 4; ++i) {
        if (w[i] <= 0.0) {
            continue;
        }
        double v = 0.0;
        if (samplePixelRaw(xs[i], ys[i], v)) {
            sumW += w[i];
            sumV += w[i] * v;
        }
    }

    if (sumW > 0.0) {
        outVal = sumV / sumW;
        outEdgeDistPx = std::clamp(1.0 - sumW, 0.0, 1.0);
        return std::isfinite(outVal);
    }

    // All 4 bilinear corners were NODATA (e.g., coastal water/lake pixel):
    // search an expanding square ring (radius 1..4 pixels) using continuous
    // inverse-distance weighting from exact fractional (fx, fyClamped) so
    // there are no nearest-neighbor step discontinuities.
    const int64_t cx = static_cast<int64_t>(std::floor(fx + 0.5));
    const int64_t cy = static_cast<int64_t>(std::floor(fyClamped + 0.5));
    for (int64_t r = 1; r <= 4; ++r) {
        double idwSumW = 0.0;
        double idwSumV = 0.0;
        double minDist2 = 1e9;
        for (int64_t dy = -r; dy <= r; ++dy) {
            for (int64_t dx = -r; dx <= r; ++dx) {
                if (std::abs(dx) != r && std::abs(dy) != r) {
                    continue;
                }
                const int64_t px = cx + dx;
                const int64_t py = cy + dy;
                double v = 0.0;
                if (samplePixelRaw(px, py, v)) {
                    const double ddx = static_cast<double>(px) - fx;
                    const double ddy = static_cast<double>(py) - fyClamped;
                    const double d2 = ddx * ddx + ddy * ddy;
                    if (d2 < minDist2) {
                        minDist2 = d2;
                    }
                    const double iw = 1.0 / (d2 + 0.05);
                    idwSumW += iw;
                    idwSumV += iw * v;
                }
            }
        }
        if (idwSumW > 0.0) {
            outVal = idwSumV / idwSumW;
            outEdgeDistPx = std::min(4.0, std::sqrt(minDist2));
            return std::isfinite(outVal);
        }
    }

    return false;
}

bool CogReader::sampleRaw(double latDeg, double lonDeg, double &outVal) const {
    double distPx = 0.0;
    return sampleRawWithDist(latDeg, lonDeg, outVal, distPx);
}

bool CogReader::sample(double latDeg, double lonDeg, double &outVal) const {
    double raw = 0.0;
    if (!sampleRaw(latDeg, lonDeg, raw)) {
        return false;
    }
    outVal = hasGdalScaleOffset_ ? (raw * gdalScale_ + gdalOffset_) : raw;
    return std::isfinite(outVal);
}

bool CogReader::loadCoarseCache(const std::string &coarsePath) const {
    std::ifstream is(coarsePath, std::ios::binary);
    if (!is) {
        return false;
    }
    uint32_t magic = 0;
    uint32_t ver = 0;
    int32_t cw = 0;
    int32_t ch = 0;
    if (!readPod(is, magic) || !readPod(is, ver) || !readPod(is, cw) ||
        !readPod(is, ch) || magic != kCoarseCacheMagic ||
        ver != kCoarseCacheVersion || cw != kCoarseWidth ||
        ch != kCoarseHeight) {
        return false;
    }
    coarseGrid_.resize(static_cast<size_t>(kCoarseWidth) * kCoarseHeight);
    return static_cast<bool>(is.read(
        reinterpret_cast<char *>(coarseGrid_.data()),
        static_cast<std::streamsize>(coarseGrid_.size() * sizeof(float))));
}

void CogReader::saveCoarseCache(const std::string &coarsePath) const {
    const std::string tmp = uniqueTmpPath(coarsePath);
    std::ofstream os(tmp, std::ios::binary);
    if (!os) {
        return;
    }
    const int32_t cw = kCoarseWidth;
    const int32_t ch = kCoarseHeight;
    writePod(os, kCoarseCacheMagic);
    writePod(os, kCoarseCacheVersion);
    writePod(os, cw);
    writePod(os, ch);
    os.write(reinterpret_cast<const char *>(coarseGrid_.data()),
             static_cast<std::streamsize>(coarseGrid_.size() * sizeof(float)));
    os.close();
    std::error_code ec;
    fs::rename(tmp, coarsePath, ec);
    if (ec) {
        fs::remove(tmp, ec);
    }
}

bool CogReader::ensureCoarseReady() const {
    int st = coarseState_.load(std::memory_order_acquire);
    if (st != 0) {
        return st == 1;
    }

    std::lock_guard<std::mutex> lock(coarseMutex_);
    st = coarseState_.load(std::memory_order_relaxed);
    if (st != 0) {
        return st == 1;
    }
    if (!open_) {
        coarseState_.store(-1, std::memory_order_release);
        return false;
    }

    const std::string coarsePath =
        (fs::path(blockCacheDir_) / "coarse.bin").string();
    if (loadCoarseCache(coarsePath)) {
        buildSmoothCoarseGrid();
        coarseState_.store(1, std::memory_order_release);
        return true;
    }

    // Build 720x180 (0.5 deg) coarse overview by sampling 180 latitude rows
    // in parallel across 8 threads (~1-2.5 MB total, ~0.8-1.5s cold, 1ms warm).
    const float kNan = std::numeric_limits<float>::quiet_NaN();
    coarseGrid_.assign(static_cast<size_t>(kCoarseWidth) * kCoarseHeight, kNan);

    std::atomic<int> nextRow{0};
    std::atomic<int> validCells{0};
    constexpr int kWorkers = 8;
    std::vector<std::thread> threads;
    threads.reserve(kWorkers);

    for (int t = 0; t < kWorkers; ++t) {
        threads.emplace_back([&]() {
            while (true) {
                const int cy = nextRow.fetch_add(1, std::memory_order_relaxed);
                if (cy >= kCoarseHeight) {
                    break;
                }
                const double latDeg =
                    90.0 - (static_cast<double>(cy) + 0.5) * 180.0 /
                               static_cast<double>(kCoarseHeight);
                const double fy = (tieGeoY_ - latDeg) / scaleY_ + tiePixelY_ - 0.5;
                if (fy < -0.5 || fy > static_cast<double>(height_) - 0.5) {
                    continue;
                }
                const int64_t py = std::clamp<int64_t>(
                    static_cast<int64_t>(std::llround(fy)), 0,
                    static_cast<int64_t>(height_) - 1);

                // For strip rasters, decode the row once and downsample all 720
                // longitude bins directly from that single row buffer!
                if (!isTiled_ && blockHeight_ == 1) {
                    std::vector<uint8_t> comp;
                    std::vector<float> rowPixels;
                    const uint32_t blockIdx = static_cast<uint32_t>(py);
                    // Read single strip directly (no 4-strip overfetch needed)
                    const std::string diskPath =
                        (fs::path(blockCacheDir_) /
                         ("b_" + std::to_string(blockIdx) + ".bin"))
                            .string();
                    bool haveComp = false;
                    {
                        std::ifstream is(diskPath, std::ios::binary | std::ios::ate);
                        if (is && is.tellg() ==
                                      static_cast<std::streamsize>(
                                          blockByteCounts_[blockIdx])) {
                            is.seekg(0, std::ios::beg);
                            comp.resize(static_cast<size_t>(
                                blockByteCounts_[blockIdx]));
                            haveComp = static_cast<bool>(
                                is.read(reinterpret_cast<char *>(comp.data()),
                                        static_cast<std::streamsize>(comp.size())));
                        }
                    }
                    if (!haveComp) {
                        if (readBytes(blockOffsets_[blockIdx],
                                      blockByteCounts_[blockIdx], comp) &&
                            comp.size() >= blockByteCounts_[blockIdx]) {
                            writeFileAtomic(
                                diskPath, comp.data(),
                                static_cast<size_t>(blockByteCounts_[blockIdx]));
                            haveComp = true;
                        }
                    }
                    if (!haveComp ||
                        !decodeBlockBytes(blockIdx, comp, rowPixels) ||
                        rowPixels.size() < width_) {
                        continue;
                    }

                    int rowValid = 0;
                    const size_t outBase =
                        static_cast<size_t>(cy) * kCoarseWidth;
                    for (int cx = 0; cx < kCoarseWidth; ++cx) {
                        const double lonDeg =
                            -180.0 + (static_cast<double>(cx) + 0.5) * 360.0 /
                                         static_cast<double>(kCoarseWidth);
                        const double fx =
                            (lonDeg - tieGeoX_) / scaleX_ + tiePixelX_ - 0.5;
                        int64_t px = static_cast<int64_t>(std::llround(fx));
                        if (wrapsLongitude_) {
                            px %= static_cast<int64_t>(width_);
                            if (px < 0) px += static_cast<int64_t>(width_);
                        }
                        if (px < 0 || px >= static_cast<int64_t>(width_)) {
                            continue;
                        }
                        const double v =
                            static_cast<double>(rowPixels[static_cast<size_t>(px)]);
                        if (!isNoDataPixel(v)) {
                            coarseGrid_[outBase + static_cast<size_t>(cx)] =
                                static_cast<float>(v);
                            ++rowValid;
                        }
                    }
                    validCells.fetch_add(rowValid, std::memory_order_relaxed);
                } else {
                    int rowValid = 0;
                    const size_t outBase =
                        static_cast<size_t>(cy) * kCoarseWidth;
                    for (int cx = 0; cx < kCoarseWidth; ++cx) {
                        const double lonDeg =
                            -180.0 + (static_cast<double>(cx) + 0.5) * 360.0 /
                                         static_cast<double>(kCoarseWidth);
                        double v = 0.0;
                        if (sampleRaw(latDeg, lonDeg, v)) {
                            coarseGrid_[outBase + static_cast<size_t>(cx)] =
                                static_cast<float>(v);
                            ++rowValid;
                        }
                    }
                    validCells.fetch_add(rowValid, std::memory_order_relaxed);
                }
            }
        });
    }
    for (auto &th : threads) {
        th.join();
    }

    if (validCells.load() == 0) {
        coarseState_.store(-1, std::memory_order_release);
        return false;
    }

    saveCoarseCache(coarsePath);
    buildSmoothCoarseGrid();
    coarseState_.store(1, std::memory_order_release);
    return true;
}

void CogReader::buildSmoothCoarseGrid() const {
    const size_t total = static_cast<size_t>(kCoarseWidth) * kCoarseHeight;
    coarseSmoothGrid_ = coarseGrid_;
    if (coarseSmoothGrid_.size() != total) {
        return;
    }

    std::vector<uint8_t> isOriginal(total, 0);
    std::vector<float> rowMean(kCoarseHeight,
                               std::numeric_limits<float>::quiet_NaN());
    double globalSum = 0.0;
    size_t globalCnt = 0;
    bool hasMissing = false;

    for (int y = 0; y < kCoarseHeight; ++y) {
        const size_t base = static_cast<size_t>(y) * kCoarseWidth;
        double rSum = 0.0;
        int rCnt = 0;
        for (int x = 0; x < kCoarseWidth; ++x) {
            const float v = coarseSmoothGrid_[base + static_cast<size_t>(x)];
            if (std::isfinite(v)) {
                isOriginal[base + static_cast<size_t>(x)] = 1;
                rSum += static_cast<double>(v);
                ++rCnt;
                globalSum += static_cast<double>(v);
                ++globalCnt;
            } else {
                hasMissing = true;
            }
        }
        if (rCnt > 0) {
            rowMean[y] = static_cast<float>(rSum / static_cast<double>(rCnt));
        }
    }

    if (!hasMissing || globalCnt == 0) {
        return;
    }

    const float globalAvg =
        static_cast<float>(globalSum / static_cast<double>(globalCnt));
    for (int y = 0; y < kCoarseHeight; ++y) {
        if (!std::isfinite(rowMean[y])) {
            rowMean[y] = globalAvg;
        }
    }

    // Harmonically diffuse valid land values across coastal/water/ocean NODATA
    // cells using 8-connected Jacobi relaxation (pinned Dirichlet boundary on
    // original valid cells). Produces a C^inf-smooth field across gulfs,
    // inland seas (e.g. Gulf of Venice / Adriatic), and coastal shelves.
    std::vector<float> next = coarseSmoothGrid_;
    constexpr int kOffsets[8][2] = {{-1, 0},  {1, 0},  {0, -1}, {0, 1},
                                    {-1, -1}, {1, -1}, {-1, 1}, {1, 1}};
    constexpr float kWeights[8] = {1.0f,       1.0f,       1.0f,
                                   1.0f,       0.70710678f, 0.70710678f,
                                   0.70710678f, 0.70710678f};

    auto runDiffusionPasses = [&](int passes) {
        for (int pass = 0; pass < passes; ++pass) {
            for (int y = 0; y < kCoarseHeight; ++y) {
                const size_t base = static_cast<size_t>(y) * kCoarseWidth;
                for (int x = 0; x < kCoarseWidth; ++x) {
                    const size_t idx = base + static_cast<size_t>(x);
                    if (isOriginal[idx]) {
                        continue;
                    }
                    float sumW = 0.0f;
                    float sumV = 0.0f;
                    for (int k = 0; k < 8; ++k) {
                        const int ny = y + kOffsets[k][1];
                        if (ny < 0 || ny >= kCoarseHeight) {
                            continue;
                        }
                        int nx = x + kOffsets[k][0];
                        if (nx < 0) nx += kCoarseWidth;
                        if (nx >= kCoarseWidth) nx -= kCoarseWidth;
                        const float nv =
                            coarseSmoothGrid_[static_cast<size_t>(ny) *
                                                  kCoarseWidth +
                                              static_cast<size_t>(nx)];
                        if (std::isfinite(nv)) {
                            sumW += kWeights[k];
                            sumV += kWeights[k] * nv;
                        }
                    }
                    if (sumW > 0.0f) {
                        next[idx] = sumV / sumW;
                    }
                }
            }
            coarseSmoothGrid_.swap(next);
            // Keep original cells pinned in both buffers
            for (size_t i = 0; i < total; ++i) {
                if (isOriginal[i]) {
                    next[i] = coarseGrid_[i];
                }
            }
        }
    };

    runDiffusionPasses(20);

    // Seed any remaining far-open-ocean cells (> 10 deg from land) with smooth
    // zonal latitude mean and run 6 extra relaxation passes so the transition
    // from coastal shelf to open ocean has zero discontinuity.
    bool filledAnyFarOcean = false;
    for (int y = 0; y < kCoarseHeight; ++y) {
        const size_t base = static_cast<size_t>(y) * kCoarseWidth;
        for (int x = 0; x < kCoarseWidth; ++x) {
            const size_t idx = base + static_cast<size_t>(x);
            if (!std::isfinite(coarseSmoothGrid_[idx])) {
                coarseSmoothGrid_[idx] = rowMean[y];
                next[idx] = rowMean[y];
                filledAnyFarOcean = true;
            }
        }
    }
    if (filledAnyFarOcean) {
        runDiffusionPasses(6);
    }
}

bool CogReader::sampleRawCoarse(double latDeg, double lonDeg,
                                double &outVal) const {
    if (!ensureCoarseReady()) {
        return false;
    }

    const auto &grid =
        (coarseSmoothGrid_.size() ==
         static_cast<size_t>(kCoarseWidth) * kCoarseHeight)
            ? coarseSmoothGrid_
            : coarseGrid_;

    double lon = std::fmod(lonDeg + 180.0, 360.0);
    if (lon < 0.0) {
        lon += 360.0;
    }
    const double fx = lon * (static_cast<double>(kCoarseWidth) / 360.0) - 0.5;
    const double fy =
        (90.0 - std::clamp(latDeg, -90.0, 90.0)) *
            (static_cast<double>(kCoarseHeight) / 180.0) -
        0.5;

    const double fyClamped =
        std::clamp(fy, 0.0, static_cast<double>(kCoarseHeight - 1));
    const int x0 = static_cast<int>(std::floor(fx));
    const int y0 = static_cast<int>(std::floor(fyClamped));
    const int x1 = x0 + 1;
    const int y1 = std::min(y0 + 1, kCoarseHeight - 1);

    const double wx = fx - static_cast<double>(x0);
    const double wy = fyClamped - static_cast<double>(y0);

    auto at = [&](int x, int y, double &v) -> bool {
        const int yc = std::clamp(y, 0, kCoarseHeight - 1);
        int xm = x % kCoarseWidth;
        if (xm < 0) xm += kCoarseWidth;
        const float f =
            grid[static_cast<size_t>(yc) * kCoarseWidth + static_cast<size_t>(xm)];
        if (!std::isfinite(f)) {
            return false;
        }
        v = static_cast<double>(f);
        return true;
    };

    // Clamped Catmull-Rom bicubic interpolation when all 4x4 neighbors are
    // valid: C^1-smooth with zero 0.5-deg blockiness and zero overshoot.
    double p[4][4];
    bool all16Valid = true;
    for (int j = 0; j < 4 && all16Valid; ++j) {
        for (int i = 0; i < 4; ++i) {
            if (!at(x0 + i - 1, y0 + j - 1, p[j][i])) {
                all16Valid = false;
                break;
            }
        }
    }
    if (all16Valid) {
        auto catmull = [](double a, double b, double c, double d,
                          double t) -> double {
            const double t2 = t * t;
            const double t3 = t2 * t;
            return 0.5 * ((2.0 * b) + (-a + c) * t +
                          (2.0 * a - 5.0 * b + 4.0 * c - d) * t2 +
                          (-a + 3.0 * b - 3.0 * c + d) * t3);
        };
        double rowVals[4];
        for (int j = 0; j < 4; ++j) {
            rowVals[j] = catmull(p[j][0], p[j][1], p[j][2], p[j][3], wx);
        }
        const double bicubic =
            catmull(rowVals[0], rowVals[1], rowVals[2], rowVals[3], wy);
        const double lo =
            std::min({p[1][1], p[1][2], p[2][1], p[2][2]});
        const double hi =
            std::max({p[1][1], p[1][2], p[2][1], p[2][2]});
        outVal = std::clamp(bicubic, lo, hi);
        return std::isfinite(outVal);
    }

    // Fallback: smooth bilinear interpolation skipping any NODATA corners
    const double w[4] = {(1.0 - wx) * (1.0 - wy), wx * (1.0 - wy),
                         (1.0 - wx) * wy, wx * wy};
    const int xs[4] = {x0, x1, x0, x1};
    const int ys[4] = {y0, y0, y1, y1};

    double sumW = 0.0;
    double sumV = 0.0;
    for (int i = 0; i < 4; ++i) {
        if (w[i] <= 0.0) continue;
        double v = 0.0;
        if (at(xs[i], ys[i], v)) {
            sumW += w[i];
            sumV += w[i] * v;
        }
    }
    if (sumW > 0.0) {
        outVal = sumV / sumW;
        return std::isfinite(outVal);
    }

    // Continuous fractional-coordinate IDW ring fill (never nearest-neighbor)
    const int cx = static_cast<int>(std::floor(fx + 0.5));
    const int cy = static_cast<int>(std::floor(fyClamped + 0.5));
    for (int r = 1; r <= 4; ++r) {
        double idwW = 0.0;
        double idwV = 0.0;
        for (int dy = -r; dy <= r; ++dy) {
            for (int dx = -r; dx <= r; ++dx) {
                if (std::abs(dx) != r && std::abs(dy) != r) continue;
                const int gx = cx + dx;
                const int gy = cy + dy;
                double v = 0.0;
                if (at(gx, gy, v)) {
                    const double ddx = static_cast<double>(gx) - fx;
                    const double ddy = static_cast<double>(gy) - fyClamped;
                    const double iw = 1.0 / (ddx * ddx + ddy * ddy + 0.05);
                    idwW += iw;
                    idwV += iw * v;
                }
            }
        }
        if (idwW > 0.0) {
            outVal = idwV / idwW;
            return std::isfinite(outVal);
        }
    }
    return false;
}

bool CogReader::sampleCoarse(double latDeg, double lonDeg,
                             double &outVal) const {
    double raw = 0.0;
    if (!sampleRawCoarse(latDeg, lonDeg, raw)) {
        return false;
    }
    outVal = hasGdalScaleOffset_ ? (raw * gdalScale_ + gdalOffset_) : raw;
    return std::isfinite(outVal);
}
