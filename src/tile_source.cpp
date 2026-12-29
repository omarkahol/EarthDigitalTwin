#include "tile_source.hpp"

#include <curl/curl.h>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <mutex>

namespace {

constexpr const char *kTileJsonUrl = "https://tiles.openfreemap.org/planet";
constexpr const char *kUserAgent = "EarthMeteoViewer/0.1 (SDL3-GPU)";

size_t curlWriteCallback(void *ptr, size_t size, size_t nmemb, void *userdata) {
    const size_t total = size * nmemb;
    auto *out = static_cast<std::vector<uint8_t> *>(userdata);
    const auto *bytes = static_cast<const uint8_t *>(ptr);
    out->insert(out->end(), bytes, bytes + total);
    return total;
}

CURL *threadLocalCurl() {
    thread_local struct CurlGuard {
        CURL *handle{nullptr};
        CurlGuard() { handle = curl_easy_init(); }
        ~CurlGuard() {
            if (handle) curl_easy_cleanup(handle);
        }
    } guard;
    return guard.handle;
}

bool httpGet(const std::string &url, std::vector<uint8_t> &outBytes,
             long &httpCode) {
    CURL *curl = threadLocalCurl();
    if (!curl) return false;

    outBytes.clear();
    curl_easy_reset(curl);
    curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl, CURLOPT_USERAGENT, kUserAgent);
    curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
    curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 5L);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, 15L);
    curl_easy_setopt(curl, CURLOPT_ACCEPT_ENCODING, ""); // let curl handle gzip if HTTP-encoded
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, curlWriteCallback);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &outBytes);
    curl_easy_setopt(curl, CURLOPT_NOSIGNAL, 1L);

    const CURLcode res = curl_easy_perform(curl);
    httpCode = 0;
    curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &httpCode);
    return (res == CURLE_OK) && (httpCode >= 200 && httpCode < 300);
}

std::string replaceToken(std::string s, const std::string &token,
                         const std::string &val) {
    const size_t pos = s.find(token);
    if (pos != std::string::npos) {
        s.replace(pos, token.size(), val);
    }
    return s;
}

// Extracts the first URL inside "tiles":["..."] from TileJSON without a JSON lib.
std::string parseTileUrlFromJson(const std::string &json) {
    const size_t keyPos = json.find("\"tiles\"");
    if (keyPos == std::string::npos) return {};
    const size_t bracketPos = json.find('[', keyPos);
    if (bracketPos == std::string::npos) return {};
    const size_t q1 = json.find('"', bracketPos);
    if (q1 == std::string::npos) return {};
    const size_t q2 = json.find('"', q1 + 1);
    if (q2 == std::string::npos) return {};
    return json.substr(q1 + 1, q2 - q1 - 1);
}

} // namespace

OpenFreeMapSource::OpenFreeMapSource(const std::string &cacheDir) {
    static std::once_flag curlInitFlag;
    std::call_once(curlInitFlag, []() { curl_global_init(CURL_GLOBAL_DEFAULT); });
    urlTemplate_ = resolveTileTemplate(cacheDir);
}

std::string OpenFreeMapSource::resolveTileTemplate(const std::string &cacheDir) {
    const std::filesystem::path cachedUrlPath =
        std::filesystem::path(cacheDir) / cacheNamespace() / "tilejson_url.txt";

    std::vector<uint8_t> body;
    long code = 0;
    if (httpGet(kTileJsonUrl, body, code)) {
        const std::string json(body.begin(), body.end());
        const std::string tmpl = parseTileUrlFromJson(json);
        if (!tmpl.empty()) {
            std::error_code ec;
            std::filesystem::create_directories(cachedUrlPath.parent_path(), ec);
            std::ofstream out(cachedUrlPath, std::ios::trunc);
            if (out) out << tmpl;
            return tmpl;
        }
    }

    // Fallback to previously cached TileJSON URL when offline
    std::ifstream in(cachedUrlPath);
    if (in) {
        std::string tmpl;
        std::getline(in, tmpl);
        if (!tmpl.empty()) return tmpl;
    }

    std::cerr << "Warning: Could not resolve OpenFreeMap TileJSON URL\n";
    return {};
}

bool OpenFreeMapSource::fetchTile(TileId id, std::vector<uint8_t> &outBytes) {
    if (urlTemplate_.empty()) return false;

    std::string url = urlTemplate_;
    url = replaceToken(url, "{z}", std::to_string(id.z));
    url = replaceToken(url, "{x}", std::to_string(id.x));
    url = replaceToken(url, "{y}", std::to_string(id.y));

    long code = 0;
    if (httpGet(url, outBytes, code)) {
        return true;
    }
    // 204 No Content / 404 on ocean-only tiles means valid empty tile
    if (code == 204 || code == 404) {
        outBytes.clear();
        return true;
    }
    return false;
}
