#include "tile_source.hpp"
#include "http_utils.hpp"

#include <filesystem>
#include <fstream>
#include <iostream>

namespace {

constexpr const char *kTileJsonUrl = "https://tiles.openfreemap.org/planet";

bool httpGet(const std::string &url, std::vector<uint8_t> &outBytes,
             long &httpCode) {
    return http_utils::httpGetBytes(url, outBytes, httpCode, 15L, true);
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
