#pragma once

#include "tile_source.hpp"

#include <cstdint>
#include <deque>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

// Official PMTiles v3 Hilbert-curve mapping from (z, x, y) -> 64-bit tile ID.
uint64_t pmtilesZxyToTileId(uint8_t z, uint32_t x, uint32_t y);

// PMTiles v3 TileSource supporting both local .pmtiles files and remote HTTP Range archives.
class PMTilesSource final : public TileSource {
  public:
    explicit PMTilesSource(const std::string &pathOrUrl);

    bool isValid() const { return valid_; }
    std::string cacheNamespace() const override { return namespace_; }
    bool fetchTile(TileId id, std::vector<uint8_t> &outBytes) override;

  private:
    struct DirEntry {
        uint64_t tileId{0};
        uint64_t offset{0};
        uint32_t length{0};
        uint32_t runLength{0};
    };

    bool readRange(uint64_t offset, uint64_t length,
                   std::vector<uint8_t> &out) const;
    bool loadDirectory(uint64_t offset, uint64_t length,
                       std::vector<DirEntry> &out) const;

    std::string uri_;
    std::string namespace_;
    bool isRemote_{false};
    bool valid_{false};

    uint64_t rootDirOffset_{0};
    uint64_t rootDirLength_{0};
    uint64_t leafDirsOffset_{0};
    uint64_t tileDataOffset_{0};
    uint8_t internalCompression_{2};
    uint8_t minZoom_{0};
    uint8_t maxZoom_{14};

    std::vector<DirEntry> rootDir_;
    mutable std::mutex leafMutex_;
    mutable std::unordered_map<uint64_t, std::vector<DirEntry>> leafCache_;
    mutable std::deque<uint64_t> leafCacheOrder_;
};
