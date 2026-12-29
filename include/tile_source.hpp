#pragma once

#include "tile_id.hpp"

#include <cstdint>
#include <string>
#include <vector>

class TileSource {
  public:
    virtual ~TileSource() = default;
    virtual std::string cacheNamespace() const = 0;
    virtual bool fetchTile(TileId id, std::vector<uint8_t> &outBytes) = 0;
};

// Streams OpenMapTiles-schema vector tiles from OpenFreeMap (free, no API key).
class OpenFreeMapSource final : public TileSource {
  public:
    explicit OpenFreeMapSource(const std::string &cacheDir);
    std::string cacheNamespace() const override { return "openfreemap"; }
    bool fetchTile(TileId id, std::vector<uint8_t> &outBytes) override;

  private:
    std::string resolveTileTemplate(const std::string &cacheDir);
    std::string urlTemplate_;
};
