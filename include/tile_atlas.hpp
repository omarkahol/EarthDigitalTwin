#pragma once

#include "map_style.hpp"
#include "tile_cache.hpp"
#include "tile_geometry.hpp"
#include "tile_id.hpp"

#include <SDL3/SDL.h>
#include <glm/vec4.hpp>

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

struct TileLookupGrid {
    static constexpr uint32_t kDim = 16;
    uint8_t zoom{1};
    int32_t originX{0};
    int32_t originY{0};
    glm::vec4 entries[kDim * kDim]{};
};

class TileAtlas {
  public:
    static constexpr uint32_t kTileSize = 512;
    static constexpr uint32_t kMaxSlots = 256;

    TileAtlas() = default;
    ~TileAtlas();

    TileAtlas(const TileAtlas &) = delete;
    TileAtlas &operator=(const TileAtlas &) = delete;

    bool init(SDL_GPUDevice *device, const std::string &shaderPath);
    void destroy();

    bool hasTileAtStyle(TileId id, uint64_t styleVer) const;
    void touchTiles(const std::vector<TileId> &tiles);

    // Uploads and rasterizes pre-triangulated worker tiles (fast: zero earcut on main thread).
    // Returns any tiles skipped because the scratch vertex buffer was full this frame.
    std::vector<ReadyTile> rasterizeReadyTiles(SDL_GPUCommandBuffer *cmd,
                                               const std::vector<ReadyTile> &tiles,
                                               const MapStyle &style,
                                               uint64_t currentStyleVer);

    // Collects pointers to labels from visible tiles (and loaded ancestors) with zero copies.
    void collectLabels(const std::vector<TileId> &visible,
                       std::vector<const MapLabel *> &out) const;

    TileLookupGrid buildLookupGrid(uint8_t zoom, double centerTileX,
                                   double centerTileY) const;

    SDL_GPUTexture *baseTexture() const { return baseAtlas_; }
    SDL_GPUTexture *overlayTexture() const { return overlayAtlas_; }
    SDL_GPUSampler *sampler() const { return sampler_; }

  private:
    uint32_t allocateSlot(TileId id);

    SDL_GPUDevice *device_{nullptr};
    SDL_GPUGraphicsPipeline *rasterPipeline_{nullptr};
    SDL_GPUTexture *msaaTarget_{nullptr};
    SDL_GPUTexture *baseAtlas_{nullptr};
    SDL_GPUTexture *overlayAtlas_{nullptr};
    SDL_GPUSampler *sampler_{nullptr};
    SDL_GPUBuffer *scratchVB_{nullptr};
    SDL_GPUTransferBuffer *scratchTransfer_{nullptr};

    struct SlotEntry {
        TileId id{};
        uint64_t lastUsedFrame{0};
        uint64_t styledVersion{0};
        bool occupied{false};
        std::vector<MapLabel> labels;
    };

    SlotEntry slots_[kMaxSlots]{};
    std::unordered_map<TileId, uint32_t, TileIdHash> tileToSlot_;
    uint64_t frameCounter_{1};
};
