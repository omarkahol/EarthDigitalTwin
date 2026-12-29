#pragma once

#include "camera.hpp"
#include "map_style.hpp"
#include "tile_geometry.hpp"

#include <SDL3/SDL.h>

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

struct FT_LibraryRec_;
struct FT_FaceRec_;

struct LabelVertex {
    float x, y;
    float u, v;
    float r, g, b, a;
};

class LabelRenderer {
  public:
    LabelRenderer() = default;
    ~LabelRenderer();

    LabelRenderer(const LabelRenderer &) = delete;
    LabelRenderer &operator=(const LabelRenderer &) = delete;

    bool init(SDL_GPUDevice *device, SDL_Window *window,
              const std::string &shaderPath);
    void destroy();

    // Projects, filters, collision-culls, and uploads visible map labels for this frame.
    // Must be called BEFORE the main render pass.
    void prepareFrame(SDL_GPUCommandBuffer *cmd, const EarthCamera &camera,
                      const std::vector<const MapLabel *> &candidates,
                      uint8_t currentZoom, const MapStyle &style,
                      float viewportW, float viewportH);

    // Draws prepared labels inside the main render pass.
    void draw(SDL_GPURenderPass *pass, SDL_GPUCommandBuffer *cmd,
              float viewportW, float viewportH);

  private:
    struct GlyphInfo {
        float u0, v0, u1, v1;
        float width, height;
        float bearingX, bearingY;
        float advance;
    };

    const GlyphInfo *getOrRasterizeGlyph(uint32_t codepoint);
    float measureTextWidth(const std::string &utf8, float scale);
    void emitText(const std::string &utf8, float x, float y, float scale,
                  const glm::vec4 &color);

    SDL_GPUDevice *device_{nullptr};
    SDL_GPUGraphicsPipeline *pipeline_{nullptr};
    SDL_GPUTexture *atlasTex_{nullptr};
    SDL_GPUSampler *sampler_{nullptr};
    SDL_GPUBuffer *vertexBuffer_{nullptr};
    SDL_GPUTransferBuffer *vertexTransfer_{nullptr};
    SDL_GPUTransferBuffer *atlasTransfer_{nullptr};

    FT_LibraryRec_ *ftLib_{nullptr};
    FT_FaceRec_ *ftFace_{nullptr};

    static constexpr uint32_t kAtlasSize = 1024;
    static constexpr uint32_t kFontPixelSize = 28;
    static constexpr uint32_t kMaxLabelVertices = 65536;

    std::vector<uint8_t> atlasPixels_;
    uint32_t packX_{2};
    uint32_t packY_{2};
    uint32_t packRowH_{0};
    bool atlasDirty_{false};

    std::unordered_map<uint32_t, GlyphInfo> glyphs_;
    std::vector<LabelVertex> frameVerts_;
    uint32_t uploadedVertCount_{0};
};
