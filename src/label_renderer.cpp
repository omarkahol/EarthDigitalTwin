#include "label_renderer.hpp"

#include <ft2build.h>
#include FT_FREETYPE_H

#include <glm/glm.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numbers>
#include <sstream>
#include <unordered_set>

namespace {

constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kDegToRad = kPi / 180.0;

struct LabelUniforms {
    glm::vec2 viewportSize;
    glm::vec2 pad;
};

struct Rect {
    float x0, y0, x1, y1;
    bool overlaps(const Rect &o) const {
        return x0 < o.x1 && x1 > o.x0 && y0 < o.y1 && y1 > o.y0;
    }
};

std::string readFile(const std::string &path) {
    std::ifstream f(path, std::ios::in | std::ios::binary);
    if (!f) return {};
    std::ostringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

// Decodes one UTF-8 codepoint and advances `i`.
uint32_t nextUtf8(const std::string &s, size_t &i) {
    const uint8_t c0 = static_cast<uint8_t>(s[i++]);
    if (c0 < 0x80) return c0;
    if ((c0 & 0xE0) == 0xC0 && i < s.size()) {
        const uint8_t c1 = static_cast<uint8_t>(s[i++]);
        return ((c0 & 0x1Fu) << 6) | (c1 & 0x3Fu);
    }
    if ((c0 & 0xF0) == 0xE0 && i + 1 < s.size()) {
        const uint8_t c1 = static_cast<uint8_t>(s[i++]);
        const uint8_t c2 = static_cast<uint8_t>(s[i++]);
        return ((c0 & 0x0Fu) << 12) | ((c1 & 0x3Fu) << 6) | (c2 & 0x3Fu);
    }
    if ((c0 & 0xF8) == 0xF0 && i + 2 < s.size()) {
        const uint8_t c1 = static_cast<uint8_t>(s[i++]);
        const uint8_t c2 = static_cast<uint8_t>(s[i++]);
        const uint8_t c3 = static_cast<uint8_t>(s[i++]);
        return ((c0 & 0x07u) << 18) | ((c1 & 0x3Fu) << 12) |
               ((c2 & 0x3Fu) << 6) | (c3 & 0x3Fu);
    }
    return '?';
}

} // namespace

LabelRenderer::~LabelRenderer() { destroy(); }

bool LabelRenderer::init(SDL_GPUDevice *device, SDL_Window *window,
                         const std::string &shaderPath) {
    device_ = device;

    if (FT_Init_FreeType(&ftLib_) != 0) {
        std::cerr << "LabelRenderer: FT_Init_FreeType failed\n";
        return false;
    }

    const char *fontCandidates[] = {
        "/System/Library/Fonts/HelveticaNeue.ttc",
        "/System/Library/Fonts/SFNS.ttf",
        "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
    };

    for (const char *path : fontCandidates) {
        if (FT_New_Face(ftLib_, path, 0, &ftFace_) == 0) {
            break;
        }
    }
    if (!ftFace_) {
        std::cerr << "LabelRenderer: could not load any system font\n";
        destroy();
        return false;
    }

    FT_Set_Pixel_Sizes(ftFace_, 0, kFontPixelSize);

    const std::string src = readFile(shaderPath);
    if (src.empty()) {
        std::cerr << "LabelRenderer: failed to read " << shaderPath << '\n';
        destroy();
        return false;
    }

    auto makeShader = [&](SDL_GPUShaderStage stage, const char *entry,
                          uint32_t ubufs, uint32_t samps) {
        SDL_GPUShaderCreateInfo info{};
        info.code_size = src.size();
        info.code = reinterpret_cast<const Uint8 *>(src.data());
        info.entrypoint = entry;
        info.format = SDL_GPU_SHADERFORMAT_MSL;
        info.stage = stage;
        info.num_uniform_buffers = ubufs;
        info.num_samplers = samps;
        return SDL_CreateGPUShader(device_, &info);
    };

    SDL_GPUShader *vs =
        makeShader(SDL_GPU_SHADERSTAGE_VERTEX, "label_vs", 1, 0);
    SDL_GPUShader *fs =
        makeShader(SDL_GPU_SHADERSTAGE_FRAGMENT, "label_fs", 0, 1);
    if (!vs || !fs) {
        if (vs) SDL_ReleaseGPUShader(device_, vs);
        if (fs) SDL_ReleaseGPUShader(device_, fs);
        destroy();
        return false;
    }

    SDL_GPUVertexBufferDescription vbDesc{};
    vbDesc.slot = 0;
    vbDesc.pitch = sizeof(LabelVertex);
    vbDesc.input_rate = SDL_GPU_VERTEXINPUTRATE_VERTEX;

    SDL_GPUVertexAttribute attrs[3]{};
    attrs[0].location = 0;
    attrs[0].buffer_slot = 0;
    attrs[0].format = SDL_GPU_VERTEXELEMENTFORMAT_FLOAT2;
    attrs[0].offset = offsetof(LabelVertex, x);
    attrs[1].location = 1;
    attrs[1].buffer_slot = 0;
    attrs[1].format = SDL_GPU_VERTEXELEMENTFORMAT_FLOAT2;
    attrs[1].offset = offsetof(LabelVertex, u);
    attrs[2].location = 2;
    attrs[2].buffer_slot = 0;
    attrs[2].format = SDL_GPU_VERTEXELEMENTFORMAT_FLOAT4;
    attrs[2].offset = offsetof(LabelVertex, r);

    SDL_GPUColorTargetDescription colorDesc{};
    colorDesc.format = SDL_GetGPUSwapchainTextureFormat(device_, window);
    colorDesc.blend_state.enable_blend = true;
    colorDesc.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA;
    colorDesc.blend_state.dst_color_blendfactor =
        SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    colorDesc.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
    colorDesc.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    colorDesc.blend_state.dst_alpha_blendfactor =
        SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    colorDesc.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

    SDL_GPUGraphicsPipelineCreateInfo pipeInfo{};
    pipeInfo.vertex_shader = vs;
    pipeInfo.fragment_shader = fs;
    pipeInfo.vertex_input_state.vertex_buffer_descriptions = &vbDesc;
    pipeInfo.vertex_input_state.num_vertex_buffers = 1;
    pipeInfo.vertex_input_state.vertex_attributes = attrs;
    pipeInfo.vertex_input_state.num_vertex_attributes = 3;
    pipeInfo.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pipeInfo.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    pipeInfo.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    pipeInfo.target_info.color_target_descriptions = &colorDesc;
    pipeInfo.target_info.num_color_targets = 1;

    pipeline_ = SDL_CreateGPUGraphicsPipeline(device_, &pipeInfo);
    SDL_ReleaseGPUShader(device_, vs);
    SDL_ReleaseGPUShader(device_, fs);

    SDL_GPUTextureCreateInfo texInfo{};
    texInfo.type = SDL_GPU_TEXTURETYPE_2D;
    texInfo.format = SDL_GPU_TEXTUREFORMAT_R8_UNORM;
    texInfo.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    texInfo.width = kAtlasSize;
    texInfo.height = kAtlasSize;
    texInfo.layer_count_or_depth = 1;
    texInfo.num_levels = 1;
    texInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
    atlasTex_ = SDL_CreateGPUTexture(device_, &texInfo);

    SDL_GPUSamplerCreateInfo sampInfo{};
    sampInfo.min_filter = SDL_GPU_FILTER_LINEAR;
    sampInfo.mag_filter = SDL_GPU_FILTER_LINEAR;
    sampInfo.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    sampInfo.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    sampler_ = SDL_CreateGPUSampler(device_, &sampInfo);

    const uint32_t vbBytes = kMaxLabelVertices * sizeof(LabelVertex);
    SDL_GPUBufferCreateInfo vbInfo{};
    vbInfo.usage = SDL_GPU_BUFFERUSAGE_VERTEX;
    vbInfo.size = vbBytes;
    vertexBuffer_ = SDL_CreateGPUBuffer(device_, &vbInfo);

    SDL_GPUTransferBufferCreateInfo vtxInfo{};
    vtxInfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD;
    vtxInfo.size = vbBytes;
    vertexTransfer_ = SDL_CreateGPUTransferBuffer(device_, &vtxInfo);

    SDL_GPUTransferBufferCreateInfo atxInfo{};
    atxInfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD;
    atxInfo.size = kAtlasSize * kAtlasSize;
    atlasTransfer_ = SDL_CreateGPUTransferBuffer(device_, &atxInfo);

    atlasPixels_.assign(kAtlasSize * kAtlasSize, 0);

    if (!pipeline_ || !atlasTex_ || !sampler_ || !vertexBuffer_ ||
        !vertexTransfer_ || !atlasTransfer_) {
        std::cerr << "LabelRenderer: GPU resource creation failed: "
                  << SDL_GetError() << '\n';
        destroy();
        return false;
    }

    // Pre-populate ASCII + Latin-1 Supplement so atlas rarely needs runtime uploads
    for (uint32_t cp = 32; cp < 127; ++cp) {
        getOrRasterizeGlyph(cp);
    }
    for (uint32_t cp = 0x00A0; cp <= 0x00FF; ++cp) {
        getOrRasterizeGlyph(cp);
    }

    return true;
}

void LabelRenderer::destroy() {
    if (device_) {
        if (atlasTransfer_) SDL_ReleaseGPUTransferBuffer(device_, atlasTransfer_);
        if (vertexTransfer_)
            SDL_ReleaseGPUTransferBuffer(device_, vertexTransfer_);
        if (vertexBuffer_) SDL_ReleaseGPUBuffer(device_, vertexBuffer_);
        if (sampler_) SDL_ReleaseGPUSampler(device_, sampler_);
        if (atlasTex_) SDL_ReleaseGPUTexture(device_, atlasTex_);
        if (pipeline_) SDL_ReleaseGPUGraphicsPipeline(device_, pipeline_);
    }
    atlasTransfer_ = nullptr;
    vertexTransfer_ = nullptr;
    vertexBuffer_ = nullptr;
    sampler_ = nullptr;
    atlasTex_ = nullptr;
    pipeline_ = nullptr;
    device_ = nullptr;

    if (ftFace_) {
        FT_Done_Face(ftFace_);
        ftFace_ = nullptr;
    }
    if (ftLib_) {
        FT_Done_FreeType(ftLib_);
        ftLib_ = nullptr;
    }
    glyphs_.clear();
}

const LabelRenderer::GlyphInfo *
LabelRenderer::getOrRasterizeGlyph(uint32_t codepoint) {
    if (const auto it = glyphs_.find(codepoint); it != glyphs_.end()) {
        return &it->second;
    }

    if (!ftFace_) return nullptr;
    // Skip codepoints missing from the font instead of rendering tofu boxes (.notdef)
    if (FT_Get_Char_Index(ftFace_, codepoint) == 0) {
        return nullptr;
    }
    if (FT_Load_Char(ftFace_, codepoint, FT_LOAD_RENDER) != 0) {
        return nullptr;
    }

    const FT_GlyphSlot g = ftFace_->glyph;
    const uint32_t bw = g->bitmap.width;
    const uint32_t bh = g->bitmap.rows;

    if (packX_ + bw + 2 >= kAtlasSize) {
        packX_ = 2;
        packY_ += packRowH_ + 2;
        packRowH_ = 0;
    }
    if (packY_ + bh + 2 >= kAtlasSize) {
        return nullptr; // Atlas full
    }

    for (uint32_t row = 0; row < bh; ++row) {
        std::memcpy(atlasPixels_.data() + (packY_ + row) * kAtlasSize + packX_,
                    g->bitmap.buffer + row * g->bitmap.pitch, bw);
    }

    const float inv = 1.0f / static_cast<float>(kAtlasSize);
    GlyphInfo info{};
    info.u0 = packX_ * inv;
    info.v0 = packY_ * inv;
    info.u1 = (packX_ + bw) * inv;
    info.v1 = (packY_ + bh) * inv;
    info.width = static_cast<float>(bw);
    info.height = static_cast<float>(bh);
    info.bearingX = static_cast<float>(g->bitmap_left);
    info.bearingY = static_cast<float>(g->bitmap_top);
    info.advance = static_cast<float>(g->advance.x >> 6);

    packX_ += bw + 2;
    packRowH_ = std::max(packRowH_, bh);
    atlasDirty_ = true;

    auto [it, _] = glyphs_.emplace(codepoint, info);
    return &it->second;
}

float LabelRenderer::measureTextWidth(const std::string &utf8, float scale) {
    float w = 0.0f;
    size_t i = 0;
    while (i < utf8.size()) {
        const uint32_t cp = nextUtf8(utf8, i);
        if (const GlyphInfo *g = getOrRasterizeGlyph(cp)) {
            w += g->advance * scale;
        }
    }
    return w;
}

void LabelRenderer::emitText(const std::string &utf8, float x, float y,
                             float scale, const glm::vec4 &c) {
    float penX = x;
    size_t i = 0;
    while (i < utf8.size()) {
        const uint32_t cp = nextUtf8(utf8, i);
        const GlyphInfo *g = getOrRasterizeGlyph(cp);
        if (!g) continue;

        if (g->width > 0.0f && g->height > 0.0f &&
            frameVerts_.size() + 6 <= kMaxLabelVertices) {
            const float x0 = penX + g->bearingX * scale;
            const float y0 = y - g->bearingY * scale;
            const float x1 = x0 + g->width * scale;
            const float y1 = y0 + g->height * scale;

            frameVerts_.push_back({x0, y0, g->u0, g->v0, c.r, c.g, c.b, c.a});
            frameVerts_.push_back({x0, y1, g->u0, g->v1, c.r, c.g, c.b, c.a});
            frameVerts_.push_back({x1, y0, g->u1, g->v0, c.r, c.g, c.b, c.a});
            frameVerts_.push_back({x1, y0, g->u1, g->v0, c.r, c.g, c.b, c.a});
            frameVerts_.push_back({x0, y1, g->u0, g->v1, c.r, c.g, c.b, c.a});
            frameVerts_.push_back({x1, y1, g->u1, g->v1, c.r, c.g, c.b, c.a});
        }
        penX += g->advance * scale;
    }
}

void LabelRenderer::prepareFrame(SDL_GPUCommandBuffer *cmd,
                                 const EarthCamera &camera,
                                 const std::vector<const MapLabel *> &candidates,
                                 uint8_t currentZoom, const MapStyle &style,
                                 float viewportW, float viewportH) {
    frameVerts_.clear();
    uploadedVertCount_ = 0;

    if (!style.showLabels || !pipeline_ || candidates.empty() ||
        viewportW <= 0.0f || viewportH <= 0.0f) {
        return;
    }

    // Filter by zoom so every scale from whole planet -> streets has useful labels
    std::vector<const MapLabel *> sorted;
    sorted.reserve(candidates.size());
    for (const MapLabel *l : candidates) {
        switch (l->kind) {
        case LabelKind::Country:
            if (currentZoom > 6) continue;
            break;
        case LabelKind::State:
            if (currentZoom < 4 || currentZoom > 8) continue;
            break;
        case LabelKind::City:
            if (currentZoom <= 3 && l->rank > 3) continue;
            break;
        case LabelKind::Town:
            if (currentZoom < 7) continue;
            break;
        case LabelKind::Suburb:
            if (currentZoom < 10) continue;
            break;
        case LabelKind::Water:
            if (currentZoom > 10) continue;
            if (currentZoom <= 3 && l->rank > 3) continue;
            break;
        case LabelKind::Street:
            if (currentZoom < 11) continue;
            if (currentZoom == 11 && l->rank > 3) continue;
            break;
        }
        sorted.push_back(l);
    }

    std::sort(sorted.begin(), sorted.end(), [](const MapLabel *a, const MapLabel *b) {
        if (a->kind != b->kind) return static_cast<int>(a->kind) < static_cast<int>(b->kind);
        if (a->rank != b->rank) return a->rank < b->rank;
        return a->text < b->text;
    });

    const double h = camera.altitudeRadiusUnits();
    const double onePlusH = 1.0 + h;
    const double exactHorizon = 1.0 / onePlusH;
    // Scale limb margin proportionally to (1 - exactHorizon) so it never exceeds 1.0 at low altitude
    const double horizonCos = exactHorizon + (1.0 - exactHorizon) * 0.05;
    const double tanHalfFov = std::tan(camera.fovYRad() * 0.5);
    const double aspect = static_cast<double>(viewportW) / viewportH;

    const glm::dvec3 east = camera.localEast();
    const glm::dvec3 north = camera.localNorth();
    const glm::dvec3 normal = camera.surfaceNormal();

    const glm::vec4 textColor = style.labelTextColor();
    const glm::vec4 haloColor = style.labelHaloColor();
    const glm::vec4 waterColor = (style.theme == ThemePreset::CartoLight)
                                     ? glm::vec4(0.16f, 0.36f, 0.56f, 0.85f)
                                     : glm::vec4(0.42f, 0.70f, 0.94f, 0.78f);
    const glm::vec4 streetColor = (style.theme == ThemePreset::CartoLight)
                                      ? glm::vec4(0.20f, 0.22f, 0.26f, 0.90f)
                                      : glm::vec4(0.76f, 0.84f, 0.92f, 0.86f);

    // Reserve top-left HUD box so labels never collide with the scale bar
    std::vector<Rect> placed;
    placed.push_back({0.0f, 0.0f, 440.0f, 118.0f});

    std::unordered_set<std::string> seenNames;
    constexpr size_t kMaxLabelsPerFrame = 65;
    size_t placedCount = 0;

    for (const MapLabel *lbl : sorted) {
        if (placedCount >= kMaxLabelsPerFrame) break;
        if (!seenNames.insert(lbl->text).second) continue;

        const double latRad = lbl->latDeg * kDegToRad;
        const double lonRad = lbl->lonDeg * kDegToRad;
        const double cosLat = std::cos(latRad);
        const glm::dvec3 pWorld{
            cosLat * std::cos(lonRad),
            std::sin(latRad),
            -cosLat * std::sin(lonRad),
        };

        const double lz = glm::dot(pWorld, normal);
        if (lz <= horizonCos) continue;

        const double lx = glm::dot(pWorld, east);
        const double ly = glm::dot(pWorld, north);
        const double depth = onePlusH - lz;
        if (depth <= 1e-9) continue;

        const double ndcX = (lx / depth) / (aspect * tanHalfFov);
        const double ndcY = (ly / depth) / tanHalfFov;
        if (std::abs(ndcX) > 0.96 || std::abs(ndcY) > 0.94) continue;

        const float sx = static_cast<float>((ndcX * 0.5 + 0.5) * viewportW);
        const float sy = static_cast<float>((0.5 - ndcY * 0.5) * viewportH);

        float scale = 0.44f;
        glm::vec4 col = textColor;
        switch (lbl->kind) {
        case LabelKind::Country:
            scale = 0.56f;
            break;
        case LabelKind::State:
            scale = 0.46f;
            col.a *= 0.78f;
            break;
        case LabelKind::City:
            scale = (lbl->rank <= 2) ? 0.52f : 0.46f;
            break;
        case LabelKind::Town:
            scale = 0.43f;
            col.a *= 0.88f;
            break;
        case LabelKind::Suburb:
            scale = 0.40f;
            col.a *= 0.80f;
            break;
        case LabelKind::Water:
            scale = (lbl->rank <= 1) ? 0.50f : 0.42f;
            col = waterColor;
            break;
        case LabelKind::Street:
            scale = 0.38f;
            col = streetColor;
            break;
        }

        const float textW = measureTextWidth(lbl->text, scale);
        const float textH = kFontPixelSize * scale;
        const float x0 = sx - textW * 0.5f;
        const float baselineY = sy + textH * 0.35f;

        const Rect box{x0 - 8.0f, sy - textH * 0.65f - 5.0f,
                       x0 + textW + 8.0f, sy + textH * 0.55f + 5.0f};
        bool collides = false;
        for (const auto &r : placed) {
            if (box.overlaps(r)) {
                collides = true;
                break;
            }
        }
        if (collides) continue;

        placed.push_back(box);
        ++placedCount;

        // 4-tap halo for crisp contrast over both Dark and Light themes
        emitText(lbl->text, x0 - 1.0f, baselineY, scale, haloColor);
        emitText(lbl->text, x0 + 1.0f, baselineY, scale, haloColor);
        emitText(lbl->text, x0, baselineY - 1.0f, scale, haloColor);
        emitText(lbl->text, x0, baselineY + 1.0f, scale, haloColor);
        emitText(lbl->text, x0, baselineY, scale, col);
    }

    // Upload glyph atlas if new Unicode glyphs were rasterized this frame
    if (atlasDirty_) {
        void *mapped = SDL_MapGPUTransferBuffer(device_, atlasTransfer_, true);
        if (mapped) {
            std::memcpy(mapped, atlasPixels_.data(), atlasPixels_.size());
            SDL_UnmapGPUTransferBuffer(device_, atlasTransfer_);

            SDL_GPUCopyPass *cp = SDL_BeginGPUCopyPass(cmd);
            SDL_GPUTextureTransferInfo src{};
            src.transfer_buffer = atlasTransfer_;
            src.offset = 0;
            SDL_GPUTextureRegion dst{};
            dst.texture = atlasTex_;
            dst.w = kAtlasSize;
            dst.h = kAtlasSize;
            dst.d = 1;
            SDL_UploadToGPUTexture(cp, &src, &dst, true);
            SDL_EndGPUCopyPass(cp);
            atlasDirty_ = false;
        }
    }

    if (!frameVerts_.empty()) {
        uploadedVertCount_ = static_cast<uint32_t>(frameVerts_.size());
        const uint32_t bytes = uploadedVertCount_ * sizeof(LabelVertex);
        void *mapped = SDL_MapGPUTransferBuffer(device_, vertexTransfer_, true);
        if (mapped) {
            std::memcpy(mapped, frameVerts_.data(), bytes);
            SDL_UnmapGPUTransferBuffer(device_, vertexTransfer_);

            SDL_GPUCopyPass *cp = SDL_BeginGPUCopyPass(cmd);
            SDL_GPUTransferBufferLocation src{};
            src.transfer_buffer = vertexTransfer_;
            src.offset = 0;
            SDL_GPUBufferRegion dst{};
            dst.buffer = vertexBuffer_;
            dst.offset = 0;
            dst.size = bytes;
            SDL_UploadToGPUBuffer(cp, &src, &dst, true);
            SDL_EndGPUCopyPass(cp);
        } else {
            uploadedVertCount_ = 0;
        }
    }
}

void LabelRenderer::draw(SDL_GPURenderPass *pass, SDL_GPUCommandBuffer *cmd,
                         float viewportW, float viewportH) {
    if (uploadedVertCount_ == 0 || !pipeline_) return;

    LabelUniforms u{};
    u.viewportSize = {viewportW, viewportH};
    SDL_PushGPUVertexUniformData(cmd, 0, &u, sizeof(u));

    SDL_BindGPUGraphicsPipeline(pass, pipeline_);
    SDL_GPUTextureSamplerBinding samp{atlasTex_, sampler_};
    SDL_BindGPUFragmentSamplers(pass, 0, &samp, 1);

    SDL_GPUBufferBinding vb{vertexBuffer_, 0};
    SDL_BindGPUVertexBuffers(pass, 0, &vb, 1);
    SDL_DrawGPUPrimitives(pass, uploadedVertCount_, 1, 0, 0);
}
