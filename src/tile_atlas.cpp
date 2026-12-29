#include "tile_atlas.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <unordered_set>

namespace {

constexpr uint32_t kMaxScratchVertices = 524288;
constexpr SDL_GPUTextureFormat kAtlasFormat = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;

std::string readFile(const std::string &path) {
    std::ifstream f(path, std::ios::in | std::ios::binary);
    if (!f) return {};
    std::ostringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

} // namespace

TileAtlas::~TileAtlas() { destroy(); }

bool TileAtlas::init(SDL_GPUDevice *device, const std::string &shaderPath) {
    device_ = device;

    const std::string src = readFile(shaderPath);
    if (src.empty()) {
        std::cerr << "TileAtlas: failed to read " << shaderPath << '\n';
        return false;
    }

    auto makeShader = [&](SDL_GPUShaderStage stage, const char *entry) {
        SDL_GPUShaderCreateInfo info{};
        info.code_size = src.size();
        info.code = reinterpret_cast<const Uint8 *>(src.data());
        info.entrypoint = entry;
        info.format = SDL_GPU_SHADERFORMAT_MSL;
        info.stage = stage;
        return SDL_CreateGPUShader(device_, &info);
    };

    SDL_GPUShader *vs = makeShader(SDL_GPU_SHADERSTAGE_VERTEX, "tile_raster_vs");
    SDL_GPUShader *fs = makeShader(SDL_GPU_SHADERSTAGE_FRAGMENT, "tile_raster_fs");
    if (!vs || !fs) {
        if (vs) SDL_ReleaseGPUShader(device_, vs);
        if (fs) SDL_ReleaseGPUShader(device_, fs);
        std::cerr << "TileAtlas: shader creation failed: " << SDL_GetError()
                  << '\n';
        return false;
    }

    SDL_GPUVertexBufferDescription vbDesc{};
    vbDesc.slot = 0;
    vbDesc.pitch = sizeof(TileVertex);
    vbDesc.input_rate = SDL_GPU_VERTEXINPUTRATE_VERTEX;

    SDL_GPUVertexAttribute attrs[2]{};
    attrs[0].location = 0;
    attrs[0].buffer_slot = 0;
    attrs[0].format = SDL_GPU_VERTEXELEMENTFORMAT_FLOAT2;
    attrs[0].offset = offsetof(TileVertex, x);
    attrs[1].location = 1;
    attrs[1].buffer_slot = 0;
    attrs[1].format = SDL_GPU_VERTEXELEMENTFORMAT_FLOAT4;
    attrs[1].offset = offsetof(TileVertex, r);

    SDL_GPUColorTargetDescription colorDesc{};
    colorDesc.format = kAtlasFormat;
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
    pipeInfo.vertex_input_state.num_vertex_attributes = 2;
    pipeInfo.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pipeInfo.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    pipeInfo.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    pipeInfo.multisample_state.sample_count = SDL_GPU_SAMPLECOUNT_4;
    pipeInfo.target_info.color_target_descriptions = &colorDesc;
    pipeInfo.target_info.num_color_targets = 1;

    rasterPipeline_ = SDL_CreateGPUGraphicsPipeline(device_, &pipeInfo);
    SDL_ReleaseGPUShader(device_, vs);
    SDL_ReleaseGPUShader(device_, fs);
    if (!rasterPipeline_) {
        std::cerr << "TileAtlas: pipeline creation failed: " << SDL_GetError()
                  << '\n';
        return false;
    }

    SDL_GPUTextureCreateInfo msaaInfo{};
    msaaInfo.type = SDL_GPU_TEXTURETYPE_2D;
    msaaInfo.format = kAtlasFormat;
    msaaInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    msaaInfo.width = kTileSize;
    msaaInfo.height = kTileSize;
    msaaInfo.layer_count_or_depth = 1;
    msaaInfo.num_levels = 1;
    msaaInfo.sample_count = SDL_GPU_SAMPLECOUNT_4;
    msaaTarget_ = SDL_CreateGPUTexture(device_, &msaaInfo);

    SDL_GPUTextureCreateInfo atlasInfo{};
    atlasInfo.type = SDL_GPU_TEXTURETYPE_2D_ARRAY;
    atlasInfo.format = kAtlasFormat;
    atlasInfo.usage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    atlasInfo.width = kTileSize;
    atlasInfo.height = kTileSize;
    atlasInfo.layer_count_or_depth = kMaxSlots;
    atlasInfo.num_levels = 1;
    atlasInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

    baseAtlas_ = SDL_CreateGPUTexture(device_, &atlasInfo);
    overlayAtlas_ = SDL_CreateGPUTexture(device_, &atlasInfo);

    SDL_GPUSamplerCreateInfo sampInfo{};
    sampInfo.min_filter = SDL_GPU_FILTER_LINEAR;
    sampInfo.mag_filter = SDL_GPU_FILTER_LINEAR;
    sampInfo.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    sampInfo.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    sampInfo.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    sampInfo.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    sampler_ = SDL_CreateGPUSampler(device_, &sampInfo);

    const uint32_t scratchBytes = kMaxScratchVertices * sizeof(TileVertex);
    SDL_GPUBufferCreateInfo vbInfo{};
    vbInfo.usage = SDL_GPU_BUFFERUSAGE_VERTEX;
    vbInfo.size = scratchBytes;
    scratchVB_ = SDL_CreateGPUBuffer(device_, &vbInfo);

    SDL_GPUTransferBufferCreateInfo txInfo{};
    txInfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD;
    txInfo.size = scratchBytes;
    scratchTransfer_ = SDL_CreateGPUTransferBuffer(device_, &txInfo);

    if (!msaaTarget_ || !baseAtlas_ || !overlayAtlas_ || !sampler_ ||
        !scratchVB_ || !scratchTransfer_) {
        std::cerr << "TileAtlas: GPU resource creation failed: "
                  << SDL_GetError() << '\n';
        destroy();
        return false;
    }

    return true;
}

void TileAtlas::destroy() {
    if (!device_) return;
    if (scratchTransfer_) SDL_ReleaseGPUTransferBuffer(device_, scratchTransfer_);
    if (scratchVB_) SDL_ReleaseGPUBuffer(device_, scratchVB_);
    if (sampler_) SDL_ReleaseGPUSampler(device_, sampler_);
    if (overlayAtlas_) SDL_ReleaseGPUTexture(device_, overlayAtlas_);
    if (baseAtlas_) SDL_ReleaseGPUTexture(device_, baseAtlas_);
    if (msaaTarget_) SDL_ReleaseGPUTexture(device_, msaaTarget_);
    if (rasterPipeline_) SDL_ReleaseGPUGraphicsPipeline(device_, rasterPipeline_);

    scratchTransfer_ = nullptr;
    scratchVB_ = nullptr;
    sampler_ = nullptr;
    overlayAtlas_ = nullptr;
    baseAtlas_ = nullptr;
    msaaTarget_ = nullptr;
    rasterPipeline_ = nullptr;
    device_ = nullptr;
    tileToSlot_.clear();
    for (auto &s : slots_) {
        s = {};
    }
}

bool TileAtlas::hasTileAtStyle(TileId id, uint64_t styleVer) const {
    const auto it = tileToSlot_.find(id);
    if (it == tileToSlot_.end()) return false;
    return slots_[it->second].styledVersion == styleVer;
}

void TileAtlas::touchTiles(const std::vector<TileId> &tiles) {
    ++frameCounter_;
    for (const TileId &id : tiles) {
        if (const auto it = tileToSlot_.find(id); it != tileToSlot_.end()) {
            slots_[it->second].lastUsedFrame = frameCounter_;
        }
    }
}

uint32_t TileAtlas::allocateSlot(TileId id) {
    if (const auto it = tileToSlot_.find(id); it != tileToSlot_.end()) {
        slots_[it->second].lastUsedFrame = frameCounter_;
        return it->second;
    }

    for (uint32_t i = 0; i < kMaxSlots; ++i) {
        if (!slots_[i].occupied) {
            slots_[i].id = id;
            slots_[i].lastUsedFrame = frameCounter_;
            slots_[i].occupied = true;
            tileToSlot_[id] = i;
            return i;
        }
    }

    uint32_t victim = 0;
    uint64_t oldest = UINT64_MAX;
    for (uint32_t i = 0; i < kMaxSlots; ++i) {
        if (slots_[i].id.z <= 1) continue;
        if (slots_[i].lastUsedFrame < oldest) {
            oldest = slots_[i].lastUsedFrame;
            victim = i;
        }
    }

    tileToSlot_.erase(slots_[victim].id);
    slots_[victim] = {};
    slots_[victim].id = id;
    slots_[victim].lastUsedFrame = frameCounter_;
    slots_[victim].occupied = true;
    tileToSlot_[id] = victim;
    return victim;
}

std::vector<ReadyTile> TileAtlas::rasterizeReadyTiles(
    SDL_GPUCommandBuffer *cmd, const std::vector<ReadyTile> &tiles,
    const MapStyle &style, uint64_t currentStyleVer) {
    std::vector<ReadyTile> skipped;
    if (tiles.empty()) return skipped;

    struct DrawJob {
        uint32_t slot;
        uint32_t baseOffset;
        uint32_t baseCount;
        uint32_t overlayOffset;
        uint32_t overlayCount;
    };

    std::vector<DrawJob> jobs;
    jobs.reserve(tiles.size());

    auto *mapped = static_cast<TileVertex *>(
        SDL_MapGPUTransferBuffer(device_, scratchTransfer_, true));
    if (!mapped) return skipped;

    uint32_t cursor = 0;
    for (const auto &rt : tiles) {
        if (rt.styleVersion != currentStyleVer) continue;
        const uint32_t need = static_cast<uint32_t>(
            rt.geom.baseVerts.size() + rt.geom.overlayVerts.size());
        if (need > kMaxScratchVertices) {
            continue; // single tile larger than scratch buffer cannot fit
        }
        if (cursor + need > kMaxScratchVertices) {
            skipped.push_back(rt);
            continue;
        }

        const uint32_t slot = allocateSlot(rt.id);
        slots_[slot].styledVersion = rt.styleVersion;
        slots_[slot].labels = rt.labels;

        DrawJob job{};
        job.slot = slot;
        job.baseOffset = cursor;
        job.baseCount = static_cast<uint32_t>(rt.geom.baseVerts.size());
        if (job.baseCount > 0) {
            std::memcpy(mapped + cursor, rt.geom.baseVerts.data(),
                        job.baseCount * sizeof(TileVertex));
            cursor += job.baseCount;
        }

        job.overlayOffset = cursor;
        job.overlayCount = static_cast<uint32_t>(rt.geom.overlayVerts.size());
        if (job.overlayCount > 0) {
            std::memcpy(mapped + cursor, rt.geom.overlayVerts.data(),
                        job.overlayCount * sizeof(TileVertex));
            cursor += job.overlayCount;
        }

        jobs.push_back(job);
    }

    SDL_UnmapGPUTransferBuffer(device_, scratchTransfer_);
    if (jobs.empty()) return skipped;

    if (cursor > 0) {
        SDL_GPUCopyPass *copyPass = SDL_BeginGPUCopyPass(cmd);
        SDL_GPUTransferBufferLocation srcLoc{};
        srcLoc.transfer_buffer = scratchTransfer_;
        srcLoc.offset = 0;
        SDL_GPUBufferRegion dstReg{};
        dstReg.buffer = scratchVB_;
        dstReg.offset = 0;
        dstReg.size = cursor * sizeof(TileVertex);
        SDL_UploadToGPUBuffer(copyPass, &srcLoc, &dstReg, true);
        SDL_EndGPUCopyPass(copyPass);
    }

    auto renderLayer = [&](SDL_GPUTexture *targetAtlas, uint32_t slot,
                           SDL_FColor clearColor, uint32_t firstVert,
                           uint32_t vertCount) {
        SDL_GPUColorTargetInfo ct{};
        ct.texture = msaaTarget_;
        ct.clear_color = clearColor;
        ct.load_op = SDL_GPU_LOADOP_CLEAR;
        ct.store_op = SDL_GPU_STOREOP_RESOLVE;
        ct.resolve_texture = targetAtlas;
        ct.resolve_layer = slot;
        ct.resolve_mip_level = 0;
        ct.cycle = true;

        SDL_GPURenderPass *pass = SDL_BeginGPURenderPass(cmd, &ct, 1, nullptr);
        if (vertCount > 0) {
            SDL_BindGPUGraphicsPipeline(pass, rasterPipeline_);
            SDL_GPUBufferBinding vb{};
            vb.buffer = scratchVB_;
            vb.offset = 0;
            SDL_BindGPUVertexBuffers(pass, 0, &vb, 1);
            SDL_DrawGPUPrimitives(pass, vertCount, 1, firstVert, 0);
        }
        SDL_EndGPURenderPass(pass);
    };

    const SDL_FColor landClear = style.landClearColor();
    constexpr SDL_FColor kTransparentClear{0.0f, 0.0f, 0.0f, 0.0f};

    for (const auto &job : jobs) {
        renderLayer(baseAtlas_, job.slot, landClear, job.baseOffset,
                    job.baseCount);
        renderLayer(overlayAtlas_, job.slot, kTransparentClear,
                    job.overlayOffset, job.overlayCount);
    }
    return skipped;
}

void TileAtlas::collectLabels(const std::vector<TileId> &visible,
                              std::vector<const MapLabel *> &out) const {
    out.clear();
    std::unordered_set<uint32_t> visitedSlots;

    for (TileId id : visible) {
        TileId cur = id;
        bool foundPrimary = false;
        while (true) {
            const auto it = tileToSlot_.find(cur);
            if (it != tileToSlot_.end()) {
                if (visitedSlots.insert(it->second).second) {
                    const auto &lbls = slots_[it->second].labels;
                    for (const auto &l : lbls) {
                        // From ancestor tiles, keep major cities/towns/countries as context
                        if (!foundPrimary || l.kind == LabelKind::City ||
                            l.kind == LabelKind::Town ||
                            l.kind == LabelKind::Country) {
                            out.push_back(&l);
                        }
                    }
                }
                if (!foundPrimary) {
                    foundPrimary = true;
                    // Also check 1-2 levels up so city names never vanish when zoomed in
                    if (cur.z <= 2) break;
                } else {
                    break;
                }
            }
            if (cur.z == 0) break;
            cur = cur.parent();
        }
    }
}

TileLookupGrid TileAtlas::buildLookupGrid(uint8_t zoom, double centerTileX,
                                          double centerTileY) const {
    TileLookupGrid grid;
    grid.zoom = zoom;

    const int32_t dim = 1 << zoom;
    const int32_t cx = static_cast<int32_t>(std::floor(centerTileX));
    const int32_t cy = static_cast<int32_t>(std::floor(centerTileY));

    if (dim <= static_cast<int32_t>(TileLookupGrid::kDim)) {
        grid.originX = 0;
        grid.originY = 0;
    } else {
        grid.originX = cx - static_cast<int32_t>(TileLookupGrid::kDim / 2);
        grid.originY = std::clamp(
            cy - static_cast<int32_t>(TileLookupGrid::kDim / 2), 0,
            dim - static_cast<int32_t>(TileLookupGrid::kDim));
    }

    for (uint32_t gy = 0; gy < TileLookupGrid::kDim; ++gy) {
        const int32_t ty = grid.originY + static_cast<int32_t>(gy);
        for (uint32_t gx = 0; gx < TileLookupGrid::kDim; ++gx) {
            glm::vec4 entry{0.0f, 0.0f, 1.0f, -1.0f};
            if (ty >= 0 && ty < dim &&
                (dim > static_cast<int32_t>(TileLookupGrid::kDim) ||
                 static_cast<int32_t>(gx) < dim)) {
                int32_t tx = (grid.originX + static_cast<int32_t>(gx)) % dim;
                if (tx < 0) tx += dim;

                uint8_t curZ = zoom;
                uint32_t curX = static_cast<uint32_t>(tx);
                uint32_t curY = static_cast<uint32_t>(ty);
                float uvScale = 1.0f;
                float uvOffX = 0.0f;
                float uvOffY = 0.0f;

                while (true) {
                    const auto it = tileToSlot_.find({curZ, curX, curY});
                    if (it != tileToSlot_.end()) {
                        entry = {uvOffX, uvOffY, uvScale,
                                 static_cast<float>(it->second)};
                        break;
                    }
                    if (curZ == 0) break;
                    uvOffX = uvOffX * 0.5f + ((curX & 1u) ? 0.5f : 0.0f);
                    uvOffY = uvOffY * 0.5f + ((curY & 1u) ? 0.5f : 0.0f);
                    uvScale *= 0.5f;
                    curX >>= 1;
                    curY >>= 1;
                    --curZ;
                }
            }
            grid.entries[gy * TileLookupGrid::kDim + gx] = entry;
        }
    }

    return grid;
}
