#include "wind_particles.hpp"

#include <glm/vec4.hpp>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr uint32_t kComputeThreadgroupSize = 64;
constexpr double kPi = std::numbers::pi_v<double>;

struct WindParticle {
    glm::vec4 prevPosAge;   // xyz = previous unit sphere pos, w = age in [0, 1)
    glm::vec4 currPosSpeed; // xyz = current unit sphere pos,  w = speed (m/s)
};

struct WindComputeUniforms {
    float dt;
    float speedScale;
    float ageRate;
    float pad0;
    uint32_t particleCount;
    uint32_t frameIndex;
    uint32_t texWidth;
    uint32_t texHeight;
};

struct WindRenderUniforms {
    glm::vec4 camEast;   // xyz = localEast,     w = onePlusH (1 + h)
    glm::vec4 camNorth;  // xyz = localNorth,    w = horizonCos
    glm::vec4 camNormal; // xyz = surfaceNormal, w = tanHalfFov
    glm::vec4 params;    // x = aspect, y = opacity, z = halfWidthBase, w = 0
};

std::string loadShaderText(const std::string &path) {
    std::ifstream file(path, std::ios::in | std::ios::binary);
    if (!file) {
        return {};
    }
    std::ostringstream ss;
    ss << file.rdbuf();
    return ss.str();
}

// Simple deterministic PRNG (xorshift32) for initial sphere seeding
uint32_t xorshift32(uint32_t &state) {
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state;
}

float rand01(uint32_t &state) {
    return static_cast<float>(xorshift32(state) & 0x00FFFFFFu) /
           static_cast<float>(0x01000000u);
}

} // namespace

WindParticleSystem::~WindParticleSystem() { destroy(); }

bool WindParticleSystem::init(SDL_GPUDevice *device, SDL_Window *window) {
    destroy();
    if (!device || !window) {
        return false;
    }
    device_ = device;

    // 1. Create compute pipeline (shaders/wind_compute.metal)
    const std::string computeSrc = loadShaderText("shaders/wind_compute.metal");
    if (computeSrc.empty()) {
        std::cerr << "WindParticleSystem: failed to read "
                     "shaders/wind_compute.metal\n";
        destroy();
        return false;
    }

    SDL_GPUComputePipelineCreateInfo compInfo{};
    compInfo.code_size = computeSrc.size();
    compInfo.code = reinterpret_cast<const Uint8 *>(computeSrc.data());
    compInfo.entrypoint = "wind_advect_cs";
    compInfo.format = SDL_GPU_SHADERFORMAT_MSL;
    compInfo.num_samplers = 1;
    compInfo.num_readonly_storage_textures = 0;
    compInfo.num_readonly_storage_buffers = 0;
    compInfo.num_readwrite_storage_textures = 0;
    compInfo.num_readwrite_storage_buffers = 1;
    compInfo.num_uniform_buffers = 1;
    compInfo.threadcount_x = kComputeThreadgroupSize;
    compInfo.threadcount_y = 1;
    compInfo.threadcount_z = 1;

    computePipeline_ = SDL_CreateGPUComputePipeline(device_, &compInfo);
    if (!computePipeline_) {
        std::cerr << "WindParticleSystem: SDL_CreateGPUComputePipeline failed: "
                  << SDL_GetError() << '\n';
        destroy();
        return false;
    }

    // 2. Create graphics pipeline (shaders/wind_render.metal)
    const std::string renderSrc = loadShaderText("shaders/wind_render.metal");
    if (renderSrc.empty()) {
        std::cerr << "WindParticleSystem: failed to read "
                     "shaders/wind_render.metal\n";
        destroy();
        return false;
    }

    SDL_GPUShaderCreateInfo vsInfo{};
    vsInfo.code_size = renderSrc.size();
    vsInfo.code = reinterpret_cast<const Uint8 *>(renderSrc.data());
    vsInfo.entrypoint = "wind_vs";
    vsInfo.format = SDL_GPU_SHADERFORMAT_MSL;
    vsInfo.stage = SDL_GPU_SHADERSTAGE_VERTEX;
    vsInfo.num_uniform_buffers = 1;
    vsInfo.num_storage_buffers = 1;

    SDL_GPUShaderCreateInfo fsInfo{};
    fsInfo.code_size = renderSrc.size();
    fsInfo.code = reinterpret_cast<const Uint8 *>(renderSrc.data());
    fsInfo.entrypoint = "wind_fs";
    fsInfo.format = SDL_GPU_SHADERFORMAT_MSL;
    fsInfo.stage = SDL_GPU_SHADERSTAGE_FRAGMENT;
    fsInfo.num_uniform_buffers = 0;
    fsInfo.num_samplers = 0;

    SDL_GPUShader *vs = SDL_CreateGPUShader(device_, &vsInfo);
    SDL_GPUShader *fs = SDL_CreateGPUShader(device_, &fsInfo);
    if (!vs || !fs) {
        std::cerr << "WindParticleSystem: SDL_CreateGPUShader failed: "
                  << SDL_GetError() << '\n';
        if (vs) SDL_ReleaseGPUShader(device_, vs);
        if (fs) SDL_ReleaseGPUShader(device_, fs);
        destroy();
        return false;
    }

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
    pipeInfo.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pipeInfo.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    pipeInfo.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    pipeInfo.target_info.color_target_descriptions = &colorDesc;
    pipeInfo.target_info.num_color_targets = 1;

    renderPipeline_ = SDL_CreateGPUGraphicsPipeline(device_, &pipeInfo);
    SDL_ReleaseGPUShader(device_, vs);
    SDL_ReleaseGPUShader(device_, fs);
    if (!renderPipeline_) {
        std::cerr
            << "WindParticleSystem: SDL_CreateGPUGraphicsPipeline failed: "
            << SDL_GetError() << '\n';
        destroy();
        return false;
    }

    // 3. Create particle storage buffer (compute RW + vertex storage read)
    const uint32_t particleBytes =
        kParticleCount * static_cast<uint32_t>(sizeof(WindParticle));
    SDL_GPUBufferCreateInfo bufInfo{};
    bufInfo.usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                    SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                    SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
    bufInfo.size = particleBytes;
    particleBuffer_ = SDL_CreateGPUBuffer(device_, &bufInfo);
    if (!particleBuffer_) {
        std::cerr << "WindParticleSystem: SDL_CreateGPUBuffer failed: "
                  << SDL_GetError() << '\n';
        destroy();
        return false;
    }

    // 4. Create nearest sampler for RG32F wind texture (manual bilinear in CS)
    SDL_GPUSamplerCreateInfo sampInfo{};
    sampInfo.min_filter = SDL_GPU_FILTER_NEAREST;
    sampInfo.mag_filter = SDL_GPU_FILTER_NEAREST;
    sampInfo.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
    sampInfo.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    windSampler_ = SDL_CreateGPUSampler(device_, &sampInfo);
    if (!windSampler_) {
        std::cerr << "WindParticleSystem: SDL_CreateGPUSampler failed: "
                  << SDL_GetError() << '\n';
        destroy();
        return false;
    }

    // 5. Seed initial particles uniformly on S^2 and upload to GPU
    std::vector<WindParticle> initial(kParticleCount);
    uint32_t rng = 0xA341316Cu;
    for (uint32_t i = 0; i < kParticleCount; ++i) {
        const double z = 2.0 * static_cast<double>(rand01(rng)) - 1.0;
        const double phi = 2.0 * kPi * static_cast<double>(rand01(rng));
        const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        const float px = static_cast<float>(r * std::cos(phi));
        const float py = static_cast<float>(z);
        const float pz = static_cast<float>(r * std::sin(phi));
        const float age = rand01(rng);

        initial[i].prevPosAge = glm::vec4(px, py, pz, age);
        initial[i].currPosSpeed = glm::vec4(px, py, pz, 0.0f);
    }

    SDL_GPUTransferBufferCreateInfo txInfo{};
    txInfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD;
    txInfo.size = particleBytes;
    SDL_GPUTransferBuffer *initTransfer =
        SDL_CreateGPUTransferBuffer(device_, &txInfo);
    if (!initTransfer) {
        std::cerr << "WindParticleSystem: init transfer buffer failed: "
                  << SDL_GetError() << '\n';
        destroy();
        return false;
    }

    void *mapped = SDL_MapGPUTransferBuffer(device_, initTransfer, false);
    if (mapped) {
        std::memcpy(mapped, initial.data(), particleBytes);
        SDL_UnmapGPUTransferBuffer(device_, initTransfer);

        SDL_GPUCommandBuffer *cmd = SDL_AcquireGPUCommandBuffer(device_);
        if (cmd) {
            SDL_GPUCopyPass *cp = SDL_BeginGPUCopyPass(cmd);
            SDL_GPUTransferBufferLocation src{};
            src.transfer_buffer = initTransfer;
            src.offset = 0;
            SDL_GPUBufferRegion dst{};
            dst.buffer = particleBuffer_;
            dst.offset = 0;
            dst.size = particleBytes;
            SDL_UploadToGPUBuffer(cp, &src, &dst, false);
            SDL_EndGPUCopyPass(cp);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
    }
    SDL_ReleaseGPUTransferBuffer(device_, initTransfer);

    return true;
}

void WindParticleSystem::destroy() {
    if (device_) {
        if (windTransfer_) {
            SDL_ReleaseGPUTransferBuffer(device_, windTransfer_);
        }
        if (windSampler_) {
            SDL_ReleaseGPUSampler(device_, windSampler_);
        }
        if (windTex_) {
            SDL_ReleaseGPUTexture(device_, windTex_);
        }
        if (particleBuffer_) {
            SDL_ReleaseGPUBuffer(device_, particleBuffer_);
        }
        if (renderPipeline_) {
            SDL_ReleaseGPUGraphicsPipeline(device_, renderPipeline_);
        }
        if (computePipeline_) {
            SDL_ReleaseGPUComputePipeline(device_, computePipeline_);
        }
    }

    windTransfer_ = nullptr;
    windSampler_ = nullptr;
    windTex_ = nullptr;
    particleBuffer_ = nullptr;
    renderPipeline_ = nullptr;
    computePipeline_ = nullptr;
    device_ = nullptr;

    windTexW_ = 0;
    windTexH_ = 0;
    windTransferBytes_ = 0;
    frameIndex_ = 0;
    hasWindField_ = false;
}

void WindParticleSystem::uploadWindField(SDL_GPUCommandBuffer *cmd, int width,
                                         int height, const float *uvData) {
    if (!device_ || !cmd || !uvData || width <= 0 || height <= 0) {
        return;
    }

    const uint32_t uW = static_cast<uint32_t>(width);
    const uint32_t uH = static_cast<uint32_t>(height);
    const uint32_t byteSize = uW * uH * 2u * static_cast<uint32_t>(sizeof(float));

    if (!windTex_ || windTexW_ != width || windTexH_ != height) {
        if (windTex_) {
            SDL_ReleaseGPUTexture(device_, windTex_);
            windTex_ = nullptr;
        }

        SDL_GPUTextureCreateInfo texInfo{};
        texInfo.type = SDL_GPU_TEXTURETYPE_2D;
        texInfo.format = SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT;
        texInfo.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
        texInfo.width = uW;
        texInfo.height = uH;
        texInfo.layer_count_or_depth = 1;
        texInfo.num_levels = 1;
        texInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

        windTex_ = SDL_CreateGPUTexture(device_, &texInfo);
        if (!windTex_) {
            std::cerr << "WindParticleSystem: SDL_CreateGPUTexture failed: "
                      << SDL_GetError() << '\n';
            windTexW_ = 0;
            windTexH_ = 0;
            return;
        }
        windTexW_ = width;
        windTexH_ = height;
    }

    if (!windTransfer_ || windTransferBytes_ < byteSize) {
        if (windTransfer_) {
            SDL_ReleaseGPUTransferBuffer(device_, windTransfer_);
            windTransfer_ = nullptr;
            windTransferBytes_ = 0;
        }

        SDL_GPUTransferBufferCreateInfo txInfo{};
        txInfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD;
        txInfo.size = byteSize;
        windTransfer_ = SDL_CreateGPUTransferBuffer(device_, &txInfo);
        if (!windTransfer_) {
            std::cerr
                << "WindParticleSystem: wind transfer buffer creation failed: "
                << SDL_GetError() << '\n';
            return;
        }
        windTransferBytes_ = byteSize;
    }

    void *mapped = SDL_MapGPUTransferBuffer(device_, windTransfer_, true);
    if (!mapped) {
        return;
    }
    std::memcpy(mapped, uvData, byteSize);
    SDL_UnmapGPUTransferBuffer(device_, windTransfer_);

    SDL_GPUCopyPass *cp = SDL_BeginGPUCopyPass(cmd);
    SDL_GPUTextureTransferInfo src{};
    src.transfer_buffer = windTransfer_;
    src.offset = 0;
    src.pixels_per_row = uW;
    src.rows_per_layer = uH;

    SDL_GPUTextureRegion dst{};
    dst.texture = windTex_;
    dst.w = uW;
    dst.h = uH;
    dst.d = 1;

    SDL_UploadToGPUTexture(cp, &src, &dst, true);
    SDL_EndGPUCopyPass(cp);

    hasWindField_ = true;
}

void WindParticleSystem::update(SDL_GPUCommandBuffer *cmd, float dtSeconds) {
    if (!cmd || !computePipeline_ || !particleBuffer_ || !windTex_ ||
        !windSampler_ || !hasWindField_) {
        return;
    }

    const float clampedDt = std::clamp(dtSeconds, 0.0f, 0.05f);
    if (clampedDt <= 0.0f) {
        return;
    }

    WindComputeUniforms u{};
    u.dt = clampedDt;
    u.speedScale = 0.0014f; // rad/s per (m/s) -> ~0.8 deg/s at 10 m/s
    u.ageRate = 0.22f;      // ~4.5 s average lifetime
    u.pad0 = 0.0f;
    u.particleCount = kParticleCount;
    u.frameIndex = ++frameIndex_;
    u.texWidth = static_cast<uint32_t>(windTexW_);
    u.texHeight = static_cast<uint32_t>(windTexH_);

    SDL_PushGPUComputeUniformData(cmd, 0, &u, sizeof(u));

    SDL_GPUStorageBufferReadWriteBinding rwBuf{};
    rwBuf.buffer = particleBuffer_;
    rwBuf.cycle = false;

    SDL_GPUComputePass *cpass =
        SDL_BeginGPUComputePass(cmd, nullptr, 0, &rwBuf, 1);
    if (!cpass) {
        return;
    }

    SDL_BindGPUComputePipeline(cpass, computePipeline_);

    SDL_GPUTextureSamplerBinding windBinding{windTex_, windSampler_};
    SDL_BindGPUComputeSamplers(cpass, 0, &windBinding, 1);

    const uint32_t numGroups =
        (kParticleCount + kComputeThreadgroupSize - 1u) /
        kComputeThreadgroupSize;
    SDL_DispatchGPUCompute(cpass, numGroups, 1, 1);

    SDL_EndGPUComputePass(cpass);
}

void WindParticleSystem::draw(SDL_GPURenderPass *pass,
                              SDL_GPUCommandBuffer *cmd,
                              const EarthCamera &camera, float aspect,
                              float opacity) {
    if (!pass || !cmd || !renderPipeline_ || !particleBuffer_ ||
        !hasWindField_ || opacity <= 0.001f || aspect <= 0.0f) {
        return;
    }

    const double h = camera.altitudeRadiusUnits();
    const double onePlusH = 1.0 + h;
    const double exactHorizon = 1.0 / onePlusH;
    // Proportional limb margin so horizon culling remains clean at any altitude
    const double horizonCos = exactHorizon + (1.0 - exactHorizon) * 0.02;
    const double tanHalfFov = std::tan(camera.fovYRad() * 0.5);

    const glm::dvec3 east = camera.localEast();
    const glm::dvec3 north = camera.localNorth();
    const glm::dvec3 normal = camera.surfaceNormal();

    WindRenderUniforms u{};
    u.camEast = glm::vec4(glm::vec3(east), static_cast<float>(onePlusH));
    u.camNorth = glm::vec4(glm::vec3(north), static_cast<float>(horizonCos));
    u.camNormal = glm::vec4(glm::vec3(normal), static_cast<float>(tanHalfFov));
    u.params = glm::vec4(aspect, std::clamp(opacity, 0.0f, 1.0f), 0.0024f, 0.0f);

    SDL_PushGPUVertexUniformData(cmd, 0, &u, sizeof(u));

    SDL_BindGPUGraphicsPipeline(pass, renderPipeline_);
    SDL_BindGPUVertexStorageBuffers(pass, 0, &particleBuffer_, 1);
    SDL_DrawGPUPrimitives(pass, kParticleCount * 6u, 1, 0, 0);
}
