#pragma once

#include "camera.hpp"

#include <SDL3/SDL.h>

#include <cstdint>

class WindParticleSystem {
  public:
    static constexpr uint32_t kParticleCount = 32768;

    WindParticleSystem() = default;
    ~WindParticleSystem();

    WindParticleSystem(const WindParticleSystem &) = delete;
    WindParticleSystem &operator=(const WindParticleSystem &) = delete;

    bool init(SDL_GPUDevice *device, SDL_Window *window);
    void destroy();

    // Uploads an equirectangular RG32F wind (u, v) field in m/s
    // (row 0 = +90°N, col 0 = -180°W; interleaved u, v floats).
    void uploadWindField(SDL_GPUCommandBuffer *cmd, int width, int height,
                         const float *uvData);

    // Runs the GPU compute advection pass. Must be called BEFORE the main
    // render pass on the same command buffer.
    void update(SDL_GPUCommandBuffer *cmd, float dtSeconds);

    // Renders glowing velocity-colored wind streak quads on the visible
    // hemisphere inside an active render pass.
    void draw(SDL_GPURenderPass *pass, SDL_GPUCommandBuffer *cmd,
              const EarthCamera &camera, float aspect, float opacity);

    bool hasWindField() const { return hasWindField_; }

  private:
    SDL_GPUDevice *device_{nullptr};
    SDL_GPUComputePipeline *computePipeline_{nullptr};
    SDL_GPUGraphicsPipeline *renderPipeline_{nullptr};

    SDL_GPUBuffer *particleBuffer_{nullptr};
    SDL_GPUTexture *windTex_{nullptr};
    SDL_GPUSampler *windSampler_{nullptr};
    SDL_GPUTransferBuffer *windTransfer_{nullptr};

    int windTexW_{0};
    int windTexH_{0};
    uint32_t windTransferBytes_{0};
    uint32_t frameIndex_{0};
    bool hasWindField_{false};
};
