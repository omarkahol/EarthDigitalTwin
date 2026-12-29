#include <metal_stdlib>
using namespace metal;

struct WindParticle {
    float4 prevPosAge;   // xyz = previous unit sphere pos, w = age in [0, 1)
    float4 currPosSpeed; // xyz = current unit sphere pos,  w = speed (m/s)
};

struct WindComputeUniforms {
    float dt;
    float speedScale;
    float ageRate;
    float pad0;
    uint particleCount;
    uint frameIndex;
    uint texWidth;
    uint texHeight;
};

static uint pcgHash(uint v) {
    uint state = v * 747796405u + 2891336453u;
    uint word = ((state >> ((state >> 28u) + 4u)) ^ state) * 277803737u;
    return (word >> 22u) ^ word;
}

static float hash01(uint seed) {
    return float(pcgHash(seed) & 0x00FFFFFFu) / float(0x01000000u);
}

static float3 randomUnitSphere(uint gid, uint frameIndex) {
    uint base = gid * 1973u + frameIndex * 9277u + 26699u;
    float u1 = hash01(base);
    float u2 = hash01(base + 1013904223u);
    float z = u1 * 2.0 - 1.0;
    float phi = u2 * 6.283185307179586;
    float r = sqrt(max(0.0, 1.0 - z * z));
    return normalize(float3(r * cos(phi), z, r * sin(phi)));
}

static float2 sampleWindBilinear(texture2d<float> windTex, float3 p, uint w, uint h) {
    constexpr float kPi = 3.141592653589793;
    constexpr float kTwoPi = 6.283185307179586;

    // Earth convention: +Y = North Pole, +X = 0°N 0°E, -Z = 0°N 90°E
    float lat = asin(clamp(p.y, -1.0, 1.0));
    float lon = atan2(-p.z, p.x); // [-pi, +pi]

    // Equirectangular texture: row 0 = +90°N, col 0 = -180°W
    float tx = fract((lon + kPi) / kTwoPi);
    float ty = clamp((0.5 * kPi - lat) / kPi, 0.0, 1.0);

    float fx = tx * float(w) - 0.5;
    float fy = clamp(ty * float(h) - 0.5, 0.0, float(h - 1u));

    int x0 = int(floor(fx));
    int y0 = int(floor(fy));
    float ax = fx - float(x0);
    float ay = fy - float(y0);

    int iw = int(w);
    int ih = int(h);
    uint ix0 = uint(((x0 % iw) + iw) % iw);
    uint ix1 = (ix0 + 1u) % w;
    uint iy0 = uint(clamp(y0, 0, ih - 1));
    uint iy1 = uint(clamp(y0 + 1, 0, ih - 1));

    float2 w00 = windTex.read(uint2(ix0, iy0)).rg;
    float2 w10 = windTex.read(uint2(ix1, iy0)).rg;
    float2 w01 = windTex.read(uint2(ix0, iy1)).rg;
    float2 w11 = windTex.read(uint2(ix1, iy1)).rg;

    return mix(mix(w00, w10, ax), mix(w01, w11, ax), ay);
}

// SDL3 Metal compute binding order:
//   [[buffer(0)]] = uniform buffer 0
//   [[buffer(1)]] = read-write storage buffer 0
//   [[texture(0)]] = sampled texture 0
//   [[sampler(0)]] = sampler 0
kernel void wind_advect_cs(
    constant WindComputeUniforms &u [[buffer(0)]],
    device WindParticle *particles [[buffer(1)]],
    texture2d<float> windTex [[texture(0)]],
    sampler windSamp [[sampler(0)]],
    uint gid [[thread_position_in_grid]]) {
    (void)windSamp;
    if (gid >= u.particleCount || u.texWidth == 0u || u.texHeight == 0u) {
        return;
    }

    WindParticle p = particles[gid];
    float3 currPos = p.currPosSpeed.xyz;
    float3 prevPos = p.prevPosAge.xyz;
    float age = p.prevPosAge.w;

    float lenCurr = length(currPos);
    if (!isfinite(lenCurr) || lenCurr < 0.5) {
        float3 fresh = randomUnitSphere(gid, u.frameIndex);
        particles[gid].prevPosAge = float4(fresh, 0.0);
        particles[gid].currPosSpeed = float4(fresh, 0.0);
        return;
    }
    currPos /= lenCurr;

    // Sample equirectangular (u = East, v = North) wind vector in m/s
    float2 uv = sampleWindBilinear(windTex, currPos, u.texWidth, u.texHeight);
    if (!isfinite(uv.x) || !isfinite(uv.y)) {
        uv = float2(0.0);
    }
    float speed = length(uv);

    // Slight per-particle lifetime variation so respawns stay organic
    float rateJitter = 0.75 + 0.50 * hash01(gid * 7919u + 17u);
    age += u.dt * u.ageRate * rateJitter;

    if (age >= 1.0) {
        float3 fresh = randomUnitSphere(gid, u.frameIndex);
        float2 freshUV = sampleWindBilinear(windTex, fresh, u.texWidth, u.texHeight);
        float freshSpeed = (isfinite(freshUV.x) && isfinite(freshUV.y)) ? length(freshUV) : 0.0;
        particles[gid].prevPosAge = float4(fresh, 0.0);
        particles[gid].currPosSpeed = float4(fresh, freshSpeed);
        return;
    }

    // Orthonormal tangent basis (east, north) at currPos:
    // +Y = North Pole, +X = 0°N 0°E, -Z = 0°N 90°E
    // cross(up, p) = (p.z, 0, -p.x) = cos(lat) * localEast
    float3 eastRaw = cross(float3(0.0, 1.0, 0.0), currPos);
    float eastLen = length(eastRaw);
    float3 east = (eastLen > 1e-4) ? (eastRaw / eastLen) : float3(1.0, 0.0, 0.0);
    float3 north = normalize(cross(currPos, east));

    // Advect on S^2
    float3 tangentVel = (east * uv.x + north * uv.y) * (u.dt * u.speedScale);
    float3 nextPos = normalize(currPos + tangentVel);

    // Frame-rate-independent trailing tail so streaks follow curved streamlines smoothly
    float tailFollow = 1.0 - exp(-u.dt * 11.0);
    float3 nextPrev = normalize(mix(prevPos, currPos, clamp(tailFollow, 0.05, 0.85)));

    particles[gid].prevPosAge = float4(nextPrev, age);
    particles[gid].currPosSpeed = float4(nextPos, speed);
}
