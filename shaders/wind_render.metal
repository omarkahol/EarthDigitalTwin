#include <metal_stdlib>
using namespace metal;

struct WindParticle {
    float4 prevPosAge;   // xyz = previous unit sphere pos, w = age in [0, 1)
    float4 currPosSpeed; // xyz = current unit sphere pos,  w = speed (m/s)
};

struct WindRenderUniforms {
    float4 camEast;   // xyz = localEast,     w = onePlusH (1 + h)
    float4 camNorth;  // xyz = localNorth,    w = horizonCos
    float4 camNormal; // xyz = surfaceNormal, w = tanHalfFov
    float4 params;    // x = aspect, y = opacity, z = halfWidthBase, w = 0
};

struct WindVertexOut {
    float4 position [[position]];
    float4 color;
    float2 quadUV; // x: 0 (tail) -> 1 (head), y: -1 -> +1 across streak
};

// Meteorological wind speed color ramp (m/s)
static float3 windSpeedColor(float speedMs) {
    const float3 cCalm   = float3(0.24, 0.72, 0.96); // 0-5 m/s: cool cyan
    const float3 cBreeze = float3(0.22, 0.92, 0.78); // 5-12 m/s: turquoise
    const float3 cFresh  = float3(0.98, 0.88, 0.30); // 12-20 m/s: warm gold
    const float3 cGale   = float3(1.00, 0.50, 0.16); // 20-30 m/s: vivid orange
    const float3 cStorm  = float3(1.00, 0.24, 0.62); // 30+ m/s: magenta-pink

    if (speedMs < 5.0) {
        return mix(cCalm, cBreeze, clamp(speedMs / 5.0, 0.0, 1.0));
    } else if (speedMs < 12.0) {
        return mix(cBreeze, cFresh, (speedMs - 5.0) / 7.0);
    } else if (speedMs < 20.0) {
        return mix(cFresh, cGale, (speedMs - 12.0) / 8.0);
    } else {
        return mix(cGale, cStorm, clamp((speedMs - 20.0) / 14.0, 0.0, 1.0));
    }
}

// SDL3 Metal graphics binding order:
//   [[buffer(0)]] = vertex uniform buffer 0
//   [[buffer(1)]] = vertex storage buffer 0
vertex WindVertexOut wind_vs(
    uint vid [[vertex_id]],
    constant WindRenderUniforms &u [[buffer(0)]],
    const device WindParticle *particles [[buffer(1)]]) {
    WindVertexOut out;
    out.position = float4(2.0, 2.0, 2.0, 1.0); // culled default
    out.color = float4(0.0);
    out.quadUV = float2(0.0);

    const uint pid = vid / 6u;
    const uint cid = vid % 6u;

    const WindParticle p = particles[pid];
    const float3 prevPos = p.prevPosAge.xyz;
    const float3 currPos = p.currPosSpeed.xyz;
    const float age = p.prevPosAge.w;
    const float speed = p.currPosSpeed.w;

    if (speed < 0.08 || age <= 0.002 || age >= 0.998) {
        return out;
    }

    const float onePlusH = u.camEast.w;
    const float horizonCos = u.camNorth.w;
    const float tanHalfFov = u.camNormal.w;
    const float aspect = u.params.x;
    const float opacity = u.params.y;
    const float halfWidthBase = u.params.z;

    // Horizon culling using proportional margin exactHorizon + (1 - exactHorizon) * 0.02
    const float lzPrev = dot(prevPos, u.camNormal.xyz);
    const float lzCurr = dot(currPos, u.camNormal.xyz);
    if (lzPrev <= horizonCos || lzCurr <= horizonCos) {
        return out;
    }

    const float depthPrev = onePlusH - lzPrev;
    const float depthCurr = onePlusH - lzCurr;
    if (depthPrev <= 1e-6 || depthCurr <= 1e-6) {
        return out;
    }

    const float lxPrev = dot(prevPos, u.camEast.xyz);
    const float lyPrev = dot(prevPos, u.camNorth.xyz);
    const float lxCurr = dot(currPos, u.camEast.xyz);
    const float lyCurr = dot(currPos, u.camNorth.xyz);

    const float invY = 1.0 / tanHalfFov;
    const float invX = invY / aspect;

    const float2 ndcPrev = float2((lxPrev / depthPrev) * invX, (lyPrev / depthPrev) * invY);
    const float2 ndcCurr = float2((lxCurr / depthCurr) * invX, (lyCurr / depthCurr) * invY);

    // Off-screen cull
    if ((abs(ndcCurr.x) > 1.25 && abs(ndcPrev.x) > 1.25) ||
        (abs(ndcCurr.y) > 1.25 && abs(ndcPrev.y) > 1.25)) {
        return out;
    }

    // Build screen-space streak quad in aspect-corrected NDC space
    const float2 p0 = float2(ndcPrev.x * aspect, ndcPrev.y);
    const float2 p1 = float2(ndcCurr.x * aspect, ndcCurr.y);
    const float2 delta = p1 - p0;
    const float segLen = length(delta);
    if (segLen < 1e-5) {
        return out;
    }

    const float2 dir = delta / segLen;
    const float2 perp = float2(-dir.y, dir.x);

    const float speedNorm = clamp(speed / 28.0, 0.0, 1.0);
    const float halfWidth = halfWidthBase * mix(0.85, 1.55, speedNorm);

    // Clamp streak length in NDC so particles remain visible when zoomed in
    // close while ensuring a crisp minimum length at low speeds.
    const float visualLen = clamp(segLen, halfWidth * 3.0, 0.08);
    const float2 tailPos = p1 - dir * visualLen;

    // 2 triangles (6 vertices) for the quad
    float2 qPos;
    float2 qUV;
    switch (cid) {
    case 0u: qPos = tailPos - perp * halfWidth; qUV = float2(0.0, -1.0); break;
    case 1u: qPos = p1      - perp * halfWidth; qUV = float2(1.0, -1.0); break;
    case 2u: qPos = p1      + perp * halfWidth; qUV = float2(1.0,  1.0); break;
    case 3u: qPos = tailPos - perp * halfWidth; qUV = float2(0.0, -1.0); break;
    case 4u: qPos = p1      + perp * halfWidth; qUV = float2(1.0,  1.0); break;
    default: qPos = tailPos + perp * halfWidth; qUV = float2(0.0,  1.0); break;
    }

    // Smooth lifecycle fade & soft limb fade near the horizon
    const float lifeFade = smoothstep(0.0, 0.14, age) * (1.0 - smoothstep(0.76, 1.0, age));
    const float minLz = min(lzPrev, lzCurr);
    const float limbFade = smoothstep(horizonCos, horizonCos + (1.0 - horizonCos) * 0.10, minLz);
    const float speedAlpha = mix(0.45, 1.0, speedNorm);

    out.position = float4(qPos.x / aspect, qPos.y, 0.0, 1.0);
    out.color = float4(windSpeedColor(speed), opacity * lifeFade * limbFade * speedAlpha);
    out.quadUV = qUV;
    return out;
}

fragment float4 wind_fs(WindVertexOut in [[stage_in]]) {
    // Tapered glowing streak: fades smoothly from tail (0) to rounded bright head (1)
    const float along = pow(clamp(in.quadUV.x, 0.0, 1.0), 1.5) *
                        smoothstep(1.0, 0.88, in.quadUV.x);
    const float y2 = in.quadUV.y * in.quadUV.y;
    const float across = exp(-y2 * 3.8);
    const float core = exp(-y2 * 12.0) * smoothstep(0.45, 0.92, in.quadUV.x);

    const float3 rgb = mix(in.color.rgb, float3(1.0, 1.0, 1.0), core * 0.45);
    const float alpha = in.color.a * along * across;
    if (alpha < 0.004) {
        discard_fragment();
    }
    return float4(rgb, alpha);
}
