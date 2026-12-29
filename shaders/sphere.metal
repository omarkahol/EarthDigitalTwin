#include <metal_stdlib>
using namespace metal;

struct SphereUniforms {
    float4 camEast;       // xyz = localEast,     w = h (altitude in Earth radii)
    float4 camNorth;      // xyz = localNorth,    w = c = h * (h + 2)
    float4 camNormal;     // xyz = surfaceNormal, w = tanHalfFov
    float4 lightDir;      // xyz = unit sun dir,  w = aspect
    float4 gridParams;    // x = majorStepDeg, y = minorStepDeg, z = minorFade, w = lat0Rad
    float4 phaseMajor;    // x = fmod(lat0, major), y = fmod(lon0, major), z = lat0Deg, w = lon0Deg
    float4 phaseMinor;    // x = fmod(lat0, minor), y = fmod(lon0, minor), z = useLocalPatch, w = showGrid
    float4 tileParams;    // x = tileDim (2^z), y = originX, z = originY, w = hasStarfield
    float4 tileCenter;    // x = centerTx - originX, y = centerTy - originY, z = 0, w = 0
    float4 oceanFallback; // xyz = ocean fallback color, w = 0
    float4 polarNorth;    // xyz = north polar cap color, w = 0
    float4 polarSouth;    // xyz = south polar cap color, w = 0
    float4 dataParams;    // x = showOverlay (0/1), y = showUncertaintyFade (0/1), z = minVal, w = maxVal
    float4 dataExtra;     // x = uncertaintyFadeScale, y = hasLocalPatch (0/1), z = inspectorOpen (0/1), w = 0
    float4 localBounds;   // x = minLonDeg, y = maxLonDeg, z = minLatDeg, w = maxLatDeg
    float4 inspectorPin;  // x = latDeg, y = lonDeg, z = 0, w = 0
};

struct TileLookupUniforms {
    // 16x16 grid: x = uvOffX, y = uvOffY, z = uvScale, w = atlasSlice (-1 if unloaded)
    float4 entries[256];
};

struct VertexOut {
    float4 position [[position]];
    float2 ndc;
};

vertex VertexOut sphere_vs(uint vid [[vertex_id]]) {
    float2 pos[3] = {
        float2(-1.0, -1.0),
        float2( 3.0, -1.0),
        float2(-1.0,  3.0),
    };
    VertexOut out;
    out.position = float4(pos[vid], 0.0, 1.0);
    out.ndc = pos[vid];
    return out;
}

static float gridLineAA(float coord, float stepDeg, float fw) {
    float dist = abs(fract(coord / stepDeg + 0.5) - 0.5) * stepDeg;
    float line = 1.0 - smoothstep(0.65 * fw, 1.60 * fw, dist);
    float densityFade = smoothstep(2.5 * fw, 8.0 * fw, stepDeg);
    return line * densityFade;
}

static float axisLineAA(float coord, float fw) {
    return 1.0 - smoothstep(0.85 * fw, 1.90 * fw, abs(coord));
}

// Perceptually uniform Turbo / Thermal colormap (matches UiOverlay legend)
static float3 colormapTurbo(float t) {
    t = clamp(t, 0.0, 1.0);
    const float4 kRedVec4   = float4(0.13572138, 4.61539260, -42.66032258, 132.13108234);
    const float4 kGreenVec4 = float4(0.09140261, 2.19418839, 4.84296658, -14.18503333);
    const float4 kBlueVec4  = float4(0.10667330, 12.64194608, -60.58204836, 110.36276771);
    const float2 kRedVec2   = float2(-152.94239396, 59.28637943);
    const float2 kGreenVec2 = float2(4.27729857, 2.82956604);
    const float2 kBlueVec2  = float2(-89.90310912, 27.34824973);

    float4 v4 = float4(1.0, t, t * t, t * t * t);
    float2 v2 = v4.zw * v4.z;
    return clamp(float3(
        dot(v4, kRedVec4)   + dot(v2, kRedVec2),
        dot(v4, kGreenVec4) + dot(v2, kGreenVec2),
        dot(v4, kBlueVec4)  + dot(v2, kBlueVec2)), 0.0, 1.0);
}

static float wrapDeg180(float d) {
    return d - 360.0 * floor((d + 180.0) / 360.0);
}

fragment float4 sphere_fs(
    VertexOut in [[stage_in]],
    constant SphereUniforms &u [[buffer(0)]],
    constant TileLookupUniforms &tileTable [[buffer(1)]],
    texture2d_array<float> baseAtlas [[texture(0)]],
    texture2d_array<float> overlayAtlas [[texture(1)]],
    texture2d<float> starfieldTex [[texture(2)]],
    texture2d<float> globalDataTex [[texture(3)]],
    texture2d<float> localDataTex [[texture(4)]],
    sampler tileSamp [[sampler(0)]],
    sampler overlaySamp [[sampler(1)]],
    sampler starSamp [[sampler(2)]],
    sampler dataSamp [[sampler(3)]],
    sampler localDataSamp [[sampler(4)]]) {
    constexpr float kPi = 3.141592653589793;
    constexpr float kRadToDeg = 57.29577951308232;
    constexpr float kDegToRad = 0.017453292519943;

    const float h = u.camEast.w;
    const float c = u.camNorth.w;
    const float tanHalfFov = u.camNormal.w;
    const float aspect = u.lightDir.w;

    float3 d = normalize(float3(
        in.ndc.x * aspect * tanHalfFov,
        in.ndc.y * tanHalfFov,
        -1.0));

    // Celestial night sky background (rotates naturally as you orbit Earth)
    float3 dWorld = normalize(
        d.x * u.camEast.xyz +
        d.y * u.camNorth.xyz +
        d.z * u.camNormal.xyz);

    float3 spaceBg = float3(0.010, 0.018, 0.038);
    if (u.tileParams.w > 0.5) {
        float starU = fract(atan2(-dWorld.z, dWorld.x) / (2.0 * kPi) + 0.5);
        float starV = acos(clamp(dWorld.y, -1.0, 1.0)) / kPi;
        float3 stars = starfieldTex.sample(starSamp, float2(starU, starV)).rgb;
        spaceBg = pow(max(stars, 0.0), float3(1.15)) * 1.10 + float3(0.004, 0.007, 0.015);
    }

    // Precision-preserving discriminant: disc = 1 - (1 + h)^2 * (dx^2 + dy^2)
    float rPerp2 = d.x * d.x + d.y * d.y;
    float onePlusH = 1.0 + h;
    float disc = 1.0 - (onePlusH * onePlusH) * rPerp2;

    if (disc < 0.0) {
        float limbDist = sqrt(max(-disc, 0.0));
        float glow = exp(-limbDist * 7.5) * 0.36;
        float3 haloColor = float3(0.20, 0.50, 0.95) * glow;
        return float4(spaceBg + haloColor, 1.0);
    }

    float m = -onePlusH * d.z;
    float sqrtDisc = sqrt(disc);
    float t = c / (m + sqrtDisc);

    float3 pRel = float3(t * d.x, t * d.y, h + t * d.z);
    float3 pLocal = normalize(float3(pRel.x, pRel.y, 1.0 + pRel.z));

    float3 pWorld = normalize(
        pLocal.x * u.camEast.xyz +
        pLocal.y * u.camNorth.xyz +
        pLocal.z * u.camNormal.xyz);

    const float majorStep = u.gridParams.x;
    const float minorStep = u.gridParams.y;
    const float minorFade = u.gridParams.z;
    const bool useLocal = (u.phaseMinor.z > 0.5);
    const float tileDim = u.tileParams.x;

    float latDeg, lonDeg;
    float latMajorCoord, lonMajorCoord;
    float latMinorCoord, lonMinorCoord;
    float latAxisCoord, lonAxisCoord;
    float fwLat, fwLon;
    float relTx, relTy;

    if (useLocal) {
        float dLatRad = pRel.y;
        float cosLat = max(cos(u.gridParams.w + dLatRad), 1e-4);
        float dLatDeg = dLatRad * kRadToDeg;
        float dLonDeg = (pRel.x / cosLat) * kRadToDeg;

        latDeg = u.phaseMajor.z + dLatDeg;
        lonDeg = u.phaseMajor.w + dLonDeg;

        latMajorCoord = u.phaseMajor.x + dLatDeg;
        lonMajorCoord = u.phaseMajor.y + dLonDeg;
        latMinorCoord = u.phaseMinor.x + dLatDeg;
        lonMinorCoord = u.phaseMinor.y + dLonDeg;

        latAxisCoord = latDeg;
        lonAxisCoord = lonDeg;

        fwLat = max(fwidth(dLatDeg), 1e-8);
        fwLon = max(fwidth(dLonDeg), 1e-8);

        relTx = u.tileCenter.x + (dLonDeg / 360.0) * tileDim;
        relTy = u.tileCenter.y - (dLatRad / (cosLat * kPi)) * 0.5 * tileDim;
    } else {
        latDeg = asin(clamp(pWorld.y, -1.0, 1.0)) * kRadToDeg;
        lonDeg = atan2(-pWorld.z, pWorld.x) * kRadToDeg;
        float lonShifted = fract(lonDeg / 360.0 + 0.5) * 360.0;

        latMajorCoord = latDeg;
        lonMajorCoord = lonDeg;
        latMinorCoord = latDeg;
        lonMinorCoord = lonDeg;

        latAxisCoord = latDeg;
        lonAxisCoord = lonDeg;

        fwLat = max(fwidth(latDeg), 1e-6);
        fwLon = max(min(fwidth(lonDeg), fwidth(lonShifted)), 1e-6);

        float uMerc = fract((lonDeg + 180.0) / 360.0);
        float latClamped = clamp(latDeg, -85.05112878, 85.05112878) * kDegToRad;
        float vMerc = (1.0 - log(tan(latClamped) + 1.0 / cos(latClamped)) / kPi) * 0.5;
        float tx = uMerc * tileDim;
        float ty = vMerc * tileDim;

        relTx = tx - u.tileParams.y;
        if (relTx < 0.0) relTx += tileDim;
        if (relTx >= tileDim) relTx -= tileDim;
        relTy = ty - u.tileParams.z;
    }

    // Theme-aware ocean/polar fallback (also used beyond ±85.05° Mercator limit)
    float polarCap = smoothstep(82.0, 85.05, abs(latDeg));
    float3 oceanFallback = u.oceanFallback.xyz;
    float3 polarColor = (latDeg > 0.0) ? u.polarNorth.xyz : u.polarSouth.xyz;
    float3 baseColor = mix(oceanFallback, polarColor, polarCap);
    float4 tileOverlay = float4(0.0);

    // O(1) Vector Tile Atlas lookup (Base + Overlay)
    int gx = int(floor(relTx));
    int gy = int(floor(relTy));
    if (abs(latDeg) < 85.05 && gx >= 0 && gx < 16 && gy >= 0 && gy < 16) {
        float4 entry = tileTable.entries[gy * 16 + gx];
        if (entry.w >= 0.0) {
            float2 localUV = fract(float2(relTx, relTy));
            float2 atlasUV = entry.xy + localUV * entry.z;
            uint slice = uint(entry.w + 0.5);

            float3 tileBase = baseAtlas.sample(tileSamp, atlasUV, slice).rgb;
            tileOverlay = overlayAtlas.sample(overlaySamp, atlasUV, slice);

            baseColor = mix(tileBase, polarColor, polarCap);
        }
    }

    // Kriging Data Layer Compositor (between baseAtlas and overlayAtlas borders + coastlines)
    if (u.dataParams.x > 0.5) {
        float dataU = fract((lonDeg + 180.0) / 360.0);
        float dataV = clamp((90.0 - latDeg) / 180.0, 0.0, 1.0);
        float2 sampleRG = globalDataTex.sample(dataSamp, float2(dataU, dataV)).rg;

        // Blend in high-resolution local viewport refinement patch if available
        if (u.dataExtra.y > 0.5) {
            float minLon = u.localBounds.x;
            float maxLon = u.localBounds.y;
            float minLat = u.localBounds.z;
            float maxLat = u.localBounds.w;
            float spanLon = max(maxLon - minLon, 1e-4);
            float spanLat = max(maxLat - minLat, 1e-4);
            float centerLon = 0.5 * (minLon + maxLon);
            float dLon = wrapDeg180(lonDeg - centerLon);
            float uLoc = (dLon + 0.5 * spanLon) / spanLon;
            float vLoc = (maxLat - latDeg) / spanLat;

            if (uLoc > 0.0 && uLoc < 1.0 && vLoc > 0.0 && vLoc < 1.0) {
                float2 localRG = localDataTex.sample(localDataSamp, float2(uLoc, vLoc)).rg;
                float edge = min(min(uLoc, 1.0 - uLoc), min(vLoc, 1.0 - vLoc));
                float blend = smoothstep(0.0, 0.08, edge);
                sampleRG = mix(sampleRG, localRG, blend);
            }
        }

        float meanVal = sampleRG.r;
        if (!isnan(meanVal)) {
            float stdVal = max(sampleRG.g, 0.0);
            float uncScale = max(u.dataExtra.x, 0.1);
            float3 dataCol;
            float opacity = 0.74;

            float denom = max(u.dataParams.w - u.dataParams.z, 1e-4);
            float normVal = clamp((meanVal - u.dataParams.z) / denom, 0.0, 1.0);
            if (u.dataExtra.w > 0.5) {
                // Meteorological cloud cover: clear sky -> transparent, scattered -> cool slate-blue, overcast -> bright white
                float t = normVal;
                float3 cLow  = float3(0.38, 0.56, 0.78);
                float3 cMid  = float3(0.72, 0.79, 0.87);
                float3 cHigh = float3(0.96, 0.98, 1.00);
                dataCol = (t < 0.5)
                              ? mix(cLow, cMid, t * 2.0)
                              : mix(cMid, cHigh, (t - 0.5) * 2.0);
                opacity = pow(smoothstep(0.05, 1.0, t), 1.15) * 0.90;
            } else {
                dataCol = colormapTurbo(normVal);

                if (u.dataParams.y > 0.5) {
                    float uncNorm = clamp(stdVal / uncScale, 0.0, 2.0);
                    float luma = dot(dataCol, float3(0.299, 0.587, 0.114));
                    dataCol = mix(dataCol, float3(luma), clamp(uncNorm * 0.42, 0.0, 0.68));
                    opacity *= exp(-0.75 * uncNorm * uncNorm);
                }
            }

            baseColor = mix(baseColor, dataCol, opacity);
        }
    }

    // Composite admin borders & highlighted coastlines ON TOP of Kriging heatmap
    baseColor = mix(baseColor, tileOverlay.rgb, tileOverlay.a * (1.0 - polarCap));

    // Optional adaptive lat/lon graticule
    if (u.phaseMinor.w > 0.5) {
        float majorGrid = max(
            gridLineAA(latMajorCoord, majorStep, fwLat),
            gridLineAA(lonMajorCoord, majorStep, fwLon));
        float minorGrid = max(
            gridLineAA(latMinorCoord, minorStep, fwLat),
            gridLineAA(lonMinorCoord, minorStep, fwLon));
        float mainAxes = max(
            axisLineAA(latAxisCoord, fwLat),
            axisLineAA(lonAxisCoord, fwLon));

        baseColor = mix(baseColor, float3(0.22, 0.48, 0.70), minorGrid * 0.18 * minorFade);
        baseColor = mix(baseColor, float3(0.32, 0.62, 0.85), majorGrid * 0.32);
        baseColor = mix(baseColor, float3(0.96, 0.78, 0.32), mainAxes * 0.45);
    }

    // Gentle orbital lighting (keeps night side clearly readable for meteo maps)
    float3 L = normalize(u.lightDir.xyz);
    float ndotl = max(dot(pWorld, L), 0.0);
    float3 lit = baseColor * (0.58 + 0.52 * ndotl);

    // Crisp target pin / ring at right-clicked Inspector location
    if (u.dataExtra.z > 0.5) {
        float pinLatRad = u.inspectorPin.x * kDegToRad;
        float pinLonRad = u.inspectorPin.y * kDegToRad;
        float cosPin = cos(pinLatRad);
        float3 pinWorld = float3(
            cosPin * cos(pinLonRad),
            sin(pinLatRad),
            -cosPin * sin(pinLonRad));
        float chordDist = length(pWorld - pinWorld);
        float pxDist = chordDist / max(fwidth(chordDist), 1e-7);

        float outerHalo = 1.0 - smoothstep(10.5, 13.0, pxDist);
        float ring = (1.0 - smoothstep(1.2, 2.4, abs(pxDist - 8.5)));
        float centerDot = 1.0 - smoothstep(2.2, 3.6, pxDist);

        lit = mix(lit, float3(0.02, 0.04, 0.08), outerHalo * 0.55);
        lit = mix(lit, float3(0.35, 0.92, 1.00), ring * 0.95);
        lit = mix(lit, float3(1.00, 1.00, 1.00), centerDot * 0.98);
    }

    // Atmospheric Fresnel rim (fades out gently when zoomed deep into street level)
    float ndotv = clamp(-dot(pLocal, d), 0.0, 1.0);
    float rim = pow(1.0 - ndotv, 3.2);
    float spaceFade = smoothstep(0.002, 0.08, h);
    float3 atmosphere = float3(0.22, 0.56, 0.98) * rim * (0.35 + 0.65 * ndotl) * spaceFade;

    float3 limbBg = spaceBg + float3(0.20, 0.50, 0.95) * 0.36;
    float edgeAA = smoothstep(0.0, max(fwidth(disc) * 1.2, 1e-4), disc);
    float3 finalColor = mix(limbBg, lit + atmosphere, edgeAA);

    return float4(finalColor, 1.0);
}
