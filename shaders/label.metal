#include <metal_stdlib>
using namespace metal;

struct LabelVertexIn {
    float2 pos   [[attribute(0)]];
    float2 uv    [[attribute(1)]];
    float4 color [[attribute(2)]];
};

struct LabelVertexOut {
    float4 position [[position]];
    float2 uv;
    float4 color;
};

struct LabelUniforms {
    float2 viewportSize;
    float2 _pad;
};

vertex LabelVertexOut label_vs(
    LabelVertexIn in [[stage_in]],
    constant LabelUniforms &u [[buffer(0)]]) {
    LabelVertexOut out;
    float2 ndc = float2(
        (in.pos.x / u.viewportSize.x) * 2.0 - 1.0,
        1.0 - (in.pos.y / u.viewportSize.y) * 2.0);
    out.position = float4(ndc, 0.0, 1.0);
    out.uv = in.uv;
    out.color = in.color;
    return out;
}

fragment float4 label_fs(
    LabelVertexOut in [[stage_in]],
    texture2d<float> atlas [[texture(0)]],
    sampler samp [[sampler(0)]]) {
    float alpha = atlas.sample(samp, in.uv).r;
    return float4(in.color.rgb, in.color.a * alpha);
}
