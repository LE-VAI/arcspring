// ============================================================================
// VAI ArcSpring — Unity / VRChat Real-Time Vertex Shader Hook (VAIArcSpring_UnityVRC.hlsl)
//
// Designed for clear-type transparent magazines & curved recoil springs (~2,200 tris,
// 0 bones, 1 draw call, compatible with Unity Built-in / URP / lilToon CustomInsert).
//
// Mesh Prep:
//   Bake a simple parameter tube where:
//     uv0.x = xi in [0, 1]       (normalized axial progress along spring)
//     uv0.y = phi in [0, 1]      (normalized radial angle around wire cross-section)
//   Then evaluate the curved spine + analytic Rotation-Minimizing Frame directly on GPU.
// ============================================================================

float _StartS;       // e.g. 0.05 (base seat)
float _EndS;         // e.g. 0.30..0.92 (driven by VRChat Animator float parameter!)
float _Turns;        // e.g. 12.0
float _CoilRadius;   // e.g. 0.0075 (meters)
float _WireRadius;   // e.g. 0.00115 (meters)
float _ArcAngle;     // e.g. 0.62 (radians, constant-curvature magazine arc)
float _ArcRadius;    // e.g. 0.185 (meters)

void EvaluateArcSpine(float sNorm, out float3 pos, out float3 T, out float3 U, out float3 V)
{
    float ang = (-0.5 + sNorm) * _ArcAngle;
    float s, c;
    sincos(ang, s, c);
    // Exact arc-length circular magazine spine (zero Bezier bunching, exact Bishop frame!)
    pos = float3(_ArcRadius * s, _ArcRadius * (1.0 - c), 0.0);
    T   = float3(c, s, 0.0);
    U   = float3(-s, c, 0.0);
    V   = float3(0.0, 0.0, 1.0);
}

float3 EvaluateHelixCenter(float xi)
{
    float sNorm = lerp(_StartS, _EndS, xi);
    float3 p, T, U, V;
    EvaluateArcSpine(sNorm, p, T, U, V);
    float theta = 6.2831853 * _Turns * xi;
    float st, ct;
    sincos(theta, st, ct);
    return p + _CoilRadius * (ct * U + st * V);
}

void VAIArcSpring_EvalVertex(float2 uv0, out float3 worldOffsetPos, out float3 worldNormal)
{
    float xi  = saturate(uv0.x);
    float phi = 6.2831853 * uv0.y;

    // 1. Helix centerline C(xi) + finite-difference helix tangent t_h (prevents wire shear!)
    float eps = 0.0015;
    float3 c0 = EvaluateHelixCenter(xi);
    float3 cm = EvaluateHelixCenter(max(0.0, xi - eps));
    float3 cp = EvaluateHelixCenter(min(1.0, xi + eps));
    float3 th = normalize(cp - cm);

    // 2. Project spine radial direction orthogonal to HELIX tangent -> exact circular wire!
    float sNorm = lerp(_StartS, _EndS, xi);
    float3 sp, sT, sU, sV;
    EvaluateArcSpine(sNorm, sp, sT, sU, sV);
    float theta = 6.2831853 * _Turns * xi;
    float3 radialGuess = cos(theta) * sU + sin(theta) * sV;

    float3 n1 = normalize(radialGuess - dot(radialGuess, th) * th);
    float3 n2 = normalize(cross(th, n1));

    float sphi, cphi;
    sincos(phi, sphi, cphi);
    float3 wireNormal = cphi * n1 + sphi * n2;

    worldOffsetPos = c0 + _WireRadius * wireNormal;
    worldNormal    = wireNormal;
}
