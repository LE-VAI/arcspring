# VAI ArcSpring

Zero-deformation curved-path helical spring kinematics theorem, interactive WebGL2 clear-type cutaway bench, and four-runtime production spring kit (`JavaScript / Three.js`, `Python / CAD`, `Blender 5.x Geometry Nodes`, and `Unity / VRChat HLSL + Quest SO(2) Constraint Rig`).

- **Live Interactive Workbench:** https://le-vai.github.io/arcspring/
- **License:** MIT

## Why Curved Springs Deform in Standard 3D Pipelines

1. **Axial Compression Wire Shear (`2.17x` radial distortion):** Scaling or curve-deforming a pre-built straight helix compresses the spine tangent axis while preserving radial axes, shearing every tilted wire slice into an ellipse.
2. **Spline Parameter Bunching:** Sampling raw Bezier parameter `u` clusters coils where control points are dense.
3. **Frenet Inflection Flip (`180.0 deg` snap):** On any planar S-curve where curvature crosses zero, the Frenet normal reverses sign in one step and pinches the coil inside out.
4. **Spine-Plane Ovaling (`1 / cos(psi)`):** Sweeping a circular profile in the spine normal plane `(U, V)` distorts wire thickness at steep helix lead angles.

## The Two-Pass Rotation-Minimizing Frame Solution

1. **Arc-Length Parameterization:** Map exact arc-length `s in [0, L]` via high-resolution lookup table `u(s)` so `||d(gamma)/ds|| = 1`.
2. **Pass 1 (Spine Bishop Frame):** Propagate orthonormal `(T(s), U(s), V(s))` along `gamma(s)` via Wang et al. (2008) double-reflection parallel transport (`||F^T F - I||_inf = 4.44e-16`, `0.00 deg` inflection jump).
3. **Windowed Helix Centerline on `[s0(t), s1(t)]`:**
   `C(s) = gamma(s) + R * (cos(2*pi*N*Phi(xi)) * U(s) + sin(2*pi*N*Phi(xi)) * V(s))`
4. **Pass 2 (Helix-Tangent Wire Sweep):** Propagate a second double-reflection frame `(t_h, n1, n2)` along `C(s)` itself (`t_h = C'(s) / ||C'(s)||`) and sweep `P(s, phi) = C(s) + r_w * (cos(phi)*n1 + sin(phi)*n2)`. Every wire slice remains an exact Euclidean circle (`eccentricity e = 1.00000000`).
5. **Curved Inner-Bend Clash Bound:**
   `L_solid,curved = (2 * r_w * N) / (1 - R * kappa_max)`
6. **VRChat Quest Vanilla `SO(2)` Constant-Curvature Corollary:** Curved box magazines follow a constant-curvature circular arc `kappa = 1 / rho`. Rigid 1-turn coil links pivoted at the single arc center `O_arc` travel and compress via pure rotation `alpha_k(t) = s_k(t) / rho` using standard `VRC Rotation Constraint` or `BlendTree` rigs with zero skinning shear and zero custom shaders.

## Kit Contents

- `index.html`: Self-contained offline-ready interactive WebGL2 clear-type cutaway bench, live 2D wire slice polar oscilloscope, torsion plot, and `.OBJ` mesh exporter.
- `kit/vai-arcspring.js`: Zero-dependency UMD/ES module for WebGL2 and Three.js (`VAIArcSpring.build`, `VAIArcSpring.toThreeBufferGeometry`).
- `kit/vai_arcspring_core.py`: Reference NumPy/CAD engine and Wavefront `.OBJ` exporter.
- `kit/vai_arcspring_blender_gn.py`: Blender 4.x/5.x Python builder creating a reusable `VAI_ArcSpring_GN` procedural Geometry Nodes modifier (`twist_mode = 'MINIMUM'`).
- `kit/VAIArcSpring_UnityVRC.hlsl`: 1-draw-call, 0-bone GPU vertex shader hook compatible with Unity and `lilToon`.
- `kit/VRC_Vanilla_ArcRig_Guide.md`: Quest-safe single-pivot `SO(2)` rotation rig guide.
- `verify_arcspring_proof.py`: Fail-first mathematical and geometric verification suite.

## Re-Derivation & Verification

Fixed conditions: Python 3.10+, NumPy, 4,096-sample arc-length LUT, 64 samples/turn, 28 radial segments across 8 curve and compression configurations.

```bash
python verify_arcspring_proof.py
```

| Claim | Measured Value | Disproof Condition |
|---|---|---|
| Naive Curve-Deform compressed wire shear | `e = 2.17033` (`+117.03%`) | `e <= 1.30` under 46% curved compression |
| Frenet vs. Bishop RMF step jump at planar S-curve inflection | `180.0 deg` vs `0.0 deg` | RMF step angle `> 2.5 deg` across inflection |
| `VAI ArcSpring` round-wire circularity across all presets | `e = 1.00000000` | Any interior slice `e > 1.0002` |
| Wire RMF orthonormality residual `||F^T F - I||_inf` | `4.44e-16` | Residual `> 1e-12` |
