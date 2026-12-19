# VAI ArcSpring — VRChat Quest-Safe Vanilla Constraint Rig (`SO(2)` Single-Pivot Arc Law)

When custom vertex shaders are prohibited (VRChat Android/Quest or stock `lilToon` without custom HLSL), curved box magazines (`AK`, `MP5`, `SPEK STROM` curved carbines) satisfy a special geometric invariant: **their centerline has constant curvature $\kappa = 1/\rho$.**

## The `SO(2)` Invariance Trick (Zero Mesh Skinning Shear)
A circular arc of radius $\rho$ centered at $\mathbf{O}_{\text{arc}}$ is invariant under rigid rotation around $\mathbf{O}_{\text{arc}}$.

1. **Locate the Arc Center $\mathbf{O}_{\text{arc}}$:** Place `N` parent empty/bone pivots **all at the exact same world point $\mathbf{O}_{\text{arc}}$** (the center of curvature of the magazine guide track).
2. **Rigid Half-Turn / One-Turn Coil Links:** Split the curved spring mesh into $K = 10..14$ rigid 1-turn segments (zero overlapping bone weights; `1.0` rigid weight per segment, ~2,200 tris total).
3. **Pure Rotation Travel & Compression:**
   - Moving the spring as a whole along the curved path by arc-length $\Delta s$ is a **single rigid rotation** $\Delta\alpha = \Delta s / \rho$ around $\mathbf{O}_{\text{arc}}$: **0.00% deformation**.
   - Compressing the spring from free arc angle $\Theta_{\text{free}}$ to active angle $\Theta(t)$ drives segment $k \in \{0,\dots,K-1\}$ via a 2-keyframe `BlendTree` or `VRC Rotation Constraint` weight $w_k = k / (K - 1)$:
     $$\alpha_k(t) = \alpha_{\text{base}} + \frac{k}{K - 1}\,\Theta(t)$$
   - Optional local lead-angle pitch tilt around each coil's radial axis $\mathbf{U}_k$:
     $$\Delta\psi(t) = \arctan\!\left(\frac{\rho\,\Theta(t)}{2\pi R K}\right) - \psi_{\text{free}}$$
     keeps adjacent half-turn seam normals continuous to $< 0.4^\circ$ while keeping every wire cross-section a **100% rigid Euclidean circle**.
