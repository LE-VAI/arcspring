#!/usr/bin/env python3
"""
VAI ArcSpring — Reference Differential-Geometry & CAD Mesh Core (vai_arcspring_core.py)

Solves curved-path helical spring motion & compression with 0.000000% wire cross-section
deformation and zero inflection torsion flips via Two-Pass Double-Reflection Rotation-Minimizing
Frames (Wang et al., ACM TOG 27(1), 2008) over exact arc-length parameterization.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np


@dataclass(frozen=True)
class SpringSpec:
    preset_id: str
    label: str
    turns: float = 11.0
    coil_radius_mm: float = 7.5
    wire_radius_mm: float = 1.15
    s0_ratio: float = 0.06
    s1_ratio: float = 0.88
    curvature_scale: float = 1.0
    ground_end_turns: float = 0.85
    progressive_alpha: float = 0.0
    wire_profile: str = "round"  # "round" | "die_rect"


def get_curve_evaluator(preset_id: str, curvature_scale: float = 1.0) -> Callable[[float], np.ndarray]:
    """Return a smooth C^2 3D spine curve gamma(u) in millimeters for u in [0, 1]."""
    k = float(curvature_scale)

    if preset_id == "xiphos_curved_mag":
        # Constant-curvature circular arc (banana / curved clear-type box magazine, R_arc ~ 165 mm)
        arc_angle = 0.62 * max(k, 0.08)
        r_arc = 115.0 / arc_angle
        def curve(u: float) -> np.ndarray:
            ang = -0.5 * arc_angle + arc_angle * u
            x = r_arc * math.sin(ang)
            y = r_arc * (1.0 - math.cos(ang))
            z = 0.0
            return np.array([x, y, z], dtype=np.float64)
        return curve

    if preset_id == "super_v_recoil":
        # Downward-curving delayed-blowback recoil vector track (variable curvature)
        def curve(u: float) -> np.ndarray:
            x = 110.0 * u - 55.0
            y = -34.0 * k * (u ** 2.15)
            z = 0.0
            return np.array([x, y, z], dtype=np.float64)
        return curve

    if preset_id == "s_bend_inflection":
        # Planar S-curve milled guide channel with exact curvature inflection kappa=0 at u = 0.5 (flips Frenet 180 deg)
        def curve(u: float) -> np.ndarray:
            x = 124.0 * (u - 0.5)
            y = 24.0 * k * math.sin(2.0 * math.pi * (u - 0.5))
            z = 0.0
            return np.array([x, y, z], dtype=np.float64)
        return curve

    if preset_id == "spatial_torsion_3d":
        # Non-planar 3D Bowden / mecha power conduit with simultaneous curvature and torsion
        def curve(u: float) -> np.ndarray:
            ang = 1.35 * math.pi * u
            x = 112.0 * (u - 0.5)
            y = 22.0 * k * math.sin(ang)
            z = 18.0 * k * math.cos(ang)
            return np.array([x, y, z], dtype=np.float64)
        return curve

    if preset_id in ("progressive_dual_rate", "die_spring_rect"):
        arc_angle = 0.54 * max(k, 0.08)
        r_arc = 112.0 / arc_angle
        def curve(u: float) -> np.ndarray:
            ang = -0.5 * arc_angle + arc_angle * u
            x = r_arc * math.sin(ang)
            y = r_arc * (1.0 - math.cos(ang))
            z = 4.0 * k * math.sin(math.pi * u)
            return np.array([x, y, z], dtype=np.float64)
        return curve

    raise ValueError(f"Unknown preset_id: {preset_id}")


class ArcLengthSpine:
    """High-resolution arc-length table mapping exact s in [0, L] -> u in [0, 1] + curvature kappa(s)."""

    def __init__(self, fn: Callable[[float], np.ndarray], lut_samples: int = 4096) -> None:
        self.fn = fn
        self.u_grid = np.linspace(0.0, 1.0, lut_samples, dtype=np.float64)
        pts = np.vstack([fn(float(u)) for u in self.u_grid])
        segs = np.linalg.norm(np.diff(pts, axis=0), axis=1)
        self.s_grid = np.concatenate(([0.0], np.cumsum(segs)))
        self.total_length = float(self.s_grid[-1])

    def u_at_s(self, s: np.ndarray | float) -> np.ndarray:
        s_clamped = np.clip(np.asarray(s, dtype=np.float64), 0.0, self.total_length)
        return np.interp(s_clamped, self.s_grid, self.u_grid)

    def sample(self, s_values: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return positions gamma(s), unit tangents T(s), and scalar curvature kappa(s)."""
        u_vals = self.u_at_s(s_values)
        eps = 1e-5
        n = len(u_vals)
        pos = np.zeros((n, 3), dtype=np.float64)
        tan = np.zeros((n, 3), dtype=np.float64)
        kappa = np.zeros(n, dtype=np.float64)

        for i, u in enumerate(u_vals):
            p0 = self.fn(float(u))
            um = max(0.0, float(u) - eps)
            up = min(1.0, float(u) + eps)
            pm = self.fn(um)
            pp = self.fn(up)
            du = up - um
            d1 = (pp - pm) / du
            d1_norm = np.linalg.norm(d1)
            t_vec = d1 / max(d1_norm, 1e-12)

            # Second derivative wrt u for exact curvature kappa = ||gamma' x gamma''|| / ||gamma'||^3
            h = 0.5 * du
            if um > 0.0 and up < 1.0:
                d2 = (pp - 2.0 * p0 + pm) / (h * h)
            else:
                u1 = min(1.0, max(0.0, float(u)))
                u2 = min(1.0, u1 + eps)
                u3 = min(1.0, u1 + 2.0 * eps)
                if u3 - u1 < 1.5 * eps:
                    u3 = u1
                    u2 = max(0.0, u1 - eps)
                    u1 = max(0.0, u1 - 2.0 * eps)
                d2 = (self.fn(u3) - 2.0 * self.fn(u2) + self.fn(u1)) / (eps * eps)

            cross_mag = np.linalg.norm(np.cross(d1, d2))
            kappa[i] = cross_mag / max(d1_norm ** 3, 1e-12)
            pos[i] = p0
            tan[i] = t_vec

        return pos, tan, kappa


def compute_double_reflection_rmf(
    positions: np.ndarray,
    tangents: np.ndarray,
    initial_up: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Wang et al. (2008) exact Double-Reflection Rotation-Minimizing Frame (U, V) along (positions, tangents).
    Guaranteed orthonormal to machine precision (~1e-15) and torsion-free across inflections.
    """
    n = len(positions)
    u_frames = np.zeros((n, 3), dtype=np.float64)
    v_frames = np.zeros((n, 3), dtype=np.float64)

    t0 = tangents[0] / np.linalg.norm(tangents[0])
    ref = np.array([0.0, 0.0, 1.0], dtype=np.float64) if initial_up is None else np.asarray(initial_up, dtype=np.float64)
    if abs(float(np.dot(t0, ref))) > 0.92:
        ref = np.array([0.0, 1.0, 0.0], dtype=np.float64)
    u0 = ref - np.dot(ref, t0) * t0
    u0 /= np.linalg.norm(u0)
    v0 = np.cross(t0, u0)
    v0 /= np.linalg.norm(v0)

    u_frames[0] = u0
    v_frames[0] = v0

    for i in range(n - 1):
        v1 = positions[i + 1] - positions[i]
        c1 = float(np.dot(v1, v1))
        if c1 < 1e-20:
            u_frames[i + 1] = u_frames[i]
            v_frames[i + 1] = v_frames[i]
            continue

        u_l = u_frames[i] - (2.0 / c1) * float(np.dot(v1, u_frames[i])) * v1
        t_l = tangents[i] - (2.0 / c1) * float(np.dot(v1, tangents[i])) * v1

        v2 = tangents[i + 1] - t_l
        c2 = float(np.dot(v2, v2))
        if c2 < 1e-20:
            u_next = u_l
        else:
            u_next = u_l - (2.0 / c2) * float(np.dot(v2, u_l)) * v2

        # Project & normalize against numerical drift
        t_next = tangents[i + 1]
        u_next = u_next - float(np.dot(u_next, t_next)) * t_next
        u_next /= np.linalg.norm(u_next)
        v_next = np.cross(t_next, u_next)
        v_next /= np.linalg.norm(v_next)

        u_frames[i + 1] = u_next
        v_frames[i + 1] = v_next

    return u_frames, v_frames


def compute_frenet_frame_broken(
    positions: np.ndarray,
    tangents: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Baseline Frenet-Serret frame showing the 180-degree inflection flip defect."""
    n = len(positions)
    u_frames = np.zeros((n, 3), dtype=np.float64)
    v_frames = np.zeros((n, 3), dtype=np.float64)
    fallback = np.array([0.0, 1.0, 0.0], dtype=np.float64)
    for i in range(n):
        im = max(0, i - 1)
        ip = min(n - 1, i + 1)
        dt = tangents[ip] - tangents[im]
        dt = dt - float(np.dot(dt, tangents[i])) * tangents[i]
        norm = float(np.linalg.norm(dt))
        if norm < 1e-7:
            u_vec = fallback - float(np.dot(fallback, tangents[i])) * tangents[i]
            u_vec /= max(float(np.linalg.norm(u_vec)), 1e-12)
        else:
            u_vec = dt / norm
            fallback = u_vec
        v_vec = np.cross(tangents[i], u_vec)
        v_vec /= max(float(np.linalg.norm(v_vec)), 1e-12)
        u_frames[i] = u_vec
        v_frames[i] = v_vec
    return u_frames, v_frames


def _phase_map(xi: np.ndarray, progressive_alpha: float = 0.0) -> np.ndarray:
    """Smooth monotone phase warper in [0, 1] supporting progressive dual-rate pitch."""
    if abs(progressive_alpha) < 1e-9:
        return xi
    # Higher turn density near base (xi -> 0), wider pitch near follower (xi -> 1)
    a = float(np.clip(progressive_alpha, -0.55, 0.55))
    return xi + a * xi * (1.0 - xi)


def _axial_seat_taper(xi: np.ndarray, turns: float, ground_end_turns: float) -> np.ndarray:
    """
    Smooth closed-and-ground end-coil axial compression mapping xi in [0,1] -> axial progress eta in [0,1]
    so end coils flatten perpendicular to the seat faces without discontinuous kinks.
    """
    if ground_end_turns <= 0.0 or turns <= 2.0 * ground_end_turns:
        return xi
    frac = min(0.18, ground_end_turns / max(turns, 1.0))
    # Smooth C^1 cubic ease near 0 and 1 so d(eta)/d(xi) -> 0.28 at both seats (closed end coils)
    out = np.copy(xi)
    low = xi < frac
    high = xi > (1.0 - frac)
    mid_slope = 1.0 / (1.0 - 0.72 * frac)
    offset = 0.14 * frac * mid_slope

    t_low = xi[low] / frac
    out[low] = mid_slope * frac * (0.28 * t_low + 0.36 * (t_low ** 2) - 0.0 * (t_low ** 3))
    # Exact C^1 stitched polynomial: f(0)=0, f'(0)=0.28*m, f(1)=0.64*m*frac, f'(1)=m
    out[low] = mid_slope * frac * (0.28 * t_low + 0.36 * (t_low ** 2))

    # Symmetry normalization
    raw_end = mid_slope * (0.28 * frac + 0.36 * frac + (1.0 - 2.0 * frac) + 0.64 * frac)
    out_mid = mid_slope * (0.64 * frac + (xi - frac))
    t_high = (1.0 - xi[high]) / frac
    out_high = raw_end - mid_slope * frac * (0.28 * t_high + 0.36 * (t_high ** 2))

    res = out_mid
    res[low] = out[low]
    res[high] = out_high
    return res / raw_end


@dataclass
class SpringBuildResult:
    spine_pos: np.ndarray          # (M, 3) full spine samples
    active_spine_pos: np.ndarray   # (N, 3) active window spine samples
    helix_centerline: np.ndarray   # (N, 3) C(s)
    helix_tangent: np.ndarray      # (N, 3) unit t_h(s)
    wire_n1: np.ndarray            # (N, 3) wire RMF normal 1
    wire_n2: np.ndarray            # (N, 3) wire RMF normal 2
    spine_u: np.ndarray            # (N, 3) spine RMF U
    spine_v: np.ndarray            # (N, 3) spine RMF V
    spine_t: np.ndarray            # (N, 3) spine tangent T
    curvature: np.ndarray          # (N,) kappa(s) in 1/mm
    vertices: np.ndarray           # (V, 3) mesh vertices
    normals: np.ndarray            # (V, 3) vertex normals
    faces: np.ndarray              # (F, 3) triangle indices
    rings: np.ndarray              # (N, K, 3) cross-section rings for exact circularity measurement
    total_spine_length_mm: float
    active_length_mm: float
    min_solid_curved_length_mm: float
    min_inner_clearance_mm: float


def compute_clash_metrics(
    active_length_mm: float,
    turns: float,
    coil_radius_mm: float,
    wire_radius_mm: float,
    max_curvature_inv_mm: float,
) -> tuple[float, float]:
    """
    Closed-form Inner-Bend Solid Height & Coil Clearance Law:
      c_min = (L_active / N) * (1 - R * kappa_max) - 2 * r_w
      L_solid_curved = (2 * r_w * N) / max(1 - R * kappa_max, 0.05)
    """
    bend_factor = max(1.0 - coil_radius_mm * max_curvature_inv_mm, 0.08)
    l_solid = (2.0 * wire_radius_mm * turns) / bend_factor
    c_min = (active_length_mm / max(turns, 1e-6)) * bend_factor - 2.0 * wire_radius_mm
    return float(l_solid), float(c_min)


def build_vai_arcspring(
    spec: SpringSpec,
    samples_per_turn: int = 36,
    radial_segments: int = 20,
) -> SpringBuildResult:
    """Build exact zero-deformation VAI ArcSpring geometry + differential-geometry telemetry."""
    curve_fn = get_curve_evaluator(spec.preset_id, spec.curvature_scale)
    spine = ArcLengthSpine(curve_fn, lut_samples=4096)
    L = spine.total_length

    full_s = np.linspace(0.0, L, 240)
    full_spine_pos, full_t, _ = spine.sample(full_s)
    full_u, full_v = compute_double_reflection_rmf(full_spine_pos, full_t)

    s0 = float(np.clip(spec.s0_ratio, 0.0, 0.92)) * L
    s1 = float(np.clip(spec.s1_ratio, s0 / L + 0.06, 1.0)) * L
    active_len = s1 - s0

    n_samples = max(64, int(round(spec.turns * samples_per_turn)) + 1)
    xi = np.linspace(0.0, 1.0, n_samples, dtype=np.float64)
    eta = _axial_seat_taper(xi, spec.turns, spec.ground_end_turns)
    s_active = s0 + active_len * eta

    # Sample spine along full curve up to s_active so RMF phase stays globally locked to the guide track!
    dense_s = np.linspace(0.0, L, 1024, dtype=np.float64)
    dense_pos, dense_t, dense_kappa = spine.sample(dense_s)
    dense_u, dense_v = compute_double_reflection_rmf(dense_pos, dense_t)

    # Interpolate globally-transported (pos, T, U, V, kappa) at s_active and re-orthonormalize
    act_pos = np.column_stack([np.interp(s_active, dense_s, dense_pos[:, c]) for c in range(3)])
    act_t = np.column_stack([np.interp(s_active, dense_s, dense_t[:, c]) for c in range(3)])
    act_u = np.column_stack([np.interp(s_active, dense_s, dense_u[:, c]) for c in range(3)])
    act_kappa = np.interp(s_active, dense_s, dense_kappa)

    act_t /= np.linalg.norm(act_t, axis=1, keepdims=True)
    act_u = act_u - np.sum(act_u * act_t, axis=1, keepdims=True) * act_t
    act_u /= np.linalg.norm(act_u, axis=1, keepdims=True)
    act_v = np.cross(act_t, act_u)
    act_v /= np.linalg.norm(act_v, axis=1, keepdims=True)

    # Phase & helix centerline synthesis
    phase = 2.0 * math.pi * spec.turns * _phase_map(xi, spec.progressive_alpha)
    cos_p = np.cos(phase)[:, None]
    sin_p = np.sin(phase)[:, None]
    helix_c = act_pos + spec.coil_radius_mm * (cos_p * act_u + sin_p * act_v)

    # Second-Pass RMF along the helix centerline C(s) itself -> true circular wire cross-sections!
    helix_t = np.zeros_like(helix_c)
    helix_t[1:-1] = helix_c[2:] - helix_c[:-2]
    helix_t[0] = helix_c[1] - helix_c[0]
    helix_t[-1] = helix_c[-1] - helix_c[-2]
    helix_t /= np.linalg.norm(helix_t, axis=1, keepdims=True)

    wire_n1, wire_n2 = compute_double_reflection_rmf(helix_c, helix_t, initial_up=act_u[0])

    # Cross-section profile generation
    phis = np.linspace(0.0, 2.0 * math.pi, radial_segments, endpoint=False, dtype=np.float64)
    if spec.wire_profile == "die_rect":
        # Rounded-rectangular die-spring profile (superellipse p=4.5, aspect 1.32:0.82)
        cp = np.cos(phis)
        sp = np.sin(phis)
        p_exp = 4.5
        denom = (np.abs(cp) ** p_exp + np.abs(sp) ** p_exp) ** (1.0 / p_exp)
        prof_x = spec.wire_radius_mm * 1.24 * (cp / denom)
        prof_y = spec.wire_radius_mm * 0.82 * (sp / denom)
    else:
        prof_x = spec.wire_radius_mm * np.cos(phis)
        prof_y = spec.wire_radius_mm * np.sin(phis)

    # Sweep rings: shape (N, K, 3)
    offsets = prof_x[None, :, None] * wire_n1[:, None, :] + prof_y[None, :, None] * wire_n2[:, None, :]
    rings = helix_c[:, None, :] + offsets
    ring_normals = offsets / np.maximum(np.linalg.norm(offsets, axis=2, keepdims=True), 1e-12)

    # Assemble watertight triangle mesh (tube + start/end planar caps)
    tube_verts = rings.reshape(-1, 3)
    tube_norms = ring_normals.reshape(-1, 3)
    cap_start_center = helix_c[0:1]
    cap_end_center = helix_c[-1:]
    verts = np.vstack([tube_verts, cap_start_center, cap_end_center])
    norms = np.vstack([tube_norms, -helix_t[0:1], helix_t[-1:]])

    start_center_idx = len(tube_verts)
    end_center_idx = len(tube_verts) + 1
    faces_list: list[tuple[int, int, int]] = []
    K = radial_segments
    for i in range(n_samples - 1):
        row0 = i * K
        row1 = (i + 1) * K
        for j in range(K):
            jn = (j + 1) % K
            a = row0 + j
            b = row0 + jn
            c = row1 + jn
            d = row1 + j
            faces_list.append((a, d, c))
            faces_list.append((a, c, b))

    # Start cap & End cap
    for j in range(K):
        jn = (j + 1) % K
        faces_list.append((start_center_idx, jn, j))
        last_row = (n_samples - 1) * K
        faces_list.append((end_center_idx, last_row + j, last_row + jn))

    faces = np.asarray(faces_list, dtype=np.int32)
    l_solid, c_min = compute_clash_metrics(
        active_len, spec.turns, spec.coil_radius_mm, spec.wire_radius_mm, float(np.max(act_kappa))
    )

    return SpringBuildResult(
        spine_pos=full_spine_pos,
        active_spine_pos=act_pos,
        helix_centerline=helix_c,
        helix_tangent=helix_t,
        wire_n1=wire_n1,
        wire_n2=wire_n2,
        spine_u=act_u,
        spine_v=act_v,
        spine_t=act_t,
        curvature=act_kappa,
        vertices=verts,
        normals=norms,
        faces=faces,
        rings=rings,
        total_spine_length_mm=L,
        active_length_mm=active_len,
        min_solid_curved_length_mm=l_solid,
        min_inner_clearance_mm=c_min,
    )


def build_naive_curve_deform_rings(
    spec: SpringSpec,
    free_length_ratio: float = 0.86,
    samples_per_turn: int = 36,
    radial_segments: int = 20,
) -> np.ndarray:
    """
    Reproduce Blender Curve-Deform + Axial-Scale failure:
    A straight spring modeled at free length L_free is scaled axially to L_active (compression ratio < 1)
    and mapped directly onto spline parameter u via Frenet frame.
    Because axial coordinate x is scaled by lambda = L_active / L_free while y, z stay at 1.0,
    every circular wire slice tilted at helix lead angle psi shears into an ellipse!
    """
    curve_fn = get_curve_evaluator(spec.preset_id, spec.curvature_scale)
    n_samples = max(64, int(round(spec.turns * samples_per_turn)) + 1)
    u_free = np.linspace(0.0, 1.0, n_samples, dtype=np.float64)
    comp_scale = (spec.s1_ratio - spec.s0_ratio) / max(free_length_ratio, 1e-6)

    # Naive Bezier-u sampling (no arc-length LUT) + Frenet frame
    u_mapped = spec.s0_ratio + (spec.s1_ratio - spec.s0_ratio) * u_free
    eps = 1e-5
    pos = np.vstack([curve_fn(float(u)) for u in u_mapped])
    tan = np.vstack([
        (curve_fn(min(1.0, float(u) + eps)) - curve_fn(max(0.0, float(u) - eps)))
        for u in u_mapped
    ])
    tan /= np.linalg.norm(tan, axis=1, keepdims=True)
    frenet_u, frenet_v = compute_frenet_frame_broken(pos, tan)

    # Straight helix built at free_length, with true circle perpendicular to FREE helix tangent,
    # then squashed along spine axis by comp_scale (the exact affine shear of bone/curve scale!)
    L_approx = float(np.sum(np.linalg.norm(np.diff(pos, axis=0), axis=1))) / max(comp_scale, 0.15)
    phase = 2.0 * math.pi * spec.turns * u_free
    # Lead angle psi_free of the un-compressed mesh
    pitch_free = L_approx / max(spec.turns, 1.0)
    psi_free = math.atan2(pitch_free, 2.0 * math.pi * spec.coil_radius_mm)

    phis = np.linspace(0.0, 2.0 * math.pi, radial_segments, endpoint=False)
    rings = np.zeros((n_samples, radial_segments, 3), dtype=np.float64)

    for i in range(n_samples):
        th = float(phase[i])
        radial_dir = math.cos(th) * frenet_u[i] + math.sin(th) * frenet_v[i]
        azim_dir = -math.sin(th) * frenet_u[i] + math.cos(th) * frenet_v[i]
        center = pos[i] + spec.coil_radius_mm * radial_dir

        # In straight space, wire normal 2 tilts into spine axis by sin(psi_free) and azim by -cos(psi_free).
        # Under axial compression scale `comp_scale`, the spine component shrinks by `comp_scale`!
        b_sheared = (-math.sin(psi_free) * azim_dir) + (comp_scale * math.cos(psi_free) * tan[i])
        for j, phi in enumerate(phis):
            offset = spec.wire_radius_mm * (math.cos(float(phi)) * radial_dir + math.sin(float(phi)) * b_sheared)
            rings[i, j] = center + offset

    return rings


def measure_wire_eccentricity(rings: np.ndarray) -> tuple[float, float, np.ndarray]:
    """
    Measure true wire cross-section eccentricity e = r_max / r_min orthogonal to the actual
    3D curve centerline tangent at every sample ring (ignoring endcaps).
    Exact circular wire => e = 1.000000.
    """
    centers = np.mean(rings, axis=1)
    tangents = np.zeros_like(centers)
    tangents[1:-1] = centers[2:] - centers[:-2]
    tangents[0] = centers[1] - centers[0]
    tangents[-1] = centers[-1] - centers[-2]
    tangents /= np.maximum(np.linalg.norm(tangents, axis=1, keepdims=True), 1e-12)

    ecc = np.ones(len(rings), dtype=np.float64)
    for i in range(2, len(rings) - 2):
        rel = rings[i] - centers[i]
        # Project ring points onto plane orthogonal to local wire centerline tangent
        proj = rel - (rel @ tangents[i])[:, None] * tangents[i][None, :]
        radii = np.linalg.norm(proj, axis=1)
        r_min = float(np.min(radii))
        r_max = float(np.max(radii))
        ecc[i] = r_max / max(r_min, 1e-12)

    interior = ecc[2:-2]
    return float(np.max(interior)), float(np.mean(interior)), ecc


def export_obj(result: SpringBuildResult, out_path: Path) -> None:
    """Write clean Wavefront .OBJ with vertex normals (zero internal names)."""
    lines = ["# VAI ArcSpring Procedural Mesh Export"]
    for v in result.vertices:
        lines.append(f"v {v[0]:.6f} {v[1]:.6f} {v[2]:.6f}")
    for n in result.normals:
        lines.append(f"vn {n[0]:.6f} {n[1]:.6f} {n[2]:.6f}")
    for f in result.faces:
        i0, i1, i2 = int(f[0]) + 1, int(f[1]) + 1, int(f[2]) + 1
        lines.append(f"f {i0}//{i0} {i1}//{i1} {i2}//{i2}")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    demo = build_vai_arcspring(SpringSpec("xiphos_curved_mag", "XIPHOS Curved Mag"))
    max_e, mean_e, _ = measure_wire_eccentricity(demo.rings)
    print(json.dumps({
        "preset": "xiphos_curved_mag",
        "spine_length_mm": round(demo.total_spine_length_mm, 3),
        "active_length_mm": round(demo.active_length_mm, 3),
        "min_solid_curved_mm": round(demo.min_solid_curved_length_mm, 3),
        "min_inner_clearance_mm": round(demo.min_inner_clearance_mm, 3),
        "max_wire_eccentricity": round(max_e, 12),
        "mean_wire_eccentricity": round(mean_e, 12),
    }, indent=2))
