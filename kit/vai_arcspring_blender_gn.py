"""
VAI ArcSpring — Blender 4.x / 5.x Procedural Geometry Nodes Kit (vai_arcspring_blender_gn.py)

Paste into Blender's Scripting tab and press Run.
Creates a live Bezier guide spline (`VAI_ArcSpring_Guide`) with `twist_mode = 'MINIMUM'`
(Blender's native Bishop / Rotation-Minimizing Frame) and attaches a procedural Geometry Nodes
modifier (`VAI_ArcSpring_GN`) that:
  1. Resamples the guide spline to uniform arc-length intervals.
  2. Trims active window [Start_Factor, End_Factor] so the spring slides OR compresses cleanly.
  3. Offsets vertices into a helix using the Minimum-Twist Normal & Binormal (T x N).
  4. Converts the resulting 3D helix spline itself via Curve-to-Mesh with a circular wire profile
     so every cross-section is swept perpendicular to the HELIX tangent (0.00% wire shear).
"""

import math
import bpy


def build_vai_arcspring_nodegroup(name: str = "VAI_ArcSpring_GN") -> bpy.types.NodeTree:
    if name in bpy.data.node_groups:
        bpy.data.node_groups.remove(bpy.data.node_groups[name])

    ng = bpy.data.node_groups.new(name=name, type="GeometryNodeTree")
    iface = ng.interface

    iface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
    s_start = iface.new_socket("Start Factor", in_out="INPUT", socket_type="NodeSocketFloat")
    s_start.default_value, s_start.min_value, s_start.max_value = 0.06, 0.0, 0.95
    s_end = iface.new_socket("End Factor", in_out="INPUT", socket_type="NodeSocketFloat")
    s_end.default_value, s_end.min_value, s_end.max_value = 0.88, 0.05, 1.0
    s_turns = iface.new_socket("Turns", in_out="INPUT", socket_type="NodeSocketFloat")
    s_turns.default_value, s_turns.min_value, s_turns.max_value = 12.0, 1.0, 80.0
    s_rad = iface.new_socket("Coil Radius", in_out="INPUT", socket_type="NodeSocketFloat")
    s_rad.default_value, s_rad.min_value = 0.0075, 0.0005
    s_wrad = iface.new_socket("Wire Radius", in_out="INPUT", socket_type="NodeSocketFloat")
    s_wrad.default_value, s_wrad.min_value = 0.00115, 0.0001
    s_res = iface.new_socket("Samples", in_out="INPUT", socket_type="NodeSocketInt")
    s_res.default_value, s_res.min_value = 384, 32

    iface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")

    nodes = ng.nodes
    links = ng.links

    n_in = nodes.new("NodeGroupInput")
    n_out = nodes.new("NodeGroupOutput")

    # 1. Trim active arc-length window [Start Factor, End Factor]
    n_trim = nodes.new("GeometryNodeTrimCurve")
    n_trim.mode = "FACTOR"
    links.new(n_in.outputs["Geometry"], n_trim.inputs["Curve"])
    links.new(n_in.outputs["Start Factor"], n_trim.inputs["Start"])
    links.new(n_in.outputs["End Factor"], n_trim.inputs["End"])

    # 2. Uniform arc-length resampling
    n_res = nodes.new("GeometryNodeResampleCurve")
    n_res.mode = "COUNT"
    links.new(n_trim.outputs["Curve"], n_res.inputs["Curve"])
    links.new(n_in.outputs["Samples"], n_res.inputs["Count"])

    # 3. Phase angle theta = 2 * pi * Turns * SplineFactor
    n_param = nodes.new("GeometryNodeSplineParameter")
    n_tau = nodes.new("ShaderNodeMath")
    n_tau.operation = "MULTIPLY"
    n_tau.inputs[1].default_value = 2.0 * math.pi
    links.new(n_in.outputs["Turns"], n_tau.inputs[0])

    n_theta = nodes.new("ShaderNodeMath")
    n_theta.operation = "MULTIPLY"
    links.new(n_param.outputs["Factor"], n_theta.inputs[0])
    links.new(n_tau.outputs["Value"], n_theta.inputs[1])

    n_cos = nodes.new("ShaderNodeMath")
    n_cos.operation = "COSINE"
    links.new(n_theta.outputs["Value"], n_cos.inputs[0])

    n_sin = nodes.new("ShaderNodeMath")
    n_sin.operation = "SINE"
    links.new(n_theta.outputs["Value"], n_sin.inputs[0])

    # 4. Orthonormal Minimum-Twist Frame (T, N, B = T x N)
    n_tan = nodes.new("GeometryNodeInputTangent")
    n_nrm = nodes.new("GeometryNodeInputNormal")
    n_bin = nodes.new("ShaderNodeVectorMath")
    n_bin.operation = "CROSS_PRODUCT"
    links.new(n_tan.outputs["Tangent"], n_bin.inputs[0])
    links.new(n_nrm.outputs["Normal"], n_bin.inputs[1])

    n_u_term = nodes.new("ShaderNodeVectorMath")
    n_u_term.operation = "SCALE"
    links.new(n_nrm.outputs["Normal"], n_u_term.inputs[0])
    links.new(n_cos.outputs["Value"], n_u_term.inputs["Scale"])

    n_v_term = nodes.new("ShaderNodeVectorMath")
    n_v_term.operation = "SCALE"
    links.new(n_bin.outputs["Vector"], n_v_term.inputs[0])
    links.new(n_sin.outputs["Value"], n_v_term.inputs["Scale"])

    n_dir = nodes.new("ShaderNodeVectorMath")
    n_dir.operation = "ADD"
    links.new(n_u_term.outputs["Vector"], n_dir.inputs[0])
    links.new(n_v_term.outputs["Vector"], n_dir.inputs[1])

    n_offset = nodes.new("ShaderNodeVectorMath")
    n_offset.operation = "SCALE"
    links.new(n_dir.outputs["Vector"], n_offset.inputs[0])
    links.new(n_in.outputs["Coil Radius"], n_offset.inputs["Scale"])

    n_setpos = nodes.new("GeometryNodeSetPosition")
    links.new(n_res.outputs["Curve"], n_setpos.inputs["Geometry"])
    links.new(n_offset.outputs["Vector"], n_setpos.inputs["Offset"])

    # 5. Sweep circular wire orthogonal to the HELIX tangent itself (0.00% cross-section shear!)
    n_prof = nodes.new("GeometryNodeCurvePrimitiveCircle")
    n_prof.inputs["Resolution"].default_value = 20
    links.new(n_in.outputs["Wire Radius"], n_prof.inputs["Radius"])

    n_c2m = nodes.new("GeometryNodeCurveToMesh")
    n_c2m.inputs["Fill Caps"].default_value = True
    links.new(n_setpos.outputs["Geometry"], n_c2m.inputs["Curve"])
    links.new(n_prof.outputs["Curve"], n_c2m.inputs["Profile Curve"])

    links.new(n_c2m.outputs["Mesh"], n_out.inputs["Geometry"])
    return ng


def create_demo_curved_spring() -> bpy.types.Object:
    curve_data = bpy.data.curves.new("VAI_ArcSpring_Spine", type="CURVE")
    curve_data.dimensions = "3D"
    # CRITICAL: MINIMUM twist computes the Bishop / Rotation-Minimizing Frame (no inflection flip!)
    curve_data.twist_mode = "MINIMUM"
    spline = curve_data.splines.new("BEZIER")
    spline.bezier_points.add(2)
    coords = [(-0.06, 0.0, 0.0), (0.0, 0.022, 0.0), (0.06, 0.0, 0.012)]
    for pt, co in zip(spline.bezier_points, coords):
        pt.co = co
        pt.handle_left_type = "AUTO"
        pt.handle_right_type = "AUTO"

    obj = bpy.data.objects.new("VAI_ArcSpring", curve_data)
    bpy.context.collection.objects.link(obj)
    mod = obj.modifiers.new("VAI_ArcSpring", type="NODES")
    mod.node_group = build_vai_arcspring_nodegroup()
    return obj


if __name__ == "__main__":
    create_demo_curved_spring()
