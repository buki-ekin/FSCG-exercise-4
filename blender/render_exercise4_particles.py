"""Render official Exercise 4 VTK particles without metaball surface inflation."""

import struct
import sys
from pathlib import Path

import bpy
import mathutils


def read_points(path):
    data = path.read_bytes()
    header_start = data.index(b"POINTS ")
    header_end = data.index(b"\n", header_start)
    count = int(data[header_start:header_end].split()[1])
    start = header_end + 1
    values = struct.unpack(">" + "d" * count * 3, data[start:start + count * 24])
    return [values[index:index + 3] for index in range(0, len(values), 3)]


def look_at(obj, point):
    obj.rotation_euler = (point - obj.location).to_track_quat("-Z", "Y").to_euler()


args = sys.argv[sys.argv.index("--") + 1:]
if len(args) not in {2, 3}:
    raise RuntimeError("usage: blender --background --python render_exercise4_particles.py -- VTK_DIR OUTPUT_DIR [radius]")
vtk_folder = Path(args[0]).resolve()
output_folder = Path(args[1]).resolve()
particle_radius = float(args[2]) if len(args) == 3 else 0.0045
output_folder.mkdir(parents=True, exist_ok=True)
vtk_files = sorted(vtk_folder.glob("fluid_*.vtk"))
if not vtk_files:
    raise RuntimeError(f"No fluid_*.vtk files found in {vtk_folder}")

bpy.ops.object.select_all(action="SELECT")
bpy.ops.object.delete(use_global=False)

mesh = bpy.data.meshes.new("OfficialPBFParticles")
mesh.from_pydata(read_points(vtk_files[0]), [], [])
particles = bpy.data.objects.new("Official 5 mm particles", mesh)
bpy.context.collection.objects.link(particles)

water = bpy.data.materials.new("Water particles (diagnostic render)")
water.use_nodes = True
shader = water.node_tree.nodes.get("Principled BSDF")
shader.inputs["Base Color"].default_value = (0.015, 0.22, 0.80, 1.0)
shader.inputs["Metallic"].default_value = 0.05
shader.inputs["Roughness"].default_value = 0.18

nodes_group = bpy.data.node_groups.new("ParticlesAsSmallSpheres", "GeometryNodeTree")
nodes_group.interface.new_socket(name="Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
nodes_group.interface.new_socket(name="Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
nodes = nodes_group.nodes
links = nodes_group.links
group_in = nodes.new("NodeGroupInput")
group_out = nodes.new("NodeGroupOutput")
to_points = nodes.new("GeometryNodeMeshToPoints")
to_points.inputs["Radius"].default_value = particle_radius
ico = nodes.new("GeometryNodeMeshIcoSphere")
ico.inputs["Radius"].default_value = particle_radius
ico.inputs["Subdivisions"].default_value = 1
instance = nodes.new("GeometryNodeInstanceOnPoints")
set_material = nodes.new("GeometryNodeSetMaterial")
set_material.inputs["Material"].default_value = water
links.new(group_in.outputs["Geometry"], to_points.inputs["Mesh"])
links.new(to_points.outputs["Points"], instance.inputs["Points"])
links.new(ico.outputs["Mesh"], instance.inputs["Instance"])
links.new(instance.outputs["Instances"], set_material.inputs["Geometry"])
links.new(set_material.outputs["Geometry"], group_out.inputs["Geometry"])
modifier = particles.modifiers.new("Particle diagnostic renderer", "NODES")
modifier.node_group = nodes_group

# Floor and back wall give scale without pretending to be the reconstructed surface.
def add_box(name, location, scale):
    bpy.ops.mesh.primitive_cube_add(location=location)
    obj = bpy.context.object
    obj.name = name
    obj.scale = scale
    bpy.ops.object.transform_apply(location=False, rotation=False, scale=True)
    return obj


tank_material = bpy.data.materials.new("Tank")
tank_material.use_nodes = True
tank_shader = tank_material.node_tree.nodes.get("Principled BSDF")
tank_shader.inputs["Base Color"].default_value = (0.08, 0.09, 0.11, 1.0)
tank_shader.inputs["Roughness"].default_value = 0.3
floor = add_box("Tank floor", (0.4, 0.15, -0.006), (0.4, 0.15, 0.006))
back = add_box("Tank back", (0.4, 0.306, 0.3), (0.4, 0.006, 0.3))
floor.data.materials.append(tank_material)
back.data.materials.append(tank_material)

bpy.ops.object.camera_add(location=(1.03, -1.05, 0.77))
camera = bpy.context.object
camera.data.lens = 52
look_at(camera, mathutils.Vector((0.34, 0.14, 0.24)))
bpy.context.scene.camera = camera

bpy.ops.object.light_add(type="AREA", location=(0.2, -0.3, 1.25))
bpy.context.object.data.energy = 900
bpy.context.object.data.shape = "DISK"
bpy.context.object.data.size = 0.8
bpy.ops.object.light_add(type="AREA", location=(0.9, 0.4, 0.75))
bpy.context.object.data.energy = 550
bpy.context.object.data.size = 0.5

scene = bpy.context.scene
scene.render.engine = "BLENDER_EEVEE"
scene.render.resolution_x = 800
scene.render.resolution_y = 600
scene.render.resolution_percentage = 100
scene.render.image_settings.file_format = "PNG"
scene.render.fps = 30
scene.world.color = (0.008, 0.012, 0.025)

bpy.ops.wm.save_as_mainfile(filepath=str(output_folder / "exercise4_particles.blend"))
for frame, vtk_file in enumerate(vtk_files):
    points = read_points(vtk_file)
    if len(points) != len(mesh.vertices):
        raise RuntimeError("Particle count changed; this renderer expects a fixed count.")
    mesh.vertices.foreach_set("co", [coordinate for point in points for coordinate in point])
    mesh.update()
    scene.frame_set(frame + 1)
    scene.render.filepath = str(output_folder / f"frame_{frame:04d}.png")
    bpy.ops.render.render(write_still=True)
    print(f"Rendered {frame + 1}/{len(vtk_files)} from {vtk_file.name}")
