# STEP mesh choices

Use CAD face tags from the imported model or a model-owned Python face
selection. Sizes, layer heights and CAD tolerances are in millimetres.

| Request | Output and geometry |
|---|---|
| Volume, Tet, order 1 | Audited Tet4 with tagged Tri3 boundary |
| Volume, Tet, order 2 | Tet10 with a tagged Tri6 boundary on a supported single solid. Straight geometry interpolates edge midpoints. Curved geometry projects eligible shared midsides onto their owning CAD edge or trimmed face and certifies the resulting cells. |
| Volume, mixed, wall layers | Prism6 on selected walls and a conforming Tet4 core on verified circular CAD sweeps and supported planar ducts and rectangular elbows. The layer schedule applies inward from each selected wall. |
| Volume, Hex, mapped or swept | All Hex8 on supported blocks, straight annular sweeps, hollow circular elbows and verified planar translations. Blocks, straight annuli and planar sweeps also support Hex27 with Quad9 boundary faces. |
| Volume, Hex, auto | A supported native linear route that produces all Hex8 |
| Volume, mixed, hex-dominant | Supported native hex-dominant routes that contain Hex8 and allow other linear volume cells |
| Surface, Tri | An independently prepared, CAD-checked, tagged Tri3 shell |
| Surface, Quad, mapped or swept | The source cap of the verified hex layout, emitted as Quad4 or Quad9 at the requested order |
| Curve, Line | Line2 segments on original CAD edges of a checked triangulated shell |

Volume Tet4 remains the default. Explicit requests raise a meshing error or
return a CLI refusal when the geometry or requested combination is unsupported.
The report gives the actual cell counts, CAD tags and the applicable validation
results. Tri3 and Line2 standalone requests use uniform sizing on one solid.

## Native Tet10

```python
import paacs_mesh as pm

cylinder = pm.read_step("tests/fixtures/cad/cylinder.step")
mesh = cylinder.mesh(.45, family="tet", order=2, geometry="curved")
mesh.write("cylinder.msh")
print(mesh.report["tet10"])
```

For Tet10, `geometry="auto"` selects CAD-curved geometry and
`geometry="straight"` requests midpoint placement. The linear audit and
shape summary describe the Tet4 corners. The `tet10` report gives the
whole-element Jacobian certificate, integrated volume and sampled boundary
error of the published quadratic cells.

## Prism6 wall layers

```python
wall = cylinder.select_faces(surface="cylinder", expect=1)
mesh = cylinder.mesh(.6, family="mixed", method="wall-layers",
                     wall_faces=wall, first_layer_height=.04,
                     layer_count=3, layer_growth=1.2)
print(mesh.report["wall_layers"])
```

For a six-faced planar duct, select one wall or two opposite walls.
The patches must be quadrilaterals joined by four parallel straight edges.
A linearly narrowing passage is supported. Heights are measured normal to
each CAD wall, so a sloped wall can have a different column length for the
same first height. Gap fitting uses the tightest corner of the passage.

Use the cylinder for a straight pipe, the owned elbow for a toroidal bend,
or the thin annulus fixture for opposing layer stacks. A schedule that leaves
insufficient room for a valid core refuses with a diagnostic. Each prism is
checked over its full reference cell, and the interface shares node IDs with
the core. The report distinguishes achieved height, growth and total thickness.
An extruded rectangular elbow can use the same method across CAD seams. The
footprint must have two straight leads tangent to a single circular bend, two
concentric wall radii, a constant width, two planar end sections and two
parallel planar caps. The bend angle can be up to 180 degrees. Select all
three side faces of the inner wall, the outer wall, or both. On the example
rectangular elbow the chains are [1, 2, 3] and [5, 6, 7]. Selection order
is immaterial. The mesh shares node IDs at each seam and reports the measured
normal layer heights separately for each CAD face. The chord bound applies
to the faceted cylindrical walls. Caps, inlets and outlets remain planar.
Twisted profiles, varying radii, partial wall chains and sharp elbows require
other meshing routes.

On a uniform annular gap or a supported planar or rectangular elbow duct, set `fit_layers_to_gap=True` to permit dropping
complete layers nearest the core. The first height and growth are preserved,
and the report records the reduced count on each wall. A request still
refuses if even the first layers consume the core.

## Mapped and swept hex

```python
box = pm.read_step("tests/fixtures/cad/box.step")
settings = dict(method="mapped", divisions=(2, 3, 4), grading=(1, 1.2, 1.5))
linear = box.mesh(.5, family="hex", **settings)
source = linear.report["hex"]["source_face"]
target = linear.report["hex"]["target_face"]
caps = dict(source_face=source, target_face=target)
box.mesh(.5, dimension="surface", family="quad", **settings, **caps).write("cap.vtk")
box.mesh(.5, family="hex", order=2, **settings, **caps).write("box.msh")
```

Mapped counts and grading follow the local U, V and source-to-target W axes.
Annular sweeps use radial, circumferential and axial coordinates. The periodic
circumferential direction uses uniform spacing. Grading specifies end-to-start
edge-spacing ratios. Quadratic elevation shares nodes on adjacent cells and
certifies the Jacobian over each cell. The `hex` report gives the cap tags,
realized divisions and, for order 2, the certificate counts.

A straight translation of a planar polygonal cap also supports swept Hex8
on a single solid. Select a source face, optionally constrain its target,
and use the target size to control in-plane resolution. Each cap triangle
produces three quads with shared edge midpoints. The third division and grading
control the sweep direction. The first two divisions must be zero (automatic)
with unit grading. The report uses zero for the two unstructured in-plane
division counts. Straight Hex27 elevation is available. For example, the
project's L-section supports four graded intervals along its extrusion.

```python
beam = pm.read_step("tests/fixtures/cad/engineering/l_section.step")
mesh = beam.mesh(.65, family="hex", method="swept", order=2,
                 source_face=7, target_face=8,
                 divisions=(0, 0, 4), grading=(1, 1, 1.3))
```

On a verified straight annulus, `method="swept", order=2, geometry="curved"`
interpolates the cylindrical sweep at its higher-order nodes. The route
checks the actual mapped CAD boundary samples and integrated volume, in
addition to the whole-cell Jacobians. The default Hex27 geometry follows the
linear Hex8 map.

A single hollow circular elbow can also use a swept Hex8 mesh. PAACS
recognizes two toroidal walls with the same centerline circle and two planar
annular ends. The wall mesh retains all four original STEP face tags. For a
180° bend the end faces lie in the same plane. Their distinct trimmed-face
centroids identify the two ports.

```python
elbow = pm.read_step("tests/fixtures/cad/engineering/hollow_return_elbow.step")
mesh = elbow.mesh(.35, family="hex", method="swept",
                  divisions=(2, 96, 128), grading=(1.2, 1, 1.3))
print(mesh.report["hex"]["source_face"], mesh.report["hex"]["target_face"])
```

The three counts run through the wall thickness, around the tube cross
section and along the bend. The circumferential spacing is uniform.
Supply a bend division count when grading along the bend. Selecting the
opposite source cap reverses the bend grading. Omit divisions and grading
for automatic sizing against the chord and volume tolerances. The same
geometry also accepts `family="hex", method="auto"`. Explicit counts must
still meet these tolerances. The 90° and 180° STEP fixtures exercise the
single-bend linear route. Elbows joined to straight leads, branched pipes,
eccentric bores, and quadratic bends are outside its scope.

Connected assemblies of rectangular blocks with parallel corresponding edges
can use one mapped recipe with `assembly="conforming"`. The assembly can
have any rigid orientation in the STEP coordinate system. PAACS derives a
shared frame from the CAD faces, lays out the grid in that frame, and writes
nodes in the original STEP coordinates. A full-face join needs matching quad grids.
For partial contact, automatic Hex8 sizing splits both faces along the
boundary of their rectangular intersection. This supports pads inside the
plate, flush with its rim, or overhanging an edge or corner. The two bodies
share nodes across the contact patch, including its perimeter. The exposed
plate and the underside of the overhang each retain their original CAD
face tag. Each solid retains its original body tag.

One or two rectangular pads can turn independently in the plane of the same
plate face. Use the same automatic mapped Hex8 recipe. The mesher divides
the plate and pad faces along their outlines and extrudes matching quads
through each solid. Each pad shares nodes with the plate across its own
contact polygon and perimeter. In `turned_supported_pad.step` the full
2 mm² underside is supported.
In `turned_overhanging_pad.step` a plate edge clips off a triangle of
1/6 mm², leaving a five-sided contact of 11/6 mm². The exposed triangle
keeps the pad's underside face tag.

In `two_turned_pads.step`, the two pads turn in opposite directions.
The fully supported pad has 3 mm² of contact and the overhanging pad has
11/6 mm². Their footprints are separated and their volume meshes have
no common node IDs. Both interface rows reference the same plate face.
At a 0.7 mm target size the two patches contain 16 and 20 quads. The
mesher improves the common quadrilateral grid before extrusion. It fixes
corners and contact intersections, slides edge nodes along their original
CAD sides, and retains the best convex grid measured across all bodies.
The minimum Hex8 quality is 0.1557 on this fixture and 0.1583 with the
supported pad turned to −22.62°. Both meshes preserve the contact areas
and have zero cells below 0.10. These are fixture measurements. Use
`minimum_quality` to enforce a quality floor on other assemblies.

```python
part = pm.read_step("tests/fixtures/cad/engineering/contact_pad.step")
mesh = part.mesh(.7, family="hex", method="mapped", assembly="conforming")
interface = mesh.report["hex"]
print(interface["interface_quads"], interface["interface_area"])  # 6, 2.0 mm²
```

For a plate carrying several pads, `mesh.report["hex"]["interfaces"]` has
one row per joined body pair. The rows identify the original bodies and their
matching CAD faces in the same order. Each row reports the matched quad count,
distinct shared Hex8 node count and contact area in mm².

```python
part = pm.read_step("tests/fixtures/cad/engineering/two_unequal_pads.step")
mesh = part.mesh(.7, family="hex", method="mapped", assembly="conforming")
for row in mesh.report["hex"]["interfaces"]:
    print(row["body_tags"], row["face_tags"], row["shared_quads"], row["shared_nodes"], row["area"])
```

In this STEP file the two pad footprints measure 3 and 6 mm². The plate
shares nodes with each pad. The pads share zero nodes with one another.
In `three_body_stack.step` the plate-to-middle contact measures 12 mm² and
the middle-to-top contact measures 3 mm². The top and plate share zero nodes.
The companion fixtures `rotated_two_unequal_pads.step` and
`rotated_three_body_stack.step` give the same contact areas and shared-node
counts after a rigid rotation about an oblique axis.
`interface_quads` and `interface_area` total all contacts, and
`interface_corner_nodes` counts distinct shared Hex8 corner nodes.
For a single contact, `interface_face_tags` identifies its two CAD faces.
These counts describe the linear grid before any whole-face Hex27 elevation.

The shared quads are internal faces of the Hex8 cells. Only the exterior
quads appear in the boundary mesh. A gap that disconnects a body, material
overlap, or contact along only a line or point returns `unresolved_body_interface`. For
two certified boxes in the shared frame, `hex.cad_interface` in the meshing report
identifies the bodies, geometric relation, shortest gap in mm and material
overlap in mm³. These measurements are also available on
`MeshingError.report["hex"]["cad_interface"]` when a join is refused.
The independent-turn recipe requires parallel mating faces. With two pads,
both must touch the same plate face and have positive lateral separation.
Other multi-block layouts, including stacks, require parallel corresponding
edges across all bodies.
The rotated-box check estimates coordinate uncertainty from the STEP face
vertices. It refuses a join when the planes cannot be distinguished reliably
or the estimated uncertainty exceeds 10⁻¹⁰ mm.
Assemblies with any partial patch use automatic linear Hex8 sizing.
Requesting explicit divisions, nonuniform grading, or quadratic order
for a partial patch returns `unsupported_control`.

For example, `overhang_corner_pad.step` places a 2 × 1 mm pad across two
plate edges. Its contact rectangle measures 1 × 0.5 mm, leaving 1.5 mm² of
pad underside and 23.5 mm² of plate top exposed. At a 0.7 mm target size
the two bodies share two quadrilaterals and six node IDs.

### Verify shared faces after saving

Run `paacs-mesh audit pad.paacsmesh --interfaces --require-boundary` with the
native CLI, or `pm.audit_archive("pad.paacsmesh", interfaces=True, require_boundary=True)`
in Python. The same option is available on `mesh.audit()`. Each row in
`interfaces` identifies two volume body tags and gives their shared face
count, distinct shared node count, area in squared mesh units and number of
faces with opposite winding. On the 0.7 mm flush-corner fixture, the row
contains six shared faces, twelve shared nodes and 2 mm² of contact.

The audit reconstructs tagged linear faces from node IDs. Coincident faces
with separate nodes produce no row. A warped quad uses the two triangles
along the diagonal through its lowest node ID. An empty list means the scan
found no shared faces between distinct tagged bodies. A null value means
the scan was unavailable, including for quadratic elements. The geometry
measurements for gaps and overlaps require the original STEP model.

## Feature refinement

On a single STEP solid, select the actual faces containing the feature and
supply a local target in millimetres. A positive growth ratio above one
increases the target until it reaches the global size. A ratio of one keeps
the local size everywhere. Each control uses the shortest distance to its
trimmed face. Where controls overlap, the smallest requested size wins.

```python
import paacs_mesh as pm

part = pm.read_step("tests/fixtures/cad/engineering/sizing_bracket.step")
bore = part.select_faces(surface="cylinder", radius=(.64, .66), expect=1)
fillet = part.select_faces(surface="cylinder", radius=(.59, .61), expect=1)
mesh = part.mesh(.9, assembly="conforming", selected_face_sizes=[
    (bore, .17, {"growth": 1.55, "fine_band": .1}),
    (fillet, .17, {"transition_distance": 1.1, "fine_band": .1}),
])
```

Both profiles hold the .17 mm target through the first .1 mm. Outside that
band, ratio `g` increases the target by `2(g - 1)/(g + 1)` millimetres per
millimetre of distance. The fixed-distance profile reaches .9 mm exactly
1.2 mm from its face. Each field then stays at .9 mm. To preview a profile
before meshing, call `pm.FaceSize(bore.tags[0], .17, growth=1.55,
fine_band=.1).target_at_distance(.5, .9)`. Actual element edges also reflect
curvature and connectivity.

On supported prism-layer meshes, set `minimum_core_thickness` to reserve
space beyond the final prism layer. The clearance is measured along the
supported layer columns, or radially on a tube. With `fit_layers_to_gap=True`
the mesher keeps the largest whole-layer count that fits. It preserves the
first height and growth ratio. If even the first layer would consume the
reserve, meshing returns `layers_consume_core`. With fitting disabled, all
requested layers must fit.

```python
duct = pm.read_step("tests/fixtures/cad/engineering/tight_passage.step")
walls = duct.mesh(.65, family="mixed", method="wall-layers", wall_faces=[5, 6],
                  first_layer_height=.04, layer_growth=1.2, layer_count=3,
                  fit_layers_to_gap=True, minimum_core_thickness=.05)
print(walls.report["wall_layers"]["achieved_core_thickness"])  # 0.10 mm
```

Both CLIs accept repeatable `--face-size-growth TAG SIZE BAND RATIO` and
`--face-size-distance TAG SIZE BAND DISTANCE`, and `--minimum-core-thickness MM`
for wall layers.

## Command line

```sh
paacs-mesh tests/fixtures/cad/cylinder.step cylinder.msh --size .45 --family tet --order 2 --geometry curved
paacs-cad-mesh tests/fixtures/cad/box.step .5 box.vtk --native-cad --family hex --method mapped --divisions 2 3 4 --output-format vtk --report-json
```

The native executable accepts `--dimension`, `--family`, `--method`,
`--order`, `--geometry`, `--source-face`, `--target-face`, `--divisions`,
`--grading`, `--wall-face` (repeatable), `--first-layer-height`,
`--layer-count`, `--layer-growth` and `--fit-layers-to-gap`. Its output format defaults to the
native archive. The Python CLI uses the output extension.

Use [native mesh qualification](MESH_QUALIFICATION.md) to audit the saved volume
mesh or check that its VTK or MSH export matches the archive.
