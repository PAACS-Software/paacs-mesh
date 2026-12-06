# Engineering STEP fixtures

These original millimetre-scale solids are defined in the engineering fixture
generator in tests/occt_corpus.cpp. Run the paacs-occt-corpus executable with
--engineering-steps and a new directory to reproduce them. The generator uses
OCCT to write each STEP file and checks its analytic volume after reimport.

| File | Geometry | Volume (mm^3) |
|---|---|---:|
| branch_junction.step | Square vertical passage with two transverse branches at different heights | 7 |
| blind_pocket.step | 4 x 3 x 2 block with a 2 x 1 x 1 blind pocket | 22 |
| rectangular_duct.step | 4 x 2 x 1 fluid domain | 8 |
| narrowing_passage.step | 4 mm long, 2 mm wide passage narrowing from 1 to 0.4 mm | 5.6 |
| l_section.step | 4 mm extrusion of an L-shaped cap of area 4 mm^2 | 16 |
| rotated_narrowing_duct.step | Narrowing passage rigidly rotated about an oblique axis | 5.6 |
| thin_l_beam.step | 18 mm extrusion with 0.25 mm thick legs | 21.375 |
| tight_passage.step | 3 x 1 x 0.18 mm passage | 0.54 |

## Reproduce the mesh checks

Run the Python STEP regressions using an environment containing the local
native module and OCCT runtime.

```sh
python -m unittest discover -s python/tests -p test_engineering_steps.py -v
```

At 0.65 mm target size the blind pocket has 1,197 Tet4 cells and the branching
junction has 541. Selecting faces 5 and 6 on the duct, or faces 1 and 3 on the
narrowing passage, gives 336 Prism6 and 336 Tet4 cells with a first layer of
0.04 mm, three layers per wall and a growth factor of 1.2. Sweeping the
L-section between faces 7 and 8 gives 357 Hex8 or 357 Hex27 cells. The tests
also check 0.45 and 0.90 mm target sizes and measure the material volume against
each solid's analytic value.

The [exchange checks](../../../../docs/MESH_EXCHANGE.md) describe how to
repeat the optional Kratos and Netgen imports.

Run `python benchmarks/qualify_engineering_steps.py --output engineering.json` with an installed wheel to measure mesh time, process peak memory, shape quality and CAD-volume error across three target sizes.

## Rectangular elbows

The 1.2.5 fixture generator also accepts --engineering-elbows followed by a new
directory. It writes rectangular_elbow.step and rotated_rectangular_elbow.step.
Both have a 1 x 1.2 mm rectangular cross section, 2 mm straight leads and
a 90-degree bend about a 3 mm centerline radius. Their analytic volume is
1.2 (4 + 3 pi / 2) cubic millimetres. The imported boundary has ten face tags.
A third file, skew_lead_elbow.step, offsets the entry by 0.35 mm. Its topology
and volume match the reference elbow, but its lead meets the bend at an angle.
The wall-layer method must refuse this shape.
The eighth_turn_elbow.step and return_elbow.step fixtures use 45- and 180-degree
bends. Their analytical volumes are 1.2 (4 + 3 pi / 4) and 1.2 (4 + 3 pi).

## Bore and fillet sizing

Run `paacs-occt-corpus --sizing-brackets DIR` to generate `sizing_bracket.step`
and `rotated_sizing_bracket.step`. Each is a 1 mm extrusion of an L-shaped
section with a 0.60 mm concave root fillet and a 0.65 mm radius through-bore.
The generator checks the analytic material volume after STEP reimport.
The [feature sizing benchmark](../../../../benchmarks/qualify_feature_sizing.py)
compares two local profiles with global coarse and fine meshes in each placement.

## Partial contact

Run `paacs-occt-corpus --contact-pad PATH.step` to generate `contact_pad.step`.
A 2 × 1 × 1 mm pad sits on the central portion of a 6 × 4 × 1 mm plate.
The two solids have 26 mm³ of material and a 2 mm² mating patch.
At a 0.7 mm target the conforming mapped Hex8 mesh shares six interface
quads and keeps the remaining 22 mm² of the plate face on the exterior.
The partial-face regression measures the archived cells directly, then
moves the pad STEP occurrence above and below the plate to test gaps and
overlaps. Run `python -m unittest discover -s python/tests -p test_partial_face_hex.py`.

`paacs-occt-corpus --flush-pads DIR` writes `flush_edge_pad.step` and
`flush_corner_pad.step`. The first places the pad at x=0, y=1 mm on the
plate. The second places its lower corner at x=4, y=3 mm, so its upper
corner reaches both plate edges. The regressions reimport both STEP files
and displaced copies with 0.01 mm and 0.00000001 mm gaps and overlaps.

`paacs-occt-corpus --overhang-pads DIR` writes two original assemblies
with the same plate and pad dimensions. Both pads start at x=5 mm on the
plate's z=1 mm face and extend 1 mm past its x=6 mm edge.

| STEP fixture | Pad y range (mm) | Contact (mm²) | Exposed plate top (mm²) | Exposed pad underside (mm²) |
|---|---|---:|---:|---:|
| `overhang_edge_pad.step` | 1 to 2 | 1 | 23 | 1 |
| `overhang_corner_pad.step` | 3.5 to 4.5 | 0.5 | 23.5 | 1.5 |

## Multi-body rectangular contact

`paacs-occt-corpus --multi-pads DIR` writes two STEP assemblies, each with
three original solids. Both start with an 8 × 5 × 1 mm plate.

| STEP fixture | First contact | Second contact | Pair with zero shared nodes |
|---|---|---|---|
| `two_unequal_pads.step` | Plate and 2 × 1.5 mm pad, 3 mm² | Plate and 3 × 2 mm pad, 6 mm² | The two pads, separated by 1 mm |
| `three_body_stack.step` | Plate and 4 × 3 mm middle block, 12 mm² | Middle block and 2 × 1.5 mm cap, 3 mm² | The plate and cap, separated by 1 mm |

The partial-face regression measures both interfaces from saved Hex8 node IDs,
including each contact perimeter. It also moves the last STEP occurrence to
test a gap and a penetration while the other contact stays in place.

`paacs-occt-corpus --rotated-multi-pads DIR` writes
`rotated_two_unequal_pads.step` and `rotated_three_body_stack.step`.
It rotates the same solids by 0.61 radians about the line through
(2, −3, 5) mm in the direction (1, 2, −3). The rotation is baked into the
STEP boundary geometry. At target sizes of 0.5, 0.7 and 10 mm the Python
regression compares the saved meshes after undoing this rotation. It checks
the position of every node, each Hex8 cell and shared face, per-pair contact
areas, and the minimum, mean, median and percentiles of element quality.
Run `python -m unittest discover -s python/tests -p test_rotated_hex_assemblies.py`.

## Independently rotated pad

`paacs-occt-corpus --turned-pads DIR` writes a 6 × 4 × 1 mm plate and a
2 × 1 × 1 mm pad with its long edge along (4/5, 3/5, 0). Both fixtures
place the pad on the z=1 mm face with a base corner at y=1 mm.

| STEP fixture | Base corner x (mm) | Contact (mm²) | Exposed plate top (mm²) | Exposed pad underside (mm²) |
|---|---:|---:|---:|---:|
| `turned_supported_pad.step` | 2 | 2 | 22 | 0 |
| `turned_overhanging_pad.step` | 4.8 | 11/6 | 133/6 | 1/6 |

In the second fixture a corner extends 0.4 mm beyond x=6 mm. The exposed
triangle has perpendicular legs of 0.4/(4/5) and 0.4/(3/5) mm, leaving a
five-sided contact. Run
`python -m unittest discover -s python/tests -p test_turned_pad_hex.py`
to check the saved mesh against these areas and verify which nodes are shared.

## Two independently rotated pads

`paacs-occt-corpus --two-turned-pads PATH` writes `two_turned_pads.step`.
The plate spans [0, 8] × [0, 5] mm. Each pad starts at z=1 mm and extends
1 mm above the plate. Their opposite rotation angles are ±atan(3/4).

| Pad footprint (mm) | Base corner (x, y) in mm | Long-edge direction | Contact (mm²) | Exposed underside (mm²) |
|---|---|---|---:|---:|
| 2 × 1.5 | (1, 2) | (4/5, −3/5) | 3 | 0 |
| 2 × 1 | (6.8, 1) | (4/5, 3/5) | 11/6 | 1/6 |

The pads occupy disjoint x ranges, [1, 3.5] and [6.2, 8.4] mm. The plate
has 211/6 mm² of exposed top face. The turned-pad regression checks both
contact areas, perimeter nodes, exterior face tags, and separation between
the pads from the saved Hex8 connectivity. A second STEP placement rotates
only the supported pad about its base corner to −atan(5/12), preserving both
contact areas with different angle magnitudes. The regression also moves each
pad in turn to test gaps and penetrations and moves the second pad sideways to
test a collision between the pads.

## Hollow circular elbows

`paacs-occt-corpus --hollow-return-elbows DIR` writes three circular
180° pipe walls. The reference has a 3 mm centerline radius and a
0.6 mm bore inside a 1 mm outer radius. Its two annular caps lie in
the same plane at centers (3, 0, 0) and (−3, 0, 0) mm. Each cap has
area 0.64π mm² and the wall has volume 1.92π² mm³.

| File | Geometry |
|---|---|
| `hollow_return_elbow.step` | Reference pipe wall in the positive-y half-plane |
| `oblique_hollow_return_elbow.step` | Same bend about the axis through (4, −3, 8) in direction (48, −36, 25), starting along the radial direction (3, 4, 0) |
| `eccentric_hollow_return_elbow.step` | Bore follows a 3.2 mm centerline radius, giving a variable wall thickness and an unsupported sweep |

The existing `curved-reference/elbow_hollow.step` supplies the 90° case,
with 2 mm centerline radius and 0.9 and 1 mm cross-section radii. Run
`python -m unittest discover -s python/tests -p test_hollow_elbow_hex.py`
to check Hex8 wall volumes, the open bore, four original CAD boundary
tags, cap areas and exported mesh readback.
