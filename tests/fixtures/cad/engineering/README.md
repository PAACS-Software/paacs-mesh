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
