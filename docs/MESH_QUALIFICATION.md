# Qualify meshes with PAACS

PAACS can reopen its native archive, check the volume mesh from its stored
coordinates and connectivity, and check that an exchange file represents
the same mesh. These operations run locally with the C++ CLI or Python package.

```sh
paacs-mesh audit part.paacsmesh --require-boundary
paacs-mesh verify-export part.paacsmesh part.vtk
paacs-mesh verify-export part.paacsmesh part.msh
paacs-mesh verify-export part.paacsmesh part.mdpa
paacs-mesh verify-export part.paacsmesh part.vol
```

```python
import paacs_mesh as pm

mesh = pm.read_step("part.step").mesh(.5, family="tet", order=2)
mesh.write("part.paacsmesh")
mesh.write("part.msh")
audit = pm.audit_archive("part.paacsmesh", require_boundary=True)
export = pm.verify_export("part.paacsmesh", "part.msh")
if not audit["valid"] or not export["verified"]:
    raise RuntimeError((audit, export))
```

An in-memory mesh also exposes `mesh.audit()` and
`mesh.verify_export(path)`. The file-based commands give the same checks
after closing the generation process. Use `--volume-only` or
`volume_only=True` to check an export written with the VTK volume filter.
The verifier also compares standalone curve and surface exports to their
native archives.

## What the checks cover

- **Volume audit.** Check connectivity, finite coordinates, classification,
  face incidence and internal winding. Check the full element Jacobian for
  Tet4, Tet10, Prism6, Pyramid5, Hex8 and Hex27. Quadratic audits compare
  shared midside and face-centre IDs throughout the mesh. The collapsed
  Pyramid5 map is checked over the reference interior. A linear mixed mesh
  can contain several linear volume families.
- **Boundary coverage.** If the archive has explicit boundary faces, PAACS
  checks them against the complete exterior. Use `--require-boundary` to
  require these records in a volume-only archive. The audit also reports the
  count of internal and exterior faces.
- **Export readback.** Check the PAACS legacy VTK ASCII, MSH 4.1 ASCII, MDPA or VOL
  records against the saved reference, including finite node coordinates,
  element types and node order, counts, and CAD classifications. A mismatch
  identifies the field and, when available, the zero-based reference record.
  The MSH report counts classifications that use the writer's defaults.

The audit reports numerical uncertainty as uncertified and returns a failing
status if any cell is uncertified. It checks local mesh validity. The native
CAD meshing report covers source-model fidelity and material checks, and
solver qualification covers accuracy for a particular analysis.

## Engineering STEP measurements

The local 1.2.4 Windows x64 CPython 3.12 wheel was installed without a separate
CAD SDK on its loader path. Eight original STEP solids and ten geometry/element
combinations were meshed at 0.90, 0.65 and 0.45 mm. Each of the 30 boundary
audits passed and every source face was represented. Maximum relative volume
error against the analytic solids was below 2e-14.

At a target size of 0.65 mm, the following figures came from separate fresh
processes on one Windows machine. Mesh time excludes STEP import and the final
archive audit. Peak working set includes the interpreter and CAD runtime.
The quality column is the worst native subtetrahedron mean ratio, with larger
values indicating better shape. Hex27 quality here refers to its linear Hex8
parent. The audit separately certifies each quadratic element.

| Geometry and elements | Volume cells | Minimum quality | Mesh time (s) | Peak working set (MiB) |
|---|---:|---:|---:|---:|
| Branch junction, Tet4 | 541 | 0.179 | 0.857 | 39.9 |
| Blind pocket, Tet4 | 1197 | 0.264 | 1.205 | 41.7 |
| Rectangular duct, Prism6/Tet4 | 672 | 0.186 | 0.103 | 36.4 |
| Narrowing passage, Prism6/Tet4 | 672 | 0.184 | 0.093 | 36.3 |
| Rotated taper, Prism6/Tet4 | 672 | 0.184 | 0.092 | 36.5 |
| Tight passage, Prism6/Tet4 | 140 | 0.039 | 0.035 | 36.2 |
| L-section, Hex8 | 357 | 0.363 | 0.028 | 37.4 |
| L-section, Hex27 | 357 | 0.363 | 0.052 | 37.8 |
| Thin beam, Hex8 | 1260 | 0.232 | 0.119 | 37.7 |
| Thin beam, Hex27 | 1260 | 0.232 | 0.133 | 39.5 |

The two fitted layers on each wall of the 0.18 mm passage consume 0.176 mm.
The remaining 0.004 mm Tet4 core explains its lower shape score. Fitting
ensures positive clearance. Choose layer depth and a minimum quality threshold
appropriate to the analysis.

Reproduce the runs with the [engineering fixtures and benchmark](../tests/fixtures/cad/engineering/README.md).

### Rectangular elbow

The 1.2.5 installed-wheel benchmark adds six meshes of the same 90-degree bend.
It requests at most 0.2% relative volume error at target sizes of 0.90, 0.65
and 0.45 mm. All six completed with 0.069% volume error against the analytic
solid. At 0.65 mm the two-wall mesh contains 624 Prism6 and 624 Tet4, with
minimum shape score 0.143. The rotated single-wall case contains 312 Prism6
and 624 Tet4, with minimum score 0.164. Mesh generation took 0.20 s and
0.16 s respectively on the local Windows x64 consumer. Peak working set was
about 37 MiB in both processes.

The independent MDPA and VOL readers also checked meshes at 0.65 mm with
the default volume tolerance. For the two selected walls this gives 504 Prism6
and 504 Tet4. The STEP regression tests compare shared node triples at every
layer/core interface and common node IDs across the four cylindrical-wall seams.

## Local face sizing and prism core clearance

Run `python benchmarks/qualify_feature_sizing.py --output feature-sizing.json`
with the candidate wheel installed. It imports the project-authored STEP
bracket and its obliquely rotated copy, audits the finished Tet4 meshes,
checks all CAD boundary groups and body tags, and measures unique triangle
edge lengths on each named feature from the written archive.

Both profiles use a 0.17 mm target on the 0.65 mm radius bore and 0.60 mm
radius root fillet, with a 0.10 mm fine band. The global target is 0.90 mm.
The growth run uses 1.55, and the distance run transitions over 1.10 mm.

| Rotated bracket | Tet4 | Bore median edge (mm) | Fillet median edge (mm) | Far end median edge (mm) |
|---|---:|---:|---:|---:|
| Uniform 0.90 mm | 1,111 | 0.239 | 0.200 | 0.538 |
| Growth 1.55 | 5,797 | 0.166 | 0.160 | 0.538 |
| Distance 1.10 mm | 4,789 | 0.166 | 0.160 | 0.538 |
| Uniform 0.17 mm | 19,985 | 0.166 | 0.160 | 0.166 |

The corresponding Tet4 counts on the original placement were 1,164, 5,778,
4,702 and 20,184. Both locally refined meshes in each placement were within
0.12% of the analytical CAD volume. These counts and medians describe this
fixture and these parameters.

For the 0.18 mm passage, a three-layer request with 0.04 mm first height and
1.2 growth leaves 0.004 mm between the fitted two-layer stacks. Requesting
a minimum core thickness of 0.05 mm keeps one full layer per side and leaves
0.10 mm. Requesting 0.100001 mm refuses the mesh. The same checks cover a
rotated constant-section elbow and a concentric thin-walled tube.
