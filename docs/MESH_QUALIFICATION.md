# Qualify meshes with PAACS

PAACS can reopen its native archive, check the volume mesh from its stored
coordinates and connectivity, and check that an exchange file represents
the same mesh. These operations run locally with the C++ CLI or Python package.

```sh
paacs-mesh audit part.paacsmesh --require-boundary
paacs-mesh verify-export part.paacsmesh part.vtk
paacs-mesh verify-export part.paacsmesh part.msh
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
- **Export readback.** Check the PAACS legacy VTK ASCII or MSH 4.1 ASCII
  records against the saved reference, including finite node coordinates,
  element types and node order, counts, and CAD classifications. A mismatch
  identifies the field and, when available, the zero-based reference record.
  The MSH report counts classifications that use the writer's defaults.

The audit reports numerical uncertainty as uncertified and returns a failing
status if any cell is uncertified. It checks local mesh validity. The native
CAD meshing report covers source-model fidelity and material checks, and
solver qualification covers accuracy for a particular analysis.
