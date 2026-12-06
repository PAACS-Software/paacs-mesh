# CAD mesh exchange

PAACS STEP meshes use millimetres. An exchange bundle holds the exact STEP
input, the native mesh archive, the selected exchange file and a versioned
manifest with size and SHA-256 receipts. It also records the CAD kernel and
tag scheme, the mesh coordinates' units, and the file's mapping of CAD tags
to exported groups. Original CAD labels and user-defined face groups are
recorded in the manifest when available. The source hash and import provenance
scope the numeric CAD tags.

## Write and verify a bundle

```sh
paacs-mesh part.step handoff --size 0.5 --bundle-format mdpa
paacs-mesh verify-bundle handoff --json
```

The output directory must be new. PAACS writes and verifies the staged files
before publishing the directory. A failed export leaves the destination
available for another attempt.

```python
import paacs_mesh as pm

model = pm.read_step("part.step")
mesh = model.mesh(0.5, family="tet")
pm.publish_exchange(model, mesh, "handoff", format="mdpa")
receipt = pm.verify_exchange_bundle("handoff")
```

Select `mdpa`, `vol`, `msh`, or `vtk` for the exchange file. The reader
rechecks each file checksum and reads the PAACS-emitted records in all four
formats against the native archive. MDPA checks coordinates, ordered
connectivity, properties and submodel-part membership. Registered type overrides
are checked for compatible names and node counts. Registration in a downstream
application is tested separately. VOL also checks dense domain and boundary
names, face descriptors and the oriented inside/outside domain pair.
New MDPA bundles record the requested element and condition names and check
them on readback. For a standalone MDPA or an older bundle the archive records
connectivity and CAD classes. Supply the expected profile to
`mesh.verify_export(path, element_types=..., condition_types=...)` to check
the solver type names, or pass `element_types={}` for the defaults.
Use the verify-export command for a standalone comparison. A failure identifies
the field and, when applicable, the reference record.

## Kratos MDPA

The writer emits standard Kratos geometry-bearing element and condition names,
with one-based node IDs and named submodel parts. CAD body groups contain volume
cells and their matched explicit surfaces. CAD face and edge groups contain the
corresponding conditions. It supports Tet4, Tet10, Prism6, Pyramid5, Hex8 and
Hex27 with the supported PAACS lower-dimensional cells, including Quad9.
Hex27 uses the Kratos connectivity convention.

```python
mesh.write("part.mdpa")
mesh.write_mdpa("structural-part.mdpa", element_types={"tet4": "SmallDisplacementElement3D4N"})
```

Use `element_types` and `condition_types` for names registered by the receiving
Kratos application for the same connectivity. PAACS Solis chooses the
formulation and supplies physical materials, loads, unit conversion, and
solver settings. Load the emitted file in a separate Kratos installation with
the applicable application registered. The C++ writer is
`paacs::io::writeMdpaFile` in `paacs/io/MdpaWriter.hpp`.

## Netgen VOL

The Netgen adapter targets 3D volume exchange for Tet4, Tet10, Prism6, Pyramid5,
and Hex8 with explicitly meshed Tri3, Tri6, or Quad4 boundaries. It preserves
named body and face IDs using dense Netgen domain and boundary IDs. Both owner
domains are recorded on explicitly classified internal interfaces.
Unsupported volume orders, boundary families, and interface incidence are
refused before publication. Keep Hex27 and Quad9 in MDPA, MSH, VTK, or the
native archive. Use a bundle to carry the STEP geometry and reported units.
The C++ writer is `paacs::io::writeVolFile` in `paacs/io/VolWriter.hpp`.

## Gmsh MSH and native CLI

PAACS MSH 4.1 exports include named physical groups for positive CAD tags.
Their dimension and tag identify the group, and their name follows the
`CAD_BODY_1` or `CAD_FACE_1` convention. Use the manifest for original labels.
PAACS readback also supports earlier ungrouped PAACS MSH 4.1 exports.

```sh
paacs-cad-mesh part.step 0.5 part.mdpa --native-cad --output-format mdpa
paacs-cad-mesh part.step 0.5 part.vol --native-cad --output-format vol
```

The optional reader tests run in separate Kratos and Netgen Python environments.
Each test drives the native CAD CLI and opens its output with the receiving library.

```sh
python tests/kratos_engineering_mdpa.py --cli /path/to/paacs-cad-mesh
python tests/netgen_vol_acceptance.py --cli /path/to/paacs-cad-mesh
```

The Kratos test checks imported cell families, sampled Jacobians, material
volumes, and boundary condition membership. The Netgen test compares ordered
connectivity, CAD names, interface domains, and mapped points against the archive.
The PAACS writers are implemented under the project's MPL 2.0 license.
