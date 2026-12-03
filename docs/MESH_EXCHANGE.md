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
rechecks every member against the manifest and compares VTK and MSH
exports with the native archive. For MDPA and VOL it verifies file checksums.
The recipient's reader provides the independent format and element check.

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

Kratos and Netgen can be installed separately for interoperability validation.
The PAACS writers are implemented under the project's MPL 2.0 license.
