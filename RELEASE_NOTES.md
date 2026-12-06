# PAACS Mesh 1.2.6

## Conforming Hex8 contact meshes

Rectangular STEP solids can share a whole face or a partial contact patch.
Supported layouts include overhanging pads, pads flush with an edge or corner,
stacks with corresponding parallel edges, and two laterally separated pads
turned independently on one plate face. In Python, select `family="hex"`,
`method="mapped"` and `assembly="conforming"`. The interface rows identify the body and
face tags, patch area, shared quads and distinct shared nodes.
The same interface areas and node counts can be checked in the saved archive.
Gaps that disconnect an intended contact and material overlaps are refused.
At a 0.7 mm target size, smoothing raised the minimum Hex8 quality scores on
the two independently turned pad fixtures from 0.0882 and 0.0448 to 0.1557
and 0.1583. Their contact areas remain 3 and 11/6 mm².

## Hollow circular elbows

Imported quarter-turn and half-turn pipe walls can be meshed with linear Hex8
cells. Select `family="hex"` on a single hollow circular elbow solid. The
surface mesh retains the bore, outer wall, and both annular STEP face tags.
The geometry checks distinguish the two coplanar ends of a 180° return bend.

## Sizing and wall layers

Selected-face refinement supports a growth ratio, a fixed transition distance and an optional constant-size band. The requested field is capped at the global mesh size. Both the native and Python CLIs accept profiles, and Python exposes the target at a specified distance.

Wall layers accept a minimum core thickness in millimetres. The mesher reports the achieved clearance and preserves the requested first layer height when fitting whole layers. See the [CAD controls and examples](docs/CAD_MESH_SELECTION.md#feature-refinement).

## Changes in 1.2.5

The wall-layer method accepts a constant-width rectangular elbow with two straight leads tangent to concentric circular side walls. Select the three CAD faces along one side or the six faces covering both sides. The mesh retains the original face groups, uses shared nodes across the seams, and joins the Prism6 stacks to a Tet4 core.

The method checks the curve tessellation against the requested chord error and the completed volume against the source CAD. Changing the first height, growth, layer count or fit-to-gap option uses the same controls as a planar duct. A partial wall chain or an unsupported corner returns a refusal.

The project-authored [STEP examples](tests/fixtures/cad/engineering/README.md) exercise 45-, 90- and 180-degree turns, an obliquely rotated quarter-turn, and a non-tangent lead that must be refused. See the [CAD mesh choices](docs/CAD_MESH_SELECTION.md) for the supported input topology and settings. Publication requires fresh qualification on the [release matrix](docs/PYPI_RELEASE.md).
