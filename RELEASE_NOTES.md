# PAACS Mesh 1.2.5 local candidate

The wall-layer method accepts a constant-width rectangular elbow with two straight leads tangent to concentric circular side walls. Select the three CAD faces along one side or the six faces covering both sides. The mesh retains the original face groups, uses shared nodes across the seams, and joins the Prism6 stacks to a Tet4 core.

The method checks the curve tessellation against the requested chord error and the completed volume against the source CAD. Changing the first height, growth, layer count or fit-to-gap option uses the same controls as a planar duct. A partial wall chain or an unsupported corner returns a refusal.

The project-authored [STEP examples](tests/fixtures/cad/engineering/README.md) exercise 45-, 90- and 180-degree turns, an obliquely rotated quarter-turn, and a non-tangent lead that must be refused. See the [CAD mesh choices](docs/CAD_MESH_SELECTION.md) for the supported input topology and settings. Publication requires fresh qualification on the [release matrix](docs/PYPI_RELEASE.md).
