# PAACS Mesh 1.2.2

The STEP CLI and Python API can request an output dimension, cell family,
meshing method and element order. Volume Tet4 remains the default. Each
explicit method has documented geometry requirements.
[STEP mesh choices](docs/CAD_MESH_SELECTION.md)

- Native Tet10 elevation provides straight-sided and CAD-curved geometry.
  It preserves shared midside nodes and certifies the Jacobian throughout
  each element before publication.
- Selected circular CAD walls can use Prism6 layers and a conforming Tet4 core.
  Reports give the achieved layer schedule for each patch. Uniform annular
  gaps can use an opt-in reduction in the number of complete layers.
- Verified mapped blocks and straight annular sweeps accept source and target
  face tags, division counts and grading. Hex27 elevation adds shared edge
  and face nodes and a volume node per cell. Verified annuli also offer curved
  quadratic geometry.
- Tagged curve, surface and volume outputs can be written as VTK, MSH 4.1 or a
  native archive. Native archive format v1 now includes cell codes for Quad9
  and Hex27. Archives using those codes require a compatible reader.
- The native qualification commands recheck local volume topology and
  whole-element Jacobians from a saved archive. They also compare PAACS VTK
  and MSH exports against that archive. External solver import and solution
  accuracy require separate qualification. [Mesh qualification](docs/MESH_QUALIFICATION.md)

## Compatibility and release checks

The source, SDK, CLI and Python distribution use version `1.2.2`. Rebuild
downstream C++ applications with matching headers, libraries and toolchain.
The optional OCCT adapter provides STEP support and the C bridge uses ABI v1.

The Python release targets regular 64-bit CPython 3.12–3.15 on Windows
x64/ARM64, Linux x64/ARM64 with glibc 2.28 or newer, and macOS ARM64 with a
minimum of macOS 15. PyPI publication requires fresh qualification of the
tagged source, including 20 wheels and 28 independent installations. The
matching GitHub release carries the qualification and publication receipts.
[Python compatibility](docs/PYTHON_COMPATIBILITY.md) · [Publication gates](docs/PYPI_RELEASE.md)

Native STEP meshing remains a preview with documented limits on geometry
coverage. The staged Python pipeline introduced in 1.2.1 continues to
support uniform sizing and native conforming Tet4 construction on one original
solid. [Native CAD guide](docs/NATIVE_CAD.md) · [Pipeline guide](docs/PIPELINE.md)

[1.2.1 release notes](https://github.com/PAACS-Software/paacs-mesh/blob/v1.2.1/RELEASE_NOTES.md)
· [Changelog](CHANGELOG.md)
