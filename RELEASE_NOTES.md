# PAACS Mesh 1.2.4 local candidate

The STEP mesher now handles rectilinear pocket and junction solids, straight polygonal sweeps with Hex8 and Hex27, and selected planar duct walls with Prism6 layers sharing a conforming Tet4 core. The wall-layer report gives achieved first height, growth, total depth and the limiting CAD face pair. Optional gap fitting preserves the first height and removes whole layers when needed.

MDPA and supported VOL exports can be checked against a PAACS archive. The checks compare connectivity, type and CAD membership. External reader probes exercise the exchange files in separate installations.

Eight project-authored STEP solids exercise these routes, including a rotated taper, a thin L-beam and a 0.18 mm passage. Reproduce the tests and measurements with the [engineering fixtures](tests/fixtures/cad/engineering/README.md) and the [mesh qualification guide](docs/MESH_QUALIFICATION.md).

Publication requires the repository's [release qualification matrix](docs/PYPI_RELEASE.md).
