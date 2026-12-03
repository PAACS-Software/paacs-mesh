# PAACS Mesh 1.2.3

Version 1.2.3 adds mesh exchange for CAD-backed models.
[Mesh exchange guide](docs/MESH_EXCHANGE.md)

- Kratos MDPA writes typed connectivity, including Hex27 in Kratos order,
  and named CAD submodel parts. Clients can supply registered element and
  condition types for the receiving application.
- Netgen VOL writes the supported volume and boundary families with named
  domains and face groups. The writer refuses unsupported orders and
  interfaces before publishing.
- Exchange bundles include the exact source STEP file, native archive,
  chosen exchange file, units, provenance, CAD-to-export group mapping,
  and per-file checksums.
- Gmsh MSH 4.1 writes named physical groups and checks them during native
  readback. Readback also supports earlier PAACS MSH files.
- Python inspection VTK supports Quad9 and Hex27 and uses the mesh's actual
  connectivity count to admit archive snapshots.

## Compatibility and release checks

The source, SDK, CLI and Python distribution use version `1.2.3`. Rebuild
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

[1.2.2 release notes](https://github.com/PAACS-Software/paacs-mesh/blob/v1.2.2/RELEASE_NOTES.md)
· [Changelog](CHANGELOG.md)
