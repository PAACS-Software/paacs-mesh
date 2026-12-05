# PAACS Mesh
# Project author: Paul LeDewhurst
# Copyright PAACS Software Ltd.
# SPDX-License-Identifier: MPL-2.0

"""Check PAACS VOL exports with the independently installed Netgen 6.2.2604 wheel."""

import argparse
from collections import defaultdict
from importlib.metadata import version
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from netgen.meshing import Mesh

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.mesh_visual_data import CORNERS, FACES, NAMES, TET_EDGES, read_archive


# Netgen reference coordinates and edge positions, ordered as the reader's
# shape functions. These indices refer to PAACS native archive connectivity.
NETGEN_ORDER = {
    "Tet4": (1, 2, 3, 0),
    "Tet10": (1, 2, 3, 0, 5, 8, 4, 9, 6, 7),
    "Tri6": (0, 1, 2, 4, 5, 3),
    "Prism6": (1, 2, 0, 4, 5, 3),
}
CASES = (
    ("tet4", "cad/cylinder.step", .7, ("--family", "tet"), {"Tet4"}),
    ("tet10", "cad/cylinder.step", .7,
     ("--family", "tet", "--order", "2", "--geometry", "curved"), {"Tet10"}),
    ("layers", "cad/cylinder.step", .7,
     ("--family", "mixed", "--method", "wall-layers", "--wall-face", "1",
      "--first-layer-height", ".03", "--layer-count", "2", "--layer-growth", "1.2"),
     {"Tet4", "Prism6"}),
    ("hex8", "cad/box.step", .7, ("--family", "hex", "--method", "mapped"), {"Hex8"}),
    ("planar_layers", "cad/engineering/rectangular_duct.step", .65,
     ("--family", "mixed", "--method", "wall-layers", "--wall-face", "5", "--wall-face", "6",
      "--first-layer-height", ".04", "--layer-count", "3", "--layer-growth", "1.2"), {"Tet4", "Prism6"}),
    ("narrowing_layers", "cad/engineering/narrowing_passage.step", .65,
     ("--family", "mixed", "--method", "wall-layers", "--wall-face", "1", "--wall-face", "3",
      "--first-layer-height", ".04", "--layer-count", "3", "--layer-growth", "1.2"), {"Tet4", "Prism6"}),
    ("l_sweep", "cad/engineering/l_section.step", .65,
     ("--family", "hex", "--method", "swept", "--source-face", "7", "--target-face", "8"), {"Hex8"}),
    ("blind_pocket", "cad/engineering/blind_pocket.step", .65, ("--family", "tet"), {"Tet4"}),
    ("branch_junction", "cad/engineering/branch_junction.step", .65, ("--family", "tet"), {"Tet4"}),
    ("rotated_duct", "cad/engineering/rotated_narrowing_duct.step", .65,
     ("--family", "mixed", "--method", "wall-layers", "--wall-face", "1", "--wall-face", "3",
      "--first-layer-height", ".04", "--layer-count", "3", "--layer-growth", "1.2"), {"Tet4", "Prism6"}),
    ("tight_passage", "cad/engineering/tight_passage.step", .65,
     ("--family", "mixed", "--method", "wall-layers", "--wall-face", "5", "--wall-face", "6",
      "--first-layer-height", ".04", "--layer-count", "3", "--layer-growth", "1.2", "--fit-layers-to-gap"),
     {"Tet4", "Prism6"}),
    ("reserved_core", "cad/engineering/tight_passage.step", .65,
     ("--method", "wall-layers", "--wall-face", "5", "--wall-face", "6",
      "--first-layer-height", ".04", "--layer-count", "3", "--layer-growth", "1.2",
      "--fit-layers-to-gap", "--minimum-core-thickness", ".05"), {"Tet4", "Prism6"}),
    ("feature_bracket", "cad/engineering/rotated_sizing_bracket.step", .9,
     ("--resource-policy", "normal", "--face-size-distance", "9", ".17", ".1", "1.1",
      "--face-size-growth", "10", ".17", ".1", "1.55"), {"Tet4"}),
    ("thin_beam", "cad/engineering/thin_l_beam.step", .65,
     ("--family", "hex", "--method", "swept", "--source-face", "7", "--target-face", "8"), {"Hex8"}),
    ("elbow_both", "cad/engineering/rectangular_elbow.step", .65,
     ("--family", "mixed", "--method", "wall-layers", "--wall-face", "1", "--wall-face", "2",
      "--wall-face", "3", "--wall-face", "5", "--wall-face", "6", "--wall-face", "7",
      "--first-layer-height", ".04", "--layer-count", "3", "--layer-growth", "1.2"), {"Tet4", "Prism6"}),
    ("elbow_rotated", "cad/engineering/rotated_rectangular_elbow.step", .65,
     ("--family", "mixed", "--method", "wall-layers", "--wall-face", "7", "--wall-face", "6",
      "--wall-face", "5", "--first-layer-height", ".04", "--layer-count", "3", "--layer-growth", "1.2"),
     {"Tet4", "Prism6"}),
    ("pyramids", "curved-reference/cone.step", .7,
     ("--family", "mixed", "--method", "hex-dominant"), {"Hex8", "Pyramid5"}),
)


def run_export(cli, step, size, output, arguments, file_format):
    process = subprocess.run(
        [str(cli), str(step), str(size), str(output), "--native-cad", *arguments,
         "--output-format", file_format], capture_output=True, text=True, timeout=90)
    if process.returncode:
        raise RuntimeError(f"{output.name} failed ({process.returncode})\n"
                           f"{process.stdout}\n{process.stderr}")


def dense_ids(cells):
    return {tag: n for n, tag in enumerate(sorted({cell.tag for cell in cells}), 1)}


def check_nodes(native, loaded):
    kind = NAMES[native.kind]
    slots = NETGEN_ORDER.get(kind, range(len(native.ids)))
    assert tuple(point.nr - 1 for point in loaded.points) == tuple(native.ids[i] for i in slots), kind


def face_owners(volumes):
    owners = defaultdict(list)
    for cell in volumes:
        for slots in FACES[cell.kind]:
            oriented = tuple(cell.ids[i] for i in slots)
            owners[tuple(sorted(oriented))].append((cell.tag, oriented))
    return owners


def same_winding(first, second):
    for offset in range(len(second)):
        if first == second[offset:] + second[:offset]:
            return True
    return False


def quad_weights(x, y):
    return np.column_stack(((1 - x) * (1 - y), x * (1 - y), x * y, (1 - x) * y))


def native_shape(kind, samples):
    x, y, z = samples.T
    if kind in ("Tet4", "Tet10"):
        barycentric = np.column_stack((1 - x - y - z, samples))
        if kind == "Tet4":
            return barycentric
        return np.column_stack((barycentric * (2 * barycentric - 1),
                                *(4 * barycentric[:, a] * barycentric[:, b] for a, b in TET_EDGES)))
    if kind == "Pyramid5":
        return np.column_stack(((1 - z[:, None]) * quad_weights(x / (1 - z), y / (1 - z)), z))
    section = np.column_stack((1 - x - y, x, y)) if kind == "Prism6" else quad_weights(x, y)
    return np.column_stack(((1 - z[:, None]) * section, z[:, None] * section))


def check_volume_mapping(loaded, native, volumes):
    samples = np.asarray(((.19, .17, .11), (.29, .13, .23), (.11, .37, .19)))
    actual = np.empty((len(volumes), len(samples), 3), dtype=np.float64)
    loaded.CalcElementMapping(samples, actual)
    by_kind = defaultdict(list)
    for i, cell in enumerate(volumes):
        by_kind[NAMES[cell.kind]].append(i)
    for kind, ids in by_kind.items():
        points = native.points[np.asarray([volumes[i].ids for i in ids])]
        if kind == "Tet10":
            starts, ends = np.asarray(TET_EDGES).T
            assert np.max(np.abs(points[:, 4:] - .5 * (points[:, starts] + points[:, ends]))) > 1e-8
        expected = np.einsum("sn,cnv->csv", native_shape(kind, samples), points)
        np.testing.assert_allclose(actual[ids], expected, rtol=0, atol=5e-12, err_msg=kind)


def compare(archive_path, vol_path, expected_kinds):
    native = read_archive(archive_path)
    loaded = Mesh(dim=3)
    loaded.Load(str(vol_path))
    assert loaded.dim == 3
    np.testing.assert_array_equal(loaded.Coordinates().view(np.uint64), native.points.view(np.uint64))

    volumes = [cell for cell in native.cells if cell.dim == 3]
    surfaces = [cell for cell in native.cells if cell.dim == 2]
    assert {NAMES[cell.kind] for cell in volumes} == expected_kinds
    body_ids = dense_ids(volumes)
    face_ids = dense_ids(surfaces)
    assert loaded.GetNDomains() == len(body_ids)
    for tag, dense in body_ids.items():
        assert loaded.GetMaterial(dense) == f"CAD_BODY_{tag}"
    for tag, dense in face_ids.items():
        assert loaded.GetBCName(dense - 1) == f"CAD_FACE_{tag}"

    for reference, volume in zip(volumes, loaded.Elements3D(), strict=True):
        assert volume.index == body_ids[reference.tag]
        check_nodes(reference, volume)

    owners = face_owners(volumes)
    descriptors = set()
    for reference, surface in zip(surfaces, loaded.Elements2D(), strict=True):
        check_nodes(reference, surface)
        face = loaded.FaceDescriptor(surface.index)
        dense = face_ids[reference.tag]
        assert face.bc == dense and face.surfnr == dense - 1 and face.bcname == f"CAD_FACE_{reference.tag}"
        corners = reference.ids[:CORNERS[reference.kind]]
        attached = owners[tuple(sorted(corners))]
        assert len(attached) in (1, 2)
        inside, = (tag for tag, oriented in attached if same_winding(corners, oriented))
        outside = [tag for tag, oriented in attached if not same_winding(corners, oriented)]
        assert face.domin == body_ids[inside]
        assert face.domout == (body_ids[outside[0]] if outside else 0)
        descriptors.add((face.bc, face.domin, face.domout))
    assert loaded.GetNFaceDescriptors() == len(descriptors)

    check_volume_mapping(loaded, native, volumes)
    return len(volumes), len(surfaces)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cli", type=Path, required=True)
    parser.add_argument("--fixtures", type=Path, default=ROOT / "tests/fixtures")
    options = parser.parse_args()
    reader_version = version("netgen-mesher")
    if reader_version != "6.2.2604":
        raise RuntimeError(f"expected netgen-mesher 6.2.2604, found {reader_version}")
    with tempfile.TemporaryDirectory(prefix="paacs-netgen-vol-") as directory:
        for name, fixture, size, arguments, kinds in CASES:
            archive = Path(directory) / (name + ".paacsmesh")
            vol = Path(directory) / (name + ".vol")
            step = options.fixtures.resolve() / fixture
            run_export(options.cli.resolve(), step, size, archive, arguments, "archive")
            run_export(options.cli.resolve(), step, size, vol, arguments, "vol")
            volumes, surfaces = compare(archive, vol, kinds)
            print(f"{name}: {volumes} volume cells and {surfaces} surface cells verified")


if __name__ == "__main__":
    main()
