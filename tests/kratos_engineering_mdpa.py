# PAACS Mesh
# SPDX-License-Identifier: MPL-2.0
"""Import the engineering STEP meshes with a separately installed Kratos reader."""

import argparse
from collections import Counter
from importlib.metadata import version
import math
from pathlib import Path
import subprocess
import tempfile

import KratosMultiphysics as KM


def layer_options(first, second):
    return ("--family", "mixed", "--method", "wall-layers", "--wall-face", first,
            "--wall-face", second, "--first-layer-height", ".04", "--layer-count", "3",
            "--layer-growth", "1.2")


def sweep_options(order):
    return ("--family", "hex", "--method", "swept", "--source-face", "7",
            "--target-face", "8", "--order", order)


CASES = (
    ("branch_junction", ("--family", "tet"), 7, {"Tetrahedra3D4"}),
    ("blind_pocket", ("--family", "tet"), 22, {"Tetrahedra3D4"}),
    ("rectangular_duct", layer_options("5", "6"), 8, {"Prism3D6", "Tetrahedra3D4"}),
    ("narrowing_passage", layer_options("1", "3"), 5.6, {"Prism3D6", "Tetrahedra3D4"}),
    ("rotated_narrowing_duct", layer_options("1", "3"), 5.6, {"Prism3D6", "Tetrahedra3D4"}),
    ("tight_passage", (*layer_options("5", "6"), "--fit-layers-to-gap"), .54, {"Prism3D6", "Tetrahedra3D4"}),
    ("tight_passage", (*layer_options("5", "6"), "--fit-layers-to-gap",
                       "--minimum-core-thickness", ".05"), .54, {"Prism3D6", "Tetrahedra3D4"}),
    ("thin_l_beam", sweep_options("1"), 21.375, {"Hexahedra3D8"}),
    ("thin_l_beam", sweep_options("2"), 21.375, {"Hexahedra3D27"}),
    ("l_section", sweep_options("1"), 16, {"Hexahedra3D8"}),
    ("l_section", sweep_options("2"), 16, {"Hexahedra3D27"}),
)

ELBOW_CASES = (
    ("rectangular_elbow", (1, 2, 3, 5, 6, 7)),
    ("rotated_rectangular_elbow", (7, 6, 5)),
)



def check_import(path, volume, kinds, relative_tolerance=1e-8, expected_faces=None):
    model = KM.Model()
    part = model.CreateModelPart("Engineering")
    KM.ModelPartIO(str(path.with_suffix("")), KM.IO.READ | KM.IO.SKIP_TIMER).ReadModelPart(part)
    cells = Counter()
    measures = []
    for element in part.Elements:
        geometry = element.GetGeometry()
        cells[geometry.GetGeometryType().name.removeprefix("Kratos_")] += 1
        jacobians = tuple(geometry.DeterminantOfJacobian())
        assert jacobians and all(math.isfinite(j) and j > 0 for j in jacobians), element.Id
        measures.append(geometry.DomainSize())
    assert set(cells) == kinds, cells
    assert math.isclose(math.fsum(measures), volume, rel_tol=relative_tolerance), math.fsum(measures)
    body = part.GetSubModelPart("CAD_BODY_1")
    assert {e.Id for e in body.Elements} == {e.Id for e in part.Elements}
    surfaces = {c.Id for c in part.Conditions if c.GetGeometry().LocalSpaceDimension() == 2}
    assert surfaces and {c.Id for c in body.Conditions} == surfaces
    classified = set()
    face_count = 0
    for face in part.SubModelParts:
        if face.Name.startswith("CAD_FACE_"):
            face_count += 1
            ids = {c.Id for c in face.Conditions}
            assert ids and classified.isdisjoint(ids), face.Name
            assert {n.Id for n in face.Nodes} == {n.Id for c in face.Conditions for n in c.GetGeometry()}
            classified.update(ids)
    assert classified == surfaces
    if expected_faces is not None:
        assert face_count == expected_faces, (face_count, expected_faces)
    return cells


def check_pad_contact(cli, fixture, path):
    subprocess.run([str(cli), str(fixture), ".7", str(path), "--native-cad", "--family", "hex",
                    "--method", "mapped", "--output-format", "mdpa"], check=True, timeout=90,
                   stdout=subprocess.DEVNULL)
    model = KM.Model()
    part = model.CreateModelPart("PadOnPlate")
    KM.ModelPartIO(str(path.with_suffix("")), KM.IO.READ | KM.IO.SKIP_TIMER).ReadModelPart(part)
    attached = []
    element_ids = []
    for group, volume in (("CAD_BODY_1", 24.), ("CAD_BODY_2", 2.)):
        body = part.GetSubModelPart(group)
        attached.append({node.Id for element in body.Elements for node in element.GetGeometry()})
        element_ids.append({element.Id for element in body.Elements})
        assert math.isclose(math.fsum(e.GetGeometry().DomainSize() for e in body.Elements), volume)
    shared = attached[0] & attached[1]
    assert element_ids[0].isdisjoint(element_ids[1]) and len(shared) == 12
    assert all(part.GetNode(i).Z == 1. and 2. <= part.GetNode(i).X <= 4.
               and 1. <= part.GetNode(i).Y <= 2. for i in shared)
    assert all(not {n.Id for n in c.GetGeometry()} <= shared for c in part.Conditions)
    exposed = part.GetSubModelPart("CAD_FACE_6")
    assert math.isclose(math.fsum(c.GetGeometry().DomainSize() for c in exposed.Conditions), 22.)
    print("contact_pad: two body groups share 12 nodes, 22 mm^2 of exposed plate", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cli", type=Path, required=True)
    args = parser.parse_args()
    fixtures = Path(__file__).resolve().parent / "fixtures/cad/engineering"
    print("Kratos", version("KratosMultiphysics"), flush=True)
    with tempfile.TemporaryDirectory(prefix="paacs-kratos-") as directory:
        for i, (name, options, volume, kinds) in enumerate(CASES):
            path = Path(directory) / f"{name}_{i}.mdpa"
            subprocess.run([str(args.cli.resolve()), str(fixtures / (name + ".step")), ".65",
                            str(path), "--native-cad", *options, "--output-format", "mdpa"],
                           check=True, timeout=90, stdout=subprocess.DEVNULL)
            cells = check_import(path, volume, kinds)
            print(f"{name} {dict(cells)}: {volume} mm^3", flush=True)
        check_pad_contact(args.cli.resolve(), fixtures / "contact_pad.step", Path(directory) / "pad.mdpa")
        for fixture, radius, bore, angle in (
                (fixtures.parents[1] / "curved-reference/elbow_hollow.step", 2., .9, math.pi/2),
                (fixtures / "hollow_return_elbow.step", 3., .6, math.pi)):
            path = Path(directory) / (fixture.stem + ".mdpa")
            subprocess.run([str(args.cli.resolve()), str(fixture), ".35", str(path), "--native-cad",
                            "--family", "hex", "--output-format", "mdpa"], check=True, timeout=90,
                           stdout=subprocess.DEVNULL)
            volume = math.pi * (1 - bore**2) * radius * angle
            cells = check_import(path, volume, {"Hexahedra3D8"}, .01, expected_faces=4)
            print(f"{fixture.stem} {dict(cells)}, four classified faces", flush=True)
        bracket = Path(directory) / "feature_bracket.mdpa"
        subprocess.run([str(args.cli.resolve()), str(fixtures / "rotated_sizing_bracket.step"), ".9",
                        str(bracket), "--native-cad", "--resource-policy", "normal",
                        "--face-size-distance", "9", ".17", ".1", "1.1",
                        "--face-size-growth", "10", ".17", ".1", "1.55", "--output-format", "mdpa"],
                       check=True, timeout=90, stdout=subprocess.DEVNULL)
        exact = 6 * 1.6 + 2.4 * 1.4 + .6**2 * (1 - math.pi / 4) - math.pi * .65**2
        print("feature_bracket", dict(check_import(bracket, exact, {"Tetrahedra3D4"}, .005)), flush=True)
        for name, walls in ELBOW_CASES:
            path = Path(directory) / (name + ".mdpa")
            wall_args = [arg for face in walls for arg in ("--wall-face", str(face))]
            subprocess.run([str(args.cli.resolve()), str(fixtures / (name + ".step")), ".65",
                            str(path), "--native-cad", "--family", "mixed", "--method", "wall-layers",
                            *wall_args, "--first-layer-height", ".04", "--layer-count", "3", "--layer-growth",
                            "1.2", "--output-format", "mdpa"], check=True, timeout=90, stdout=subprocess.DEVNULL)
            cells = check_import(path, 1.2*(4+3*math.pi/2), {"Prism3D6", "Tetrahedra3D4"}, .002)
            print(f"{name} {dict(cells)} within 0.2% of the analytic elbow volume", flush=True)



if __name__ == "__main__":
    main()
