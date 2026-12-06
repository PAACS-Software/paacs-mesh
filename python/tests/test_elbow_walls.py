# SPDX-License-Identifier: MPL-2.0
"""Conformity and exchange checks for the two original straight-arc-straight STEP elbows."""
from collections import Counter
import math
from pathlib import Path
import re
import tempfile
import unittest

import paacs_mesh as pm

FIXTURES = Path(__file__).resolve().parents[2] / "tests/fixtures/cad/engineering"
BOTH = [1, 2, 3, 5, 6, 7]
BASE = dict(family="mixed", method="wall-layers", first_layer_height=.04, layer_count=3,
            layer_growth=1.2)
VOLUME = 1.2 * (4 + 3 * math.pi / 2)


def records(text, section):
    name = section.split()[0]
    rows = text.split("Begin " + section + "\n", 1)[1].split("End " + name, 1)[0]
    return [list(map(int, line.split())) for line in rows.splitlines() if line.strip()]


def check_shared_interfaces(test, text, expected):
    wedges = records(text, "Elements Element3D6N")
    tets = records(text, "Elements Element3D4N")
    wedge_triangles = Counter()
    tet_triangles = Counter()
    for _, _, a, b, c, d, e, f in wedges:
        for face in ((a, b, c), (d, e, f)):
            wedge_triangles[tuple(sorted(face))] += 1
    for _, _, a, b, c, d in tets:
        for face in ((a, b, c), (a, b, d), (a, c, d), (b, c, d)):
            tet_triangles[tuple(sorted(face))] += 1
    interface = wedge_triangles.keys() & tet_triangles.keys()
    test.assertEqual(len(interface), expected)
    test.assertTrue(all(wedge_triangles[f] == tet_triangles[f] == 1 for f in interface))
    nodes = {}
    for tag, body in re.findall(r"Begin SubModelPart CAD_FACE_(\d+)\n(.*?)\nEnd SubModelPart\b", text, re.S):
        nodes[int(tag)] = {row[0] for row in records(body, "SubModelPartNodes")}
    test.assertEqual(set(nodes), set(range(1, 11)))
    # Seam IDs are shared by the original neighboring patches along the entire
    # height, including the two distinct vertices on the end caps.
    for a, b in ((1, 2), (2, 3), (5, 6), (6, 7)):
        common = nodes[a] & nodes[b]
        test.assertGreaterEqual(len(common), 3)
        test.assertEqual(len(common & nodes[9]), 1)
        test.assertEqual(len(common & nodes[10]), 1)


class ElbowWallTests(unittest.TestCase):
    def test_both_placements_and_wall_selections(self):
        for name in ("rectangular_elbow", "rotated_rectangular_elbow"):
            part = pm.read_step(FIXTURES / (name + ".step"))
            for tags in ([1, 2, 3], [7, 5, 6], [5, 1, 7, 3, 2, 6]):
                with self.subTest(name=name, tags=tags), tempfile.TemporaryDirectory() as temp:
                    mesh = part.mesh(.65, wall_faces=tags, max_chord_error=.0065, **BASE)
                    audit = mesh.audit(require_boundary=True)
                    self.assertTrue(audit["valid"], audit)
                    self.assertEqual(set(mesh.face_tags), set(part.face_tags))
                    q = mesh.report["quality"]
                    self.assertGreater(q["minimum"], 0)
                    report = mesh.report["wall_layers"]
                    self.assertTrue(report["exterior_embedded"])
                    self.assertGreater(report["minimum_prism_jacobian_bound"], 0)
                    self.assertAlmostEqual(report["minimum_column_gap"], 1)
                    self.assertEqual(set(report["gap_faces"]), {2, 6})
                    error = abs(q["total_volume"] - VOLUME) / VOLUME
                    self.assertAlmostEqual(report["relative_volume_error"], error)
                    self.assertLess(error, .002)
                    self.assertLessEqual(report["chord_error_bound"], .0065)
                    self.assertEqual({p["face_tag"] for p in report["patches"]}, set(tags))
                    for patch in report["patches"]:
                        self.assertEqual(patch["layers"], 3)
                        for key, value in (("first_height_range", .04), ("growth_range", 1.2),
                                           ("total_thickness_range", .1456)):
                            for actual in patch[key]:
                                self.assertAlmostEqual(value, actual)
                    for ext in ("mdpa", "vol"):
                        path = Path(temp) / ("elbow." + ext)
                        mesh.write(path)
                        self.assertTrue(mesh.verify_export(path)["verified"])
                        if ext == "mdpa":
                            check_shared_interfaces(self, path.read_text(), report["interface_triangles"])

    def test_refinement_reduces_volume_and_chord_error(self):
        part = pm.read_step(FIXTURES / "rectangular_elbow.step")
        meshes = [part.mesh(.65, wall_faces=BOTH, max_chord_error=h, **BASE) for h in (.02, .001)]
        coarse, fine = (m.report["wall_layers"] for m in meshes)
        self.assertLess(fine["relative_volume_error"], coarse["relative_volume_error"])
        self.assertLess(fine["chord_error_bound"], coarse["chord_error_bound"])
        self.assertGreater(meshes[1].audit()["certified_cells"], meshes[0].audit()["certified_cells"])

    def test_eighth_turn_and_return_bends(self):
        for name, angle in (("eighth_turn_elbow", math.pi/4), ("return_elbow", math.pi)):
            with self.subTest(name=name):
                part = pm.read_step(FIXTURES / (name + ".step"))
                mesh = part.mesh(.65, wall_faces=BOTH, max_relative_volume_error=.001, **BASE)
                self.assertTrue(mesh.audit(require_boundary=True)["valid"])
                self.assertEqual(set(part.face_tags), set(mesh.face_tags))
                volume = 1.2*(4+3*angle)
                self.assertLess(abs(mesh.report["quality"]["total_volume"]-volume)/volume, .001)

    def test_non_tangent_lead_is_refused(self):
        part = pm.read_step(FIXTURES / "skew_lead_elbow.step")
        with self.assertRaises(pm.MeshingError) as fail:
            part.mesh(.65, wall_faces=BOTH, **BASE)
        self.assertEqual(fail.exception.report["wall_layers"]["reason"], "unsupported_body")

    def test_fit_and_refusals(self):
        part = pm.read_step(FIXTURES / "rectangular_elbow.step")
        for tags in ([1], [1, 2], [1, 2, 3, 4], [2, 6], [1, 2, 3, 5, 6]):
            with self.subTest(tags=tags), self.assertRaises(pm.MeshingError) as fail:
                part.mesh(.65, wall_faces=tags, **BASE)
            self.assertEqual(fail.exception.report["wall_layers"]["reason"], "unsupported_wall_face")
        thick = dict(BASE, first_layer_height=.2)
        with self.assertRaises(pm.MeshingError) as fail:
            part.mesh(.65, wall_faces=BOTH, **thick)
        self.assertEqual(fail.exception.report["wall_layers"]["reason"], "layers_consume_core")
        fitted = part.mesh(.65, wall_faces=BOTH, fit_layers_to_gap=True, **thick)
        self.assertTrue(fitted.audit(require_boundary=True)["valid"])
        self.assertTrue(fitted.report["wall_layers"]["layers_reduced"])
        self.assertTrue(all(p["layers"] == 2 for p in fitted.report["wall_layers"]["patches"]))
        with self.assertRaises(pm.MeshingError) as fail:
            part.mesh(.65, wall_faces=BOTH, max_chord_error=1e-25, **BASE)
        self.assertEqual(fail.exception.report["wall_layers"]["reason"], "budget_exceeded")


if __name__ == "__main__":
    unittest.main()

