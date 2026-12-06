# SPDX-License-Identifier: MPL-2.0
"""Feature-distance transitions and core reserves on project-owned STEP inputs."""
import math
from pathlib import Path
import tempfile
import unittest

import paacs_mesh as pm

CAD = Path(__file__).resolve().parents[2] / "tests/fixtures/cad"
LAYERS = dict(family="mixed", method="wall-layers", first_layer_height=.04,
              layer_growth=1.2, layer_count=3, wall_faces=[5, 6])


class FeatureSizingTests(unittest.TestCase):
    def test_growth_and_distance_saturate_and_respect_the_fine_band(self):
        for profile, halfway, end in ((dict(growth=1.5), 1.5, 2.5),
                                     (dict(transition_distance=1.), 1., 1.5)):
            control = pm.FaceSize(1, .2, fine_band=.5, **profile)
            self.assertEqual(control.target_at_distance(.5, 1.), .2)
            self.assertAlmostEqual(control.target_at_distance(halfway, 1.), .6)
            self.assertAlmostEqual(control.target_at_distance(end, 1.), 1.)
            self.assertEqual(control.target_at_distance(100, 1.), 1.)
            self.assertEqual(control.target_at_distance(.1, 1., min_size=.3), .3)
        self.assertEqual(pm.FaceSize(1, .2, growth=1).target_at_distance(100, 1.), .2)
        inherited = pm.FaceSize(1, .2)
        self.assertAlmostEqual(inherited.target_at_distance(1, 1., default_growth=1.5), .6)
        for args in (dict(growth=1.2, transition_distance=.4), dict(transition_distance=0),
                     dict(transition_distance=math.inf), dict(fine_band=-.1), dict(fine_band=True)):
            with self.subTest(args=args), self.assertRaises((ValueError, TypeError)):
                pm.FaceSize(1, .2, **args)

    def test_minimum_core_reduces_whole_layers_or_refuses(self):
        part = pm.read_step(CAD / "engineering/tight_passage.step")
        base = part.mesh(.65, fit_layers_to_gap=True, **LAYERS)
        self.assertAlmostEqual(base.report["wall_layers"]["achieved_core_thickness"], .004)
        for floor in (.05, .1):
            mesh = part.mesh(.65, fit_layers_to_gap=True, minimum_core_thickness=floor, **LAYERS)
            self.assertTrue(mesh.audit(require_boundary=True)["valid"])
            report = mesh.report["wall_layers"]
            self.assertEqual(report["requested_core_thickness"], floor)
            self.assertAlmostEqual(report["achieved_core_thickness"], .1)
            self.assertEqual(set(report["gap_faces"]), {5, 6})
            for patch in report["patches"]:
                self.assertEqual(patch["layers"], 1)
                self.assertAlmostEqual(patch["first_height_range"][0], .04)
            self.assertGreater(mesh.report["quality"]["minimum"], base.report["quality"]["minimum"])
        for floor, fit in ((.05, False), (.100001, True)):
            with self.assertRaises(pm.MeshingError) as fail:
                part.mesh(.65, minimum_core_thickness=floor, fit_layers_to_gap=fit, **LAYERS)
            self.assertEqual(fail.exception.report["wall_layers"]["reason"], "layers_consume_core")

    def test_core_on_turned_walls_and_tube(self):
        elbow = pm.read_step(CAD / "engineering/rotated_rectangular_elbow.step")
        opts = dict(LAYERS, wall_faces=[1, 2, 3, 5, 6, 7], first_layer_height=.2)
        m = elbow.mesh(.65, fit_layers_to_gap=True, minimum_core_thickness=.3, **opts)
        self.assertTrue(m.audit(require_boundary=True)["valid"])
        self.assertAlmostEqual(m.report["wall_layers"]["achieved_core_thickness"], .6)
        tube = pm.read_step(CAD.parent / "curved-reference/tube_thin_wall.step")
        walls = tube.select_faces(surface="cylinder", expect=2)
        radii = [f["geometry"]["radius"] for f in tube.inspect()["entities"] if f["tag"] in walls.tags]
        gap = max(radii) - min(radii)
        options = dict(LAYERS, wall_faces=walls, first_layer_height=gap * .2)
        ring = tube.mesh(max(radii) * .5, minimum_core_thickness=gap * .5,
                         fit_layers_to_gap=True, **options)
        self.assertTrue(ring.audit(require_boundary=True)["valid"])
        layer = ring.report["wall_layers"]
        self.assertAlmostEqual(layer["achieved_core_thickness"], gap * .6)
        self.assertEqual(set(layer["gap_faces"]), set(walls.tags))
        self.assertEqual([patch["layers"] for patch in layer["patches"]], [1, 1])
        with self.assertRaises((ValueError, pm.MeshingError)):
            elbow.mesh(.65, minimum_core_thickness=.1)

    def test_recipe_keeps_selected_face_profile(self):
        part = pm.read_step(CAD / "engineering/sizing_bracket.step")
        face = part.select_faces(surface="cylinder", radius=(.64, .66), expect=1)
        rec = pm.create_recipe(part, .9, assembly="conforming", selected_face_sizes=[
            (face, .25, {"fine_band": .15, "transition_distance": 1.1})])
        row, = rec["options"]["face_sizes"]
        self.assertEqual(row, dict(tag=face.tags[0], size=.25, growth=None,
                                   fine_band=.15, transition_distance=1.1))
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "recipe.json"
            pm.save_recipe(part, rec, path)
            loaded = pm.load_recipe(part, path)
            self.assertEqual(loaded["options"]["face_sizes"], [row])
            result = pm.run_recipe(part, loaded)
            self.assertTrue(result.mesh.audit(require_boundary=True)["valid"])
            self.assertEqual(result.report["attempts"][0]["options"]["face_sizes"], [row])
        with self.assertRaises(ValueError):
            part.mesh(.9, native_sizing=False,
                      face_sizes=[pm.FaceSize(face.tags[0], .25, transition_distance=1.1)])

