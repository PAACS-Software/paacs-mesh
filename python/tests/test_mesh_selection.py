"""Public STEP method and element order acceptance checks."""

# PAACS Mesh
# Project author: Paul LeDewhurst
# Copyright PAACS Software Ltd.
# SPDX-License-Identifier: MPL-2.0

from pathlib import Path
import tempfile
import unittest

import paacs_mesh as pm


FIXTURES = Path(__file__).resolve().parents[2] / "tests" / "fixtures"


class CadMeshSelectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cylinder = pm.read_step(FIXTURES / "cad" / "cylinder.step")
        cls.box = pm.read_step(FIXTURES / "cad" / "box.step")

    def test_tetrahedral_orders_and_exports(self):
        linear = self.cylinder.mesh(.45, family="tet")
        self.assertGreater(linear.report["cell_counts"]["tet4"], 0)
        straight = self.cylinder.mesh(.45, family="tet", order=2, geometry="straight")
        curved = self.cylinder.mesh(.45, family="tet", order=2, geometry="curved")
        for mesh in (straight, curved):
            report = mesh.report
            self.assertEqual(report["cell_counts"]["tet10"], linear.report["cell_counts"]["tet4"])
            self.assertNotIn("tet4", report["cell_counts"])
            self.assertEqual(report["tet10"]["certified_cells"], report["cell_counts"]["tet10"])
            self.assertEqual(mesh.face_tags, linear.face_tags)
            self.assertEqual(mesh.body_tags, linear.body_tags)
        self.assertEqual(straight.report["tet10"]["projected_midside_nodes"], 0)
        self.assertGreater(curved.report["tet10"]["projected_midside_nodes"], 0)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "éléments.msh"
            curved.write(path)
            self.assertIn("$MeshFormat\n4.1 0 8", path.read_text())
            self.assertIn("$Elements\n", path.read_text())

    def test_boundary_dimensions(self):
        surface = self.cylinder.mesh(.55, dimension="surface", family="tri")
        edges = self.cylinder.mesh(.55, dimension="curve", family="line")
        self.assertEqual(set(surface.report["cell_counts"]), {"tri3"})
        self.assertEqual(set(edges.report["cell_counts"]), {"line2"})
        self.assertEqual(surface.face_tags, self.cylinder.face_tags)
        self.assertFalse(surface.report["interbody_nonoverlap_certified"])
        self.assertGreater(edges.report["mesh_selection"]["cad_edge_segments"], 0)
        with self.assertRaises(pm.MeshingError):
            self.cylinder.mesh(.55, dimension="surface", family="tri", order=2)

    def test_wall_selection_and_refusal(self):
        wall = self.cylinder.select_faces(surface="cylinder", expect=1)
        controls = dict(family="mixed", method="wall-layers", first_layer_height=.04,
                        layer_count=3, layer_growth=1.2)
        mesh = self.cylinder.mesh(.6, wall_faces=wall, **controls)
        report = mesh.report
        self.assertGreater(report["cell_counts"]["prism6"], 0)
        self.assertGreater(report["cell_counts"]["tet4"], 0)
        self.assertGreater(report["wall_layers"]["interface_triangles"], 0)
        patch, = report["wall_layers"]["patches"]
        self.assertEqual(patch["face_tag"], wall.tags[0])
        self.assertEqual(patch["layers"], 3)
        self.assertAlmostEqual(patch["first_height_range"][0], .04)
        other = pm.read_step(FIXTURES / "cad" / "cylinder.step")
        with self.assertRaises(pm.SelectionError):
            other.mesh(.6, wall_faces=wall, **controls)
        with self.assertRaises(pm.MeshingError):
            self.cylinder.mesh(.6, wall_faces=self.cylinder.select_faces(surface="plane", expect=2).tags[:1], **controls)

    def test_explicit_hex_order_and_source_cap(self):
        controls = dict(method="mapped", divisions=(2, 3, 4), grading=(1, 1.2, 1.5))
        linear = self.box.mesh(.5, family="hex", **controls)
        report = linear.report
        self.assertEqual(report["cell_counts"]["hex8"], 24)
        self.assertNotIn("tet4", report["cell_counts"])
        caps = dict(source_face=report["hex"]["source_face"], target_face=report["hex"]["target_face"])
        preview = self.box.mesh(.5, dimension="surface", family="quad", **controls, **caps)
        self.assertEqual(preview.report["cell_counts"], {"quad4": 6})
        self.assertEqual(preview.face_tags, [caps["source_face"]])
        quadratic = self.box.mesh(.5, family="hex", order=2, **controls, **caps)
        self.assertEqual(quadratic.report["cell_counts"]["hex27"], 24)
        self.assertEqual(quadratic.report["hex"]["certified_cells"], 24)
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory) / "hex.paacsmesh"
            quadratic.write(target)
            with pm.open_mesh(target) as inspection:
                self.assertEqual(inspection.summary()["cell_counts"]["hex27"], 24)
            vtk = target.with_suffix(".vtk")
            quadratic.write(vtk)
            self.assertIn("\n29\n", vtk.read_text(encoding="ascii"))
        with self.assertRaises(pm.MeshingError):
            self.box.mesh(.5, family="hex", **controls, target_face=999999)

    def test_cad_curved_annulus(self):
        part = pm.read_step(FIXTURES / "curved-reference" / "tube.step")
        result = part.mesh(.5, family="hex", method="swept", order=2, geometry="curved",
                           divisions=(2, 64, 4), grading=(1.25, 1, 1.4))
        report = result.report
        self.assertEqual(report["cell_counts"]["hex27"], 512)
        self.assertTrue(report["hex"]["curved"])
        self.assertEqual(report["hex"]["certified_cells"], 512)
        self.assertLess(report["hex"]["maximum_cad_sample_error"],
                        report["hex"]["maximum_cad_error_estimate"])
        self.assertEqual(result.face_tags, part.face_tags)
        self.assertEqual(result.body_tags, part.body_tags)

    def test_fit_layers_to_uniform_gap(self):
        part = pm.read_step(FIXTURES / "curved-reference" / "tube_thin_wall.step")
        walls = part.select_faces(surface="cylinder", expect=2)
        radii = [face["geometry"]["radius"] for face in part.inspect()["entities"] if face["tag"] in walls.tags]
        gap = max(radii) - min(radii)
        controls = dict(method="wall-layers", wall_faces=walls, first_layer_height=gap * .2,
                        layer_count=3, layer_growth=1.2)
        with self.assertRaises(pm.MeshingError) as refusal:
            part.mesh(max(radii) * .5, **controls)
        self.assertEqual(refusal.exception.report["wall_layers"]["reason"], "layers_consume_core")
        report = part.mesh(max(radii) * .5, fit_layers_to_gap=True, **controls).report
        layer_report = report["wall_layers"]
        self.assertEqual(layer_report["requested_layers"], 3)
        self.assertTrue(layer_report["layers_reduced"])
        for patch in layer_report["patches"]:
            self.assertEqual(patch["layers"], 2)
            self.assertAlmostEqual(patch["first_height_range"][0], gap * .2)
            self.assertAlmostEqual(patch["growth_range"][0], 1.2)


if __name__ == "__main__":
    unittest.main()
