"""Regression cases from project-authored STEP solids, all distances in mm."""
# SPDX-License-Identifier: MPL-2.0
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import paacs_mesh as pm

CAD = Path(__file__).resolve().parents[2] / "tests/fixtures/cad/engineering"


def model(name):
    return pm.read_step(CAD / (name + ".step"))


class EngineeringStepTests(unittest.TestCase):
    def test_tetrahedral_bodies_preserve_material_and_void(self):
        def in_junction(x, y, z):
            return ((1 <= x <= 2 and 1 <= y <= 2 and 0 <= z <= 3)
                    or (0 <= x <= 3 and 1 <= y <= 2 and 2 <= z <= 3)
                    or (1 <= x <= 2 and 0 <= y <= 3 and 1 <= z <= 2))

        def in_pocket_block(x, y, z):
            return 0 <= x <= 4 and 0 <= y <= 3 and 0 <= z <= 2 and not (1 < x < 3 and 1 < y < 2 and z > 1)

        for name, volume, contains in (("branch_junction", 7, in_junction), ("blind_pocket", 22, in_pocket_block)):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as directory:
                part = model(name)
                mesh = part.mesh(.65, family="tet")
                audit = mesh.audit(require_boundary=True)
                self.assertTrue(audit["valid"], audit)
                self.assertEqual(set(mesh.face_tags), set(part.face_tags))
                self.assertLess(abs(mesh.report["bodies"][0]["mesh_volume"] - volume), 1e-7)
                path = Path(directory) / "solid.mdpa"
                mesh.write(path)
                self.assertTrue(mesh.verify_export(path)["verified"])
                lines = path.read_text().splitlines()
                nodes = {int(row[0]): list(map(float, row[1:])) for row in
                         (line.split() for line in lines[lines.index("Begin Nodes")+1:lines.index("End Nodes")])}
                a = lines.index("Begin Elements Element3D4N") + 1
                b = lines.index("End Elements", a)
                self.assertEqual(b-a, audit["certified_cells"])
                for row in lines[a:b]:
                    vertices = [nodes[int(i)] for i in row.split()[2:]]
                    self.assertTrue(contains(*(sum(v)/4 for v in zip(*vertices))), row)

    def test_planar_wall_heights_and_conforming_cores(self):
        for name, walls, gap in (("rectangular_duct", [5, 6], 1), ("narrowing_passage", [1, 3], .4)):
            for tags in (walls, walls[::-1], walls[:1]):
                with self.subTest(name=name, tags=tags):
                    part = model(name)
                    mesh = part.mesh(.65, family="mixed", method="wall-layers", wall_faces=tags,
                                     first_layer_height=.04, layer_count=3, layer_growth=1.2)
                    audit = mesh.audit(require_boundary=True)
                    self.assertTrue(audit["valid"], audit)
                    self.assertEqual(set(mesh.face_tags), set(part.face_tags))
                    for kind in ("prism6", "tet4"):
                        self.assertGreater(audit["volume_cell_counts"][kind], 0)
                    report = mesh.report["wall_layers"]
                    self.assertGreater(report["interface_triangles"], 0)
                    self.assertTrue(report["exterior_embedded"])
                    self.assertAlmostEqual(report["minimum_column_gap"], gap)
                    self.assertEqual(set(report["gap_faces"]), set(walls))
                    self.assertLess(report["relative_volume_error"], 1e-8)
                    for patch in report["patches"]:
                        for field, expected in (("first_height_range", .04), ("growth_range", 1.2),
                                                ("total_thickness_range", .1456)):
                            for value in patch[field]:
                                self.assertAlmostEqual(value, expected)

    def test_gap_fit_and_invalid_walls(self):
        part = model("narrowing_passage")
        args = dict(family="mixed", method="wall-layers", layer_count=4, first_layer_height=.08,
                    layer_growth=1.2, wall_faces=[1, 3])
        with self.assertRaises(pm.MeshingError) as refusal:
            part.mesh(.65, **args)
        self.assertEqual(refusal.exception.report["wall_layers"]["reason"], "layers_consume_core")
        mesh = part.mesh(.65, fit_layers_to_gap=True, **args)
        self.assertTrue(mesh.audit()["valid"])
        self.assertTrue(mesh.report["wall_layers"]["layers_reduced"])
        for patch in mesh.report["wall_layers"]["patches"]:
            self.assertEqual(patch["layers"], 2)
            self.assertAlmostEqual(patch["first_height_range"][0], .08)
        with self.assertRaises(pm.MeshingError):
            part.mesh(.65, **{**args, "wall_faces": [1, 2]})

    def test_planar_swept_hex_and_cap_selection(self):
        part = model("l_section")
        for order, src, dst in ((1, 7, 8), (2, 8, 7)):
            mesh = part.mesh(.65, family="hex", method="swept", order=order,
                             source_face=src, target_face=dst)
            audit = mesh.audit(require_boundary=True)
            self.assertTrue(audit["valid"], audit)
            self.assertEqual(audit["volume_cell_counts"]["hex8" if order == 1 else "hex27"], audit["certified_cells"])
            self.assertGreater(audit["certified_cells"], 0)
            report = mesh.report
            self.assertEqual(report["hex"]["target_face"], dst)
            self.assertEqual(set(mesh.face_tags), set(part.face_tags))
            self.assertAlmostEqual(report["bodies"][0]["mesh_volume"], 16)
        graded = part.mesh(.65, family="hex", method="swept", source_face=7, target_face=8,
                           divisions=(0, 0, 4), grading=(1, 1, 1.3))
        self.assertEqual(tuple(graded.report["hex"]["divisions"]), (0, 0, 4))
        self.assertTrue(graded.audit(require_boundary=True)["valid"])
        with self.assertRaises(pm.MeshingError):
            part.mesh(.65, family="hex", method="swept", source_face=7, divisions=(2, 2, 4))
        with self.assertRaises(pm.MeshingError):
            part.mesh(.65, family="hex", method="swept", source_face=7, target_face=1)

    def test_engineering_meshes_refine_with_target_size(self):
        layers = dict(family="mixed", method="wall-layers", layer_count=3,
                      first_layer_height=.04, layer_growth=1.2)
        sweep = dict(family="hex", method="swept", source_face=7, target_face=8)
        cases = (
            ("blind_pocket", 22, dict(family="tet")),
            ("branch_junction", 7, dict(family="tet")),
            ("rectangular_duct", 8, dict(layers, wall_faces=[5, 6])),
            ("narrowing_passage", 5.6, dict(layers, wall_faces=[1, 3])),
            ("l_section", 16, dict(sweep, order=1)),
            ("l_section", 16, dict(sweep, order=2)),
        )
        for name, volume, options in cases:
            with self.subTest(name=name, options=options):
                part = model(name)
                counts = []
                for size in (.9, .45):
                    mesh = part.mesh(size, **options)
                    audit = mesh.audit(require_boundary=True)
                    self.assertTrue(audit["valid"], audit)
                    self.assertEqual(set(mesh.face_tags), set(part.face_tags))
                    report = mesh.report
                    if "wall_layers" in report:
                        error = report["wall_layers"]["relative_volume_error"]
                    else:
                        error = abs(report["bodies"][0]["mesh_volume"] - volume) / volume
                    self.assertLess(error, 1e-8)
                    counts.append(audit["certified_cells"])
                self.assertGreater(counts[1], counts[0])

    def test_thin_beam_has_positive_cells_in_both_sweep_directions(self):
        part = model("thin_l_beam")
        for order, source, target in ((1, 7, 8), (2, 8, 7)):
            with self.subTest(order=order):
                mesh = part.mesh(.65, family="hex", method="swept", order=order,
                                 source_face=source, target_face=target)
                audit = mesh.audit(require_boundary=True)
                self.assertTrue(audit["valid"], audit)
                self.assertGreater(audit["certified_cells"], 0)
                self.assertGreater(mesh.report["quality"]["minimum"], 0)
                self.assertAlmostEqual(mesh.report["bodies"][0]["mesh_volume"], 21.375)
                self.assertEqual(set(mesh.face_tags), set(part.face_tags))

    def test_rotated_duct_preserves_normal_heights(self):
        args = dict(family="mixed", method="wall-layers", wall_faces=[3, 1],
                    layer_count=3, first_layer_height=.04, layer_growth=1.2)
        part = model("rotated_narrowing_duct")
        mesh = part.mesh(.65, **args)
        self.assertTrue(mesh.audit(require_boundary=True)["valid"])
        self.assertEqual(set(mesh.face_tags), set(part.face_tags))
        report = mesh.report["wall_layers"]
        self.assertAlmostEqual(report["minimum_column_gap"], .4)
        self.assertLess(report["relative_volume_error"], 1e-8)
        for patch in report["patches"]:
            for key, value in (("first_height_range", .04), ("total_thickness_range", .1456),
                               ("growth_range", 1.2)):
                for actual in patch[key]:
                    self.assertAlmostEqual(actual, value)

    def test_tight_passage_retains_positive_core_or_refuses(self):
        part = model("tight_passage")
        args = dict(family="mixed", method="wall-layers", wall_faces=[5, 6],
                    layer_growth=1.2, layer_count=3)
        for height, count in ((.04, 2), (.089, 1)):
            with self.subTest(height=height):
                mesh = part.mesh(.65, fit_layers_to_gap=True, first_layer_height=height, **args)
                audit = mesh.audit(require_boundary=True)
                self.assertTrue(audit["valid"], audit)
                self.assertGreater(audit["volume_cell_counts"]["tet4"], 0)
                report = mesh.report["wall_layers"]
                self.assertTrue(report["layers_reduced"])
                self.assertAlmostEqual(report["minimum_column_gap"], .18)
                for patch in report["patches"]:
                    self.assertEqual(patch["layers"], count)
                    for actual in patch["first_height_range"]:
                        self.assertAlmostEqual(actual, height)
        for fit, height in ((False, .04), (True, .09), (True, .091)):
            with self.subTest(fit=fit, height=height), self.assertRaises(pm.MeshingError) as fail:
                part.mesh(.65, fit_layers_to_gap=fit, first_layer_height=height, **args)
            self.assertEqual(fail.exception.report["wall_layers"]["reason"], "layers_consume_core")

    def test_mdpa_readback_rejects_semantic_corruption_even_with_updated_checksum(self):
        formats = pm.capabilities()["mesh_qualification"]["export_readback"]
        self.assertIn("PAACS MDPA", formats)
        self.assertIn("PAACS VOL", formats)
        part = model("l_section")
        mesh = part.mesh(.65, family="hex", method="swept", order=2, source_face=7)
        with tempfile.TemporaryDirectory() as directory:
            bundle = Path(directory) / "bundle"
            pm.publish_exchange(part, mesh, bundle, format="mdpa")
            path = bundle / "mesh.mdpa"
            text = path.read_text()
            lines = text.splitlines()
            i = lines.index("Begin Elements Element3D27N") + 1
            row = lines[i].split()
            row[14], row[18] = row[18], row[14]
            lines[i] = " ".join(row)
            path.write_text("\n".join(lines) + "\n")
            failed = mesh.verify_export(path)
            self.assertEqual((failed["verified"], failed["issue_field"], failed["issue_record"]),
                             (False, "connectivity", int(row[0])-1))
            manifest_file = bundle / "manifest.json"
            manifest = json.loads(manifest_file.read_bytes())
            data = path.read_bytes()
            manifest["files"][path.name] = {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}
            manifest_file.write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, "connectivity"):
                pm.verify_exchange_bundle(bundle)
            path.write_text(text.replace("Begin Elements Element3D27N", "Begin Elements OtherElement3D27N"))
            data = path.read_bytes()
            manifest["files"][path.name] = {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}
            manifest_file.write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, "cell_type"):
                pm.verify_exchange_bundle(bundle)
            custom = {"hex27": "OtherElement3D27N"}
            self.assertTrue(mesh.verify_export(path, element_types=custom)["verified"])
            start = text.index("Begin SubModelPart CAD_FACE_")
            end = text.index("\nEnd SubModelPart\n", start) + len("\nEnd SubModelPart\n")
            path.write_text(text[:start] + text[end:])
            self.assertEqual(mesh.verify_export(path)["issue_field"], "submodel_part")


if __name__ == "__main__":
    unittest.main()
