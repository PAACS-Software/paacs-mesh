# SPDX-License-Identifier: MPL-2.0
"""Qualify pad-on-plate contact using the public STEP API and archived node IDs."""
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import paacs_mesh as pm
from sizing_data import read_archive

PAD = Path(__file__).resolve().parents[2] / "tests/fixtures/cad/engineering/contact_pad.step"
PADS = ((PAD, 2., 1.), (PAD.with_name("flush_edge_pad.step"), 0., 1.),
        (PAD.with_name("flush_corner_pad.step"), 4., 3.))
MAPPED = dict(family="hex", method="mapped", assembly="conforming")
HEX_FACES = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
             (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))


def rectangle_area(xyz):
    return math.dist(xyz[0], xyz[1]) * math.dist(xyz[0], xyz[3])


class PartialFaceHexTests(unittest.TestCase):
    def test_pad_mesh_incidence_area_classification_and_volume(self):
        for path, x0, y0 in PADS:
            with self.subTest(step=path.name):
                self.check_pad_incidence(pm.read_step(path), x0, y0)

    def check_pad_incidence(self, part, x0, y0):
        x1, y1 = x0 + 2., y0 + 1.
        for size in (.7, .37, 10.):
            with self.subTest(size=size), tempfile.TemporaryDirectory() as directory:
                mesh = part.mesh(size, **MAPPED)
                self.assertTrue(mesh.audit(require_boundary=True)["valid"])
                path = Path(directory) / "pad.paacsmesh"
                mesh.write_archive(path)
                archive = read_archive(path)
                # Independently rebuild face incidence from Hex8 connectivity.
                uses = defaultdict(list)
                skin = {}
                volume = Counter()
                for cell in archive.cells:
                    if cell.dimension == 2:
                        self.assertEqual(cell.kind, 4)  # Quad4
                        key = tuple(sorted(cell.nodes))
                        self.assertNotIn(key, skin)
                        skin[key] = cell.tag
                        continue
                    self.assertEqual((cell.dimension, cell.kind), (3, 8))  # Hex8
                    points = [archive.points[n] for n in cell.nodes]
                    volume[cell.tag] += math.prod(max(c) - min(c) for c in zip(*points))
                    for face in HEX_FACES:
                        loop = tuple(cell.nodes[i] for i in face)
                        uses[tuple(sorted(loop))].append((cell.tag, loop))
                self.assertEqual(set(volume), set(part.body_tags))
                for actual, exact in zip(sorted(volume.values()), [2., 24.]):
                    self.assertAlmostEqual(actual, exact)
                self.assertEqual(set(skin), {key for key, owners in uses.items() if len(owners) == 1})
                self.assertTrue(all(len(owners) <= 2 for owners in uses.values()))
                hex_report = mesh.report["hex"]
                host, pad = hex_report["interface_face_tags"]
                self.assertIn(host, part.face_tags)
                self.assertIn(pad, part.face_tags)
                self.assertEqual(set(skin.values()), set(part.face_tags) - {pad})
                interface_areas, exposed_areas = [], []
                shared_nodes = set()
                rim_nodes = set()
                for key, owners in uses.items():
                    body, loop = owners[0]
                    xyz = [archive.points[n] for n in loop]
                    if len(owners) == 2 and owners[1][0] != body:
                        other = owners[1][1]
                        start = other.index(loop[0])
                        self.assertEqual(loop, tuple(other[(start-i) % 4] for i in range(4)))
                        self.assertTrue(all(z == 1. and x0 <= x <= x1 and y0 <= y <= y1 for x,y,z in xyz))
                        interface_areas.append(rectangle_area(xyz))
                        shared_nodes.update(loop)
                        rim_nodes.update(n for n in loop if archive.points[n][0] in (x0,x1) or archive.points[n][1] in (y0,y1))
                    if skin.get(key) == host:
                        x, y, z = (sum(c)/4 for c in zip(*xyz))
                        self.assertEqual(z, 1.)
                        self.assertFalse(x0 < x < x1 and y0 < y < y1)
                        exposed_areas.append(rectangle_area(xyz))
                self.assertTrue(rim_nodes)
                self.assertTrue(all(archive.node_tags[n][0] in (0, 1) for n in rim_nodes))
                self.assertEqual(len(interface_areas), math.ceil(2/size) * math.ceil(1/size))
                self.assertEqual(hex_report["interface_quads"], len(interface_areas))
                self.assertAlmostEqual(hex_report["interface_area"], 2.)
                self.assertAlmostEqual(math.fsum(interface_areas), 2.)
                self.assertAlmostEqual(math.fsum(exposed_areas), 22.)
                self.assertEqual(hex_report["interface_corner_nodes"], len(shared_nodes))
                self.assertEqual(hex_report["cad_interface"], {
                    "body_tags": list(part.body_tags), "relation": "face_contact", "gap_mm": 0., "overlap_mm3": 0.})
                live = mesh.audit(require_boundary=True, interfaces=True)
                saved = pm.audit_archive(path, require_boundary=True, interfaces=True)
                self.assertTrue(saved["valid"])
                self.assertEqual(live["interfaces"], saved["interfaces"])
                row, = saved["interfaces"]
                self.assertEqual(row["body_tags"], sorted(part.body_tags))
                self.assertEqual(row["shared_faces"], len(interface_areas))
                self.assertEqual(row["opposite_faces"], row["shared_faces"])
                self.assertEqual(row["shared_nodes"], len(shared_nodes))
                self.assertAlmostEqual(row["area"], math.fsum(interface_areas))

    def test_saved_corner_interface_through_cli(self):
        mesh = pm.read_step(PADS[2][0]).mesh(.7, **MAPPED)
        with tempfile.TemporaryDirectory() as directory:
            archive = Path(directory) / "corner.paacsmesh"
            mesh.write_archive(archive)
            cli = subprocess.run([sys.executable, "-m", "paacs_mesh", "audit", str(archive),
                                  "--require-boundary", "--interfaces", "--json"],
                                 check=True, capture_output=True, text=True)
            self.assertEqual(json.loads(cli.stdout)["interfaces"], mesh.audit(interfaces=True)["interfaces"])

    def test_partial_face_rejects_unsupported_mapping_controls(self):
        part = pm.read_step(PAD)
        for options in (dict(divisions=(3, 2, 2)), dict(grading=(1, 1.2, 1)), dict(order=2)):
            with self.subTest(options=options), self.assertRaises(pm.MeshingError) as refused:
                part.mesh(.7, **MAPPED, **options)
            self.assertEqual(refused.exception.report["reason"], "unsupported_control")

    def test_shifted_step_occurrences_do_not_create_a_shared_interface(self):
        for path, _, _ in PADS:
            with self.subTest(step=path.name):
                self.check_shifted_pad(path)

    def check_shifted_pad(self, fixture):
        original = fixture.read_text(encoding="ascii")
        # #20 is the pad occurrence's placement origin. Keep both B-reps intact.
        origin = "#20 = CARTESIAN_POINT('',(0.,0.,0.));"
        self.assertEqual(original.count(origin), 1)
        for offset, relation in ((.01, "disconnected"), (-.01, "material_overlap"),
                                 (1e-8, None), (-1e-8, None)):
            with self.subTest(offset=offset), tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / "shifted.step"
                path.write_text(original.replace(origin, f"#20 = CARTESIAN_POINT('',(0.,0.,{offset:.10f}));"),
                                encoding="ascii")
                part = pm.read_step(path)
                if relation:
                    pair, = part.body_relations([(1, 2)])["pairs"]
                    self.assertEqual(pair["relation"], relation)
                with self.assertRaises(pm.MeshingError) as refusal:
                    part.mesh(.7, **MAPPED)
                self.assertEqual(refusal.exception.report["reason"], "unresolved_body_interface")
                report = refusal.exception.report["hex"]
                self.assertEqual(report["interface_quads"], 0)
                cad = report["cad_interface"]
                self.assertEqual(cad["body_tags"], list(part.body_tags))
                self.assertEqual(cad["relation"], "gap" if offset > 0 else "material_overlap")
                self.assertAlmostEqual(cad["gap_mm"], max(0., offset), delta=1e-14)
                self.assertAlmostEqual(cad["overlap_mm3"], 2 * max(0., -offset), delta=1e-14)

    def test_line_point_and_overhanging_contacts(self):
        original = PADS[1][0].read_text(encoding="ascii")
        origin = "#20 = CARTESIAN_POINT('',(0.,0.,0.));"
        # Move the flush-edge pad along the plate, leaving its bottom at z=1.
        for x, y, relation in ((-2., 0., "edge_contact"), (-2., -2., "point_contact"),
                               (-.25, 0., "face_contact"), (-2.3, -2.4, "gap")):
            with self.subTest(x=x, y=y), tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / "placed.step"
                path.write_text(original.replace(origin, f"#20 = CARTESIAN_POINT('',({x},{y},0.));"),
                                encoding="ascii")
                with self.assertRaises(pm.MeshingError) as refusal:
                    pm.read_step(path).mesh(.7, **MAPPED)
                self.assertEqual(refusal.exception.report["reason"], "unresolved_body_interface")
                cad = refusal.exception.report["hex"]["cad_interface"]
                self.assertEqual(cad["relation"], relation)
                self.assertAlmostEqual(cad["gap_mm"], .5 if relation == "gap" else 0.)
                self.assertEqual(cad["overlap_mm3"], 0.)
