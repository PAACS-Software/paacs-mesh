# SPDX-License-Identifier: MPL-2.0
"""Qualify pad-on-plate contact using the public STEP API and archived node IDs."""
from collections import Counter, defaultdict
import math
from pathlib import Path
import tempfile
import unittest

import paacs_mesh as pm
from sizing_data import read_archive

PAD = Path(__file__).resolve().parents[2] / "tests/fixtures/cad/engineering/contact_pad.step"
MAPPED = dict(family="hex", method="mapped", assembly="conforming")
HEX_FACES = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
             (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))


def rectangle_area(xyz):
    return math.dist(xyz[0], xyz[1]) * math.dist(xyz[0], xyz[3])


class PartialFaceHexTests(unittest.TestCase):
    def test_pad_mesh_incidence_area_classification_and_volume(self):
        part = pm.read_step(PAD)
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
                rim_nodes = set()
                for key, owners in uses.items():
                    body, loop = owners[0]
                    xyz = [archive.points[n] for n in loop]
                    if len(owners) == 2 and owners[1][0] != body:
                        other = owners[1][1]
                        start = other.index(loop[0])
                        self.assertEqual(loop, tuple(other[(start-i) % 4] for i in range(4)))
                        self.assertTrue(all(z == 1. and 2. <= x <= 4. and 1. <= y <= 2. for x,y,z in xyz))
                        interface_areas.append(rectangle_area(xyz))
                        rim_nodes.update(n for n in loop if archive.points[n][0] in (2.,4.) or archive.points[n][1] in (1.,2.))
                    if skin.get(key) == host:
                        x, y, z = (sum(c)/4 for c in zip(*xyz))
                        self.assertEqual(z, 1.)
                        self.assertFalse(2. < x < 4. and 1. < y < 2.)
                        exposed_areas.append(rectangle_area(xyz))
                self.assertTrue(rim_nodes)
                self.assertTrue(all(archive.node_tags[n][0] in (0, 1) for n in rim_nodes))
                self.assertEqual(len(interface_areas), math.ceil(2/size) * math.ceil(1/size))
                self.assertEqual(hex_report["interface_quads"], len(interface_areas))
                self.assertAlmostEqual(hex_report["interface_area"], 2.)
                self.assertAlmostEqual(math.fsum(interface_areas), 2.)
                self.assertAlmostEqual(math.fsum(exposed_areas), 22.)

    def test_partial_face_rejects_unsupported_mapping_controls(self):
        part = pm.read_step(PAD)
        for options in (dict(divisions=(3, 2, 2)), dict(grading=(1, 1.2, 1)), dict(order=2)):
            with self.subTest(options=options), self.assertRaises(pm.MeshingError) as refused:
                part.mesh(.7, **MAPPED, **options)
            self.assertEqual(refused.exception.report["reason"], "unsupported_control")

    def test_shifted_step_occurrences_do_not_create_a_shared_interface(self):
        original = PAD.read_text(encoding="ascii")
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
