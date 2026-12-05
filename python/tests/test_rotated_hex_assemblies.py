# SPDX-License-Identifier: MPL-2.0
"""Compare the same physical Hex8 assemblies before and after rigid rotation."""
from collections import Counter, defaultdict
from itertools import combinations
import math
from pathlib import Path
import tempfile
import unittest

import paacs_mesh as pm
from sizing_data import read_archive
from test_partial_face_hex import MAPPED, MULTI_PADS, PAD, HEX_FACES, rectangle_area


PIVOT = (2., -3., 5.)
AXIS = tuple(x / math.sqrt(14) for x in (1., 2., -3.))
ANGLE = .61


def rotate(v, axis=AXIS, angle=ANGLE):
    """Rodrigues rotation of a free vector."""
    cross = (axis[1]*v[2] - axis[2]*v[1], axis[2]*v[0] - axis[0]*v[2], axis[0]*v[1] - axis[1]*v[0])
    dot = sum(a*x for a, x in zip(axis, v))
    return tuple(x*math.cos(angle) + t*math.sin(angle) + a*dot*(1-math.cos(angle))
                 for x, t, a in zip(v, cross, axis))


def original_point(point):
    vector = tuple(x-p for x, p in zip(point, PIVOT))
    return tuple(x+p for x, p in zip(rotate(vector, angle=-ANGLE), PIVOT))


def step_vector(vector):
    return ",".join(f"{x:.16E}" for x in vector)


class RotatedAssemblyTests(unittest.TestCase):
    def archive_measurements(self, part, size, path, rotated, contacts):
        mesh = part.mesh(size, **MAPPED)
        mesh.write_archive(path)
        archive = read_archive(path)
        saved = pm.audit_archive(path, require_boundary=True, interfaces=True)
        self.assertTrue(saved["valid"])
        bodies = {b["tag"]: round(b["volume"]) for b in part.inspect("bodies")["entities"]}
        expected = {frozenset((lower, upper)): (r-l)*(t-b)
                    for lower, upper, (l, r, b, t, _) in contacts}
        # Compare connectivity by physical position, independent of node numbering
        # and the element's choice of local axes. Both inputs have unique nodes.
        points = [original_point(p) if rotated else p for p in archive.points]
        keys = [tuple(round(x, 8) for x in p) for p in points]
        self.assertEqual(len(set(keys)), len(points))
        body_nodes = defaultdict(set)
        uses = defaultdict(list)
        cells = Counter()
        for cell in archive.cells:
            owner = bodies[cell.tag] if cell.dimension == 3 else cell.tag
            cells[cell.kind, owner, tuple(sorted(keys[i] for i in cell.nodes))] += 1
            if cell.dimension != 3:
                continue
            self.assertEqual(cell.kind, 8)
            body = bodies[cell.tag]
            body_nodes[body].update(cell.nodes)
            for face in HEX_FACES:
                loop = tuple(cell.nodes[j] for j in face)
                uses[tuple(sorted(loop))].append((body, loop))
        pairs = defaultdict(list)
        for owners in uses.values():
            if len(owners) == 2 and owners[0][0] != owners[1][0]:
                (a, loop), (b, other) = owners
                start = other.index(loop[0])
                self.assertEqual(loop, tuple(other[(start-i) % 4] for i in range(4)))
                pairs[frozenset((a, b))].append(loop)
        self.assertEqual(set(pairs), set(expected))
        report = mesh.report
        for rows in (report["hex"]["interfaces"], saved["interfaces"]):
            self.assertCountEqual([frozenset(bodies[t] for t in row["body_tags"]) for row in rows], expected.keys())
            for row in rows:
                pair = frozenset(bodies[t] for t in row["body_tags"])
                loops = pairs[pair]
                self.assertAlmostEqual(row["area"], expected[pair], delta=1e-9)
                self.assertEqual(row.get("shared_quads", row.get("shared_faces")), len(loops))
                self.assertEqual(row["shared_nodes"], len({i for loop in loops for i in loop}))
        shared_faces = {}
        for a, b in combinations(body_nodes, 2):
            pair = frozenset((a, b))
            loops = pairs.get(pair, [])
            self.assertEqual(body_nodes[a] & body_nodes[b], {i for loop in loops for i in loop})
            area = math.fsum(rectangle_area([archive.points[i] for i in loop]) for loop in loops)
            self.assertAlmostEqual(area, expected.get(pair, 0.), delta=1e-9)
            shared_faces[pair] = {tuple(sorted(keys[i] for i in loop)) for loop in loops}
        return dict(zip(keys, points)), cells, shared_faces, report["quality"]

    def test_oblique_placements_preserve_mesh_and_quality(self):
        for name, contacts in MULTI_PADS.items():
            reference = pm.read_step(PAD.with_name(name))
            placed = pm.read_step(PAD.with_name("rotated_" + name))
            for size in (.5, .7, 10.):
                with self.subTest(fixture=name, size=size), tempfile.TemporaryDirectory() as directory:
                    output = Path(directory)
                    points, cells, faces, quality = self.archive_measurements(
                        reference, size, output / "base.paacsmesh", False, contacts)
                    placed_points, placed_cells, placed_faces, placed_quality = self.archive_measurements(
                        placed, size, output / "rotated.paacsmesh", True, contacts)
                    self.assertEqual(points.keys(), placed_points.keys())
                    self.assertLess(max(math.dist(p, placed_points[k]) for k, p in points.items()), 1e-9)
                    self.assertEqual(cells, placed_cells)  # all Hex8 cells and all CAD-tagged exterior quads
                    self.assertEqual(faces, placed_faces)  # body-pair connectivity on each interface
                    for result in (quality, placed_quality):
                        self.assertEqual(result["inverted_cells"], 0)
                        self.assertGreater(result["minimum"], 0)
                    for metric in ("minimum", "percentile_1", "percentile_5", "median", "mean",
                                   "minimum_volume", "total_volume"):
                        self.assertAlmostEqual(quality[metric], placed_quality[metric], delta=1e-9, msg=metric)

    def test_oblique_gap_and_penetration(self):
        normal = rotate((0., 0., 1.))
        for name, contacts in MULTI_PADS.items():
            lower, upper, (left, right, bottom, top, _) = contacts[-1]
            source = PAD.with_name("rotated_" + name).read_text(encoding="ascii")
            origin = "#24 = CARTESIAN_POINT('',(0.,0.,0.));"
            self.assertEqual(source.count(origin), 1)
            for offset in (.01, -.01, 1e-8, -1e-8, 1e-11, -1e-11):
                with self.subTest(fixture=name, offset=offset), tempfile.TemporaryDirectory() as directory:
                    point = step_vector(tuple(offset*v for v in normal))
                    path = Path(directory) / name
                    path.write_text(source.replace(origin, f"#24 = CARTESIAN_POINT('',({point}));"), encoding="ascii")
                    part = pm.read_step(path)
                    with self.assertRaises(pm.MeshingError) as refused:
                        part.mesh(.7, **MAPPED)
                    self.assertEqual(refused.exception.report["reason"], "unresolved_body_interface")
                    report = refused.exception.report["hex"]
                    self.assertEqual(report["interfaces"], [])
                    cad = report["cad_interface"]
                    volumes = {b["tag"]: round(b["volume"]) for b in part.inspect("bodies")["entities"]}
                    self.assertCountEqual([volumes[t] for t in cad["body_tags"]], (lower, upper))
                    self.assertEqual(cad["relation"], "gap" if offset > 0 else "material_overlap")
                    self.assertAlmostEqual(cad["gap_mm"], max(offset, 0.), delta=2e-11)
                    self.assertAlmostEqual(cad["overlap_mm3"], (right-left)*(top-bottom)*max(-offset, 0.),
                                           delta=1e-10)

    def test_one_turned_pad_on_an_obliquely_placed_plate(self):
        # Rotate one pad around the plate normal, leaving the other pad aligned.
        source = PAD.with_name("rotated_two_unequal_pads.step").read_text(encoding="ascii")
        normal = rotate((0., 0., 1.))
        for tag, old, v in ((25, "0.,0.,1.", (0., 0., 1.)), (26, "1.,0.,-0.", (1., 0., 0.))):
            direction = f"#{tag} = DIRECTION('',({old}));"
            self.assertEqual(source.count(direction), 1)
            new = step_vector(rotate(v, normal, .02))
            source = source.replace(direction, f"#{tag} = DIRECTION('',({new}));")
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "skew.step"
            path.write_text(source, encoding="ascii")
            part = pm.read_step(path)
            by_volume = {round(b["volume"]): b["tag"] for b in part.inspect("bodies")["entities"]}
            plate, aligned, turned = (by_volume[v] for v in (40, 3, 6))
            expected = {frozenset((plate, aligned)): 3., frozenset((plate, turned)): 6.}
            mesh = part.mesh(.7, **MAPPED)
            self.assertGreater(mesh.report["quality"]["minimum"], 0)
            self.assertEqual(mesh.report["quality"]["inverted_cells"], 0)
            saved_path = Path(directory) / "mixed.paacsmesh"
            mesh.write_archive(saved_path)
            saved = pm.audit_archive(saved_path, require_boundary=True, interfaces=True)
            self.assertTrue(saved["valid"])
            for rows in (mesh.report["hex"]["interfaces"], saved["interfaces"]):
                self.assertCountEqual([frozenset(row["body_tags"]) for row in rows], expected.keys())
                for row in rows:
                    self.assertAlmostEqual(row["area"], expected[frozenset(row["body_tags"])], delta=1e-9)
            nodes = defaultdict(set)
            for cell in read_archive(saved_path).cells:
                if cell.dimension == 3:
                    self.assertEqual(cell.kind, 8)
                    nodes[cell.tag].update(cell.nodes)
            self.assertTrue(nodes[aligned].isdisjoint(nodes[turned]))
