# SPDX-License-Identifier: MPL-2.0
"""Qualify pad-on-plate contact using the public STEP API and archived node IDs."""
from collections import Counter, defaultdict
from itertools import combinations
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

import paacs_mesh as pm
from sizing_data import read_archive

PAD = Path(__file__).resolve().parents[2] / "tests/fixtures/cad/engineering/contact_pad.step"
PADS = ((PAD, 2., 1.), (PAD.with_name("flush_edge_pad.step"), 0., 1.),
        (PAD.with_name("flush_corner_pad.step"), 4., 3.),
        (PAD.with_name("overhang_edge_pad.step"), 5., 1.),
        (PAD.with_name("overhang_corner_pad.step"), 5., 3.5))
MAPPED = dict(family="hex", method="mapped", assembly="conforming")
HEX_FACES = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
             (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
# Each contact identifies its lower and upper body by their distinct volumes,
# then gives the rectangle as (left, right, bottom, top, z), in millimetres.
MULTI_PADS = {
    "two_unequal_pads.step": ((40, 3, (1, 3, 1, 2.5, 1)), (40, 6, (4, 7, 2, 4, 1))),
    "three_body_stack.step": ((40, 12, (1, 5, 1, 4, 1)), (12, 3, (2, 4, 1.5, 3, 2))),
}


def rectangle_area(xyz):
    return math.dist(xyz[0], xyz[1]) * math.dist(xyz[0], xyz[3])


def hex_volume(points):
    """Sum the signed volumes of six tetrahedra along the Hex8 0–6 diagonal."""
    corners = [tuple(x - x0 for x, x0 in zip(p, points[0])) for p in points]
    x, y, z = corners[6]
    tetrahedra = []
    for i, j in ((1, 2), (2, 3), (3, 7), (7, 4), (4, 5), (5, 1)):
        ax, ay, az = corners[i]
        bx, by, bz = corners[j]
        tetrahedra.append((ay*bz - az*by)*x + (az*bx - ax*bz)*y + (ax*by - ay*bx)*z)
    return math.fsum(tetrahedra) / 6


def pad_footprint(x0, y0):
    # The plate is [0,6] x [0,4]. The pad measures 2 x 1 mm.
    return max(0., x0), min(6., x0 + 2.), max(0., y0), min(4., y0 + 1.)


class SavedHexMeshChecks(unittest.TestCase):
    def read_hex_incidence(self, archive):
        uses = defaultdict(list)
        skin = {}
        volume = Counter()
        body_nodes = defaultdict(set)
        for cell in archive.cells:
            if cell.dimension == 2:
                self.assertEqual(cell.kind, 4)  # Quad4
                key = tuple(sorted(cell.nodes))
                self.assertNotIn(key, skin)
                skin[key] = cell.tag
                continue
            self.assertEqual((cell.dimension, cell.kind), (3, 8))  # Hex8
            body_nodes[cell.tag].update(cell.nodes)
            points = [archive.points[n] for n in cell.nodes]
            volume[cell.tag] += hex_volume(points)
            for face in HEX_FACES:
                loop = tuple(cell.nodes[i] for i in face)
                uses[tuple(sorted(loop))].append((cell.tag, loop))
        self.assertEqual(set(skin), {key for key, owners in uses.items() if len(owners) == 1})
        self.assertTrue(all(len(owners) <= 2 for owners in uses.values()))
        return uses, skin, volume, body_nodes


class PartialFaceHexTests(SavedHexMeshChecks):
    def write_placed_pad(self, source, destination, dx=0., dy=0., dz=0.):
        original = source.read_text(encoding="ascii")
        # #20 is the pad occurrence's placement origin. Keep both B-reps intact.
        origin = "#20 = CARTESIAN_POINT('',(0.,0.,0.));"
        self.assertEqual(original.count(origin), 1)
        location = f"#20 = CARTESIAN_POINT('',({dx:.10f},{dy:.10f},{dz:.10f}));"
        destination.write_text(original.replace(origin, location), encoding="ascii")

    def test_pad_mesh_incidence_area_classification_and_volume(self):
        for path, x0, y0 in PADS:
            with self.subTest(step=path.name):
                self.check_pad_incidence(pm.read_step(path), x0, y0)

    def check_pad_incidence(self, part, x0, y0):
        left, right, bottom, top = pad_footprint(x0, y0)
        footprint_area = (right - left) * (top - bottom)
        bodies = sorted(part.inspect("bodies")["entities"], key=lambda body: body["volume"])
        pad_body, plate_body = (body["tag"] for body in bodies)
        plate_face, = part.select_faces(body=plate_body, normal=[0, 0, 1], expect=1)
        pad_face, = part.select_faces(body=pad_body, normal=[0, 0, -1], expect=1)
        mating_faces = {plate_body: plate_face, pad_body: pad_face}
        for size in (.7, .37, 10.):
            with self.subTest(size=size), tempfile.TemporaryDirectory() as directory:
                mesh = part.mesh(size, **MAPPED)
                self.assertTrue(mesh.audit(require_boundary=True)["valid"])
                path = Path(directory) / "pad.paacsmesh"
                mesh.write_archive(path)
                archive = read_archive(path)
                # Independently rebuild face incidence from Hex8 connectivity.
                uses, skin, volume, body_nodes = self.read_hex_incidence(archive)
                self.assertEqual(set(volume), set(part.body_tags))
                for actual, exact in zip(sorted(volume.values()), [2., 24.]):
                    self.assertAlmostEqual(actual, exact)
                hex_report = mesh.report["hex"]
                self.assertEqual(hex_report["interface_face_tags"], [mating_faces[tag] for tag in part.body_tags])
                exposed_tags = set(part.face_tags)
                if footprint_area == 2.:
                    exposed_tags.remove(pad_face)
                self.assertEqual(set(skin.values()), exposed_tags)
                interface_areas = []
                exposed_area = Counter()
                shared_nodes = set()
                rim_nodes = set()
                for key, owners in uses.items():
                    body, loop = owners[0]
                    xyz = [archive.points[n] for n in loop]
                    if len(owners) == 2 and owners[1][0] != body:
                        other = owners[1][1]
                        start = other.index(loop[0])
                        self.assertEqual(loop, tuple(other[(start-i) % 4] for i in range(4)))
                        self.assertTrue(all(z == 1. and left <= x <= right and bottom <= y <= top for x,y,z in xyz))
                        interface_areas.append(rectangle_area(xyz))
                        shared_nodes.update(loop)
                        rim_nodes.update(n for n in loop if archive.points[n][0] in (left, right)
                                         or archive.points[n][1] in (bottom, top))
                    elif key in skin:
                        xs, ys, zs = zip(*xyz)
                        if all(z == 1. for z in zs):
                            self.assertEqual(skin[key], mating_faces[body])
                            width = max(0., min(right, max(xs)) - max(left, min(xs)))
                            height = max(0., min(top, max(ys)) - max(bottom, min(ys)))
                            self.assertEqual(width * height, 0.)
                            exposed_area[body] += rectangle_area(xyz)
                        else:
                            self.assertNotIn(skin[key], (pad_face, plate_face))
                # Only the closed contact footprint may share any node IDs,
                # including nodes whose two cells meet only at an edge or corner.
                self.assertEqual(body_nodes[plate_body] & body_nodes[pad_body], shared_nodes)
                for nodes in body_nodes.values():
                    patch_nodes = {n for n in nodes if archive.points[n][2] == 1.
                                   and left <= archive.points[n][0] <= right
                                   and bottom <= archive.points[n][1] <= top}
                    self.assertEqual(patch_nodes, shared_nodes)
                self.assertTrue(rim_nodes)
                self.assertTrue(all(archive.node_tags[n][0] in (0, 1) for n in rim_nodes))
                nx, ny = math.ceil((right-left)/size), math.ceil((top-bottom)/size)
                self.assertEqual(len(interface_areas), nx * ny)
                self.assertEqual(len(shared_nodes), (nx+1) * (ny+1))
                self.assertEqual(hex_report["interface_quads"], len(interface_areas))
                self.assertAlmostEqual(hex_report["interface_area"], footprint_area)
                self.assertAlmostEqual(math.fsum(interface_areas), footprint_area)
                self.assertAlmostEqual(exposed_area[plate_body], 24. - footprint_area)
                self.assertAlmostEqual(exposed_area[pad_body], 2. - footprint_area)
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
        for path, x0, y0 in PADS:
            with self.subTest(step=path.name):
                left, right, bottom, top = pad_footprint(x0, y0)
                self.check_shifted_pad(path, (right - left) * (top - bottom))

    def check_shifted_pad(self, fixture, footprint_area):
        for offset, relation in ((.01, "disconnected"), (-.01, "material_overlap"),
                                 (1e-8, None), (-1e-8, None)):
            with self.subTest(offset=offset), tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / "shifted.step"
                self.write_placed_pad(fixture, path, dz=offset)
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
                self.assertAlmostEqual(cad["overlap_mm3"], footprint_area * max(0., -offset), delta=1e-14)

    def test_line_and_point_contacts_do_not_join(self):
        # Move the flush-edge pad along the plate, leaving its bottom at z=1.
        for x, y, relation in ((-2., 0., "edge_contact"), (-2., -2., "point_contact"), (-2.3, -2.4, "gap")):
            with self.subTest(x=x, y=y), tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / "placed.step"
                self.write_placed_pad(PAD.with_name("flush_edge_pad.step"), path, dx=x, dy=y)
                with self.assertRaises(pm.MeshingError) as refusal:
                    pm.read_step(path).mesh(.7, **MAPPED)
                self.assertEqual(refusal.exception.report["reason"], "unresolved_body_interface")
                cad = refusal.exception.report["hex"]["cad_interface"]
                self.assertEqual(cad["relation"], relation)
                self.assertAlmostEqual(cad["gap_mm"], .5 if relation == "gap" else 0.)
                self.assertEqual(cad["overlap_mm3"], 0.)

    def test_low_edge_overhang_shares_the_clipped_patch(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "low_edge.step"
            self.write_placed_pad(PAD.with_name("flush_edge_pad.step"), path, dx=-.25)
            self.check_pad_incidence(pm.read_step(path), -.25, 1.)


class MultiBodyHexTests(SavedHexMeshChecks):
    def check_saved_contacts(self, part, contacts, size, destination):
        mesh = part.mesh(size, **MAPPED)
        mesh.write_archive(destination)
        archive = read_archive(destination)
        # Match each solid using its imported material volume, independent of STEP traversal order.
        bodies = part.inspect("bodies")["entities"]
        self.assertEqual(len(bodies), 3)
        tags = {}
        for volume in {volume for lower, upper, _ in contacts for volume in (lower, upper)}:
            tag, = (body["tag"] for body in bodies if math.isclose(body["volume"], volume))
            tags[volume] = tag

        faces, _, volumes, body_nodes = self.read_hex_incidence(archive)
        self.assertEqual(set(body_nodes), set(tags.values()))
        for volume, tag in tags.items():
            self.assertAlmostEqual(volumes[tag], volume)
        interfaces = defaultdict(list)
        for uses in faces.values():
            if len(uses) == 2 and uses[0][0] != uses[1][0]:
                (a, loop), (b, other) = uses
                start = other.index(loop[0])
                self.assertEqual(loop, tuple(other[(start-i) % 4] for i in range(4)))
                interfaces[tuple(sorted((a, b)))].append(loop)

        saved = pm.audit_archive(destination, require_boundary=True, interfaces=True)
        self.assertTrue(saved["valid"])
        self.assertEqual(mesh.audit(interfaces=True)["interfaces"], saved["interfaces"])
        expected = {tuple(sorted((tags[lower], tags[upper]))) for lower, upper, _ in contacts}
        self.assertEqual(set(interfaces), expected)
        report = mesh.report["hex"]
        live_rows = report["interfaces"]
        saved_rows = saved["interfaces"]
        for rows in (live_rows, saved_rows):
            self.assertCountEqual([tuple(sorted(row["body_tags"])) for row in rows], expected)
        all_loops = [loop for loops in interfaces.values() for loop in loops]
        self.assertEqual(report["interface_quads"], len(all_loops))
        self.assertEqual(report["interface_corner_nodes"], len({n for loop in all_loops for n in loop}))
        self.assertAlmostEqual(report["interface_area"], math.fsum(row["area"] for row in saved_rows))
        for a, b in combinations(sorted(body_nodes), 2):
            if (a, b) not in expected:
                self.assertFalse(body_nodes[a] & body_nodes[b], "Separated bodies share node IDs")

        for lower, upper, (left, right, bottom, top, z) in contacts:
            a, b = tags[lower], tags[upper]
            pair = tuple(sorted((a, b)))
            loops = interfaces[pair]
            nodes = {node for loop in loops for node in loop}
            self.assertEqual(nodes, body_nodes[a] & body_nodes[b])
            for tag in pair:
                on_patch = {node for node in body_nodes[tag]
                            if archive.points[node][2] == z and left <= archive.points[node][0] <= right
                            and bottom <= archive.points[node][1] <= top}
                self.assertEqual(nodes, on_patch)
            area = math.fsum(rectangle_area([archive.points[n] for n in loop]) for loop in loops)
            self.assertAlmostEqual(area, (right-left) * (top-bottom))
            row, = (row for row in saved_rows if tuple(sorted(row["body_tags"])) == pair)
            self.assertEqual((row["shared_faces"], row["opposite_faces"]), (len(loops), len(loops)))
            self.assertEqual(row["shared_nodes"], len(nodes))
            self.assertAlmostEqual(row["area"], area)
            live, = (row for row in live_rows if tuple(sorted(row["body_tags"])) == pair)
            lower_face, = part.select_faces(body=a, normal=[0, 0, 1], expect=1)
            upper_face, = part.select_faces(body=b, normal=[0, 0, -1], expect=1)
            self.assertEqual(dict(zip(live["body_tags"], live["face_tags"])), {a: lower_face, b: upper_face})
            self.assertEqual((live["shared_quads"], live["shared_nodes"]), (len(loops), len(nodes)))
            self.assertAlmostEqual(live["area"], area)

    def test_unequal_pads_and_stack_share_only_their_contact_rectangles(self):
        for fixture, contacts in MULTI_PADS.items():
            part = pm.read_step(PAD.with_name(fixture))
            for size in (.7, 10.):
                with self.subTest(fixture=fixture, size=size), tempfile.TemporaryDirectory() as directory:
                    self.check_saved_contacts(part, contacts, size, Path(directory) / "assembly.paacsmesh")

    def test_displaced_third_body_refuses_the_conforming_assembly(self):
        for fixture, contacts in MULTI_PADS.items():
            source = PAD.with_name(fixture).read_text(encoding="ascii")
            # STEP occurrence #24 belongs to the second pad or the cap.
            origin = "#24 = CARTESIAN_POINT('',(0.,0.,0.));"
            self.assertEqual(source.count(origin), 1)
            for dz in (.01, -.01, 1e-8, -1e-8):
                with self.subTest(fixture=fixture, dz=dz), tempfile.TemporaryDirectory() as directory:
                    path = Path(directory) / fixture
                    moved = f"#24 = CARTESIAN_POINT('',(0.,0.,{dz:.10f}));"
                    path.write_text(source.replace(origin, moved), encoding="ascii")
                    part = pm.read_step(path)
                    if abs(dz) == .01:
                        relations = part.body_relations(list(combinations(part.body_tags, 2)))["pairs"]
                        self.assertCountEqual([row["relation"] for row in relations], [
                            "face_contact", "disconnected", "disconnected" if dz > 0 else "material_overlap"])
                    with self.assertRaises(pm.MeshingError) as refused:
                        part.mesh(.7, **MAPPED)
                    self.assertEqual(refused.exception.report["reason"], "unresolved_body_interface")
                    report = refused.exception.report["hex"]
                    self.assertEqual(report["interfaces"], [])
                    self.assertEqual(report["interface_quads"], 0)
                    lower, upper, (left, right, bottom, top, _) = contacts[-1]
                    expected_pair = [body["tag"] for body in part.inspect("bodies")["entities"]
                                     if any(math.isclose(body["volume"], v) for v in (lower, upper))]
                    measured = report["cad_interface"]
                    self.assertCountEqual(measured["body_tags"], expected_pair)
                    self.assertEqual(measured["relation"], "gap" if dz > 0 else "material_overlap")
                    self.assertAlmostEqual(measured["gap_mm"], max(dz, 0.), delta=1e-14)
                    self.assertAlmostEqual(measured["overlap_mm3"], (right-left)*(top-bottom)*max(-dz, 0.),
                                           delta=1e-14)

    def test_reordered_unequal_pads(self):
        fixture = "two_unequal_pads.step"
        source = PAD.with_name(fixture).read_text(encoding="ascii")
        # The three occurrences all have identity placements. Reverse their
        # shell references to put the large pad first and the plate last.
        shell = r"MANIFOLD_SOLID_BREP\('',(#\d+)\)"
        shells = re.findall(shell, source)
        self.assertEqual(len(shells), 3)
        reverse_shells = iter(reversed(shells))
        reordered = re.sub(shell, lambda _: f"MANIFOLD_SOLID_BREP('',{next(reverse_shells)})", source)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / fixture
            path.write_text(reordered, encoding="ascii")
            part = pm.read_step(path)
            ordered = sorted(part.inspect("bodies")["entities"], key=lambda b: b["tag"])
            self.assertEqual([round(body["volume"]) for body in ordered], [6, 3, 40])
            self.check_saved_contacts(part, MULTI_PADS[fixture], .7, path.with_suffix(".paacsmesh"))

    def test_triple_line_counts_distinct_nodes_once(self):
        # Shift the large pad against the side of the small one. The two
        # horizontal patches and one vertical patch now share a single line.
        fixture = "two_unequal_pads.step"
        source = PAD.with_name(fixture).read_text(encoding="ascii")
        origin = "#24 = CARTESIAN_POINT('',(0.,0.,0.));"
        self.assertEqual(source.count(origin), 1)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / fixture
            path.write_text(source.replace(origin, "#24 = CARTESIAN_POINT('',(-1.,0.,0.));"), encoding="ascii")
            mesh = pm.read_step(path).mesh(.7, **MAPPED)
            saved = path.with_suffix(".paacsmesh")
            mesh.write_archive(saved)
            archive = read_archive(saved)
            _, _, _, body_nodes = self.read_hex_incidence(archive)
            triple_nodes = set.intersection(*body_nodes.values())
            self.assertEqual({archive.points[n] for n in triple_nodes}, {(3., 2., 1.), (3., 2.5, 1.)})
            shared = [a & b for a, b in combinations(body_nodes.values(), 2)]
            audit = pm.audit_archive(saved, require_boundary=True, interfaces=True)
            self.assertTrue(audit["valid"])
            rows = audit["interfaces"]
            self.assertEqual(len(rows), 3)
            for area, expected in zip(sorted(row["area"] for row in rows), (.5, 3., 6.)):
                self.assertAlmostEqual(area, expected)
            for row in rows:
                a, b = row["body_tags"]
                self.assertEqual(row["shared_nodes"], len(body_nodes[a] & body_nodes[b]))
            count = mesh.report["hex"]["interface_corner_nodes"]
            self.assertEqual(count, len(set.union(*shared)))
            self.assertEqual(sum(row["shared_nodes"] for row in rows) - count, 2 * len(triple_nodes))
