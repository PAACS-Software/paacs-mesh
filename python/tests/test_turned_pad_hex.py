# SPDX-License-Identifier: MPL-2.0
"""Measure contact and exposed CAD faces in saved, independently rotated pad meshes."""
from collections import Counter
import math
from pathlib import Path
import tempfile

import paacs_mesh as pm
from sizing_data import read_archive
from test_partial_face_hex import MAPPED, PAD, SavedHexMeshChecks


# A 2 x 1 mm rectangle turned by atan(3/4) on a 6 x 4 mm plate.
# At x=4.8 the plate clips one triangular corner, with legs 1/2 and 2/3 mm.
CASES = (
    ("turned_supported_pad.step", 2., 2.),
    ("turned_overhanging_pad.step", 4.8, 11/6),
)


def area_xy(polygon):
    return abs(math.fsum(p[0]*q[1] - q[0]*p[1]
                         for p, q in zip(polygon, polygon[1:] + polygon[:1]))) / 2


def overlap_halfplanes(x0):
    # Signed distance inside each plate and pad edge. Inverse-rotate the
    # horizontal coordinate to test membership in the pad's original rectangle.
    return (lambda x, y: x, lambda x, y: 6 - x,
            lambda x, y: y, lambda x, y: 4 - y,
            lambda x, y: .8*(x-x0) + .6*(y-1), lambda x, y: 2 - .8*(x-x0) - .6*(y-1),
            lambda x, y: -.6*(x-x0) + .8*(y-1), lambda x, y: 1 + .6*(x-x0) - .8*(y-1))


def clipped_area(points, planes):
    """Clip a mesh face independently against the eight analytic half-planes."""
    polygon = [p[:2] for p in points]
    for distance in planes:
        clipped = []
        for p, q in zip(polygon, polygon[1:] + polygon[:1]):
            a, b = distance(*p), distance(*q)
            if a >= 0:
                clipped.append(p)
            if (a < 0) != (b < 0):
                t = a / (a-b)
                clipped.append(tuple(x + t*(y-x) for x, y in zip(p, q)))
        polygon = clipped
    return area_xy(polygon)


class TurnedPadHexTests(SavedHexMeshChecks):
    def test_only_overlap_shares_nodes_and_faces(self):
        for name, x0, area in CASES:
            part = pm.read_step(PAD.with_name(name))
            relation, = part.body_relations([part.body_tags])["pairs"]
            self.assertEqual(relation["relation"], "face_contact")
            self.assertAlmostEqual(relation["native_contact_area"], area, delta=1e-9)
            for size in (.7, 10.):
                with self.subTest(fixture=name, size=size), tempfile.TemporaryDirectory() as directory:
                    mesh = part.mesh(size, **MAPPED)
                    dest = Path(directory) / "pad.paacsmesh"
                    mesh.write_archive(dest)
                    self.check_overlap(part, mesh, dest, x0, area)

    def check_overlap(self, part, mesh, path, x0, area):
        archive = read_archive(path)
        uses, skin, volumes, body_nodes = self.read_hex_incidence(archive)
        pad, plate = sorted(part.body_tags, key=volumes.__getitem__)
        self.assertAlmostEqual(volumes[pad], 2., delta=1e-9)
        self.assertAlmostEqual(volumes[plate], 24., delta=1e-9)
        quality = mesh.report["quality"]
        self.assertEqual(quality["inverted_cells"], 0)
        self.assertGreater(quality["minimum"], 0)

        top, = part.select_faces(body=plate, normal=(0, 0, 1), expect=1)
        bottom, = part.select_faces(body=pad, normal=(0, 0, -1), expect=1)
        mating = {plate: top, pad: bottom}
        self.assertEqual(set(skin.values()), set(part.face_tags) - ({bottom} if area == 2. else set()))
        cad_faces = {face["tag"]: face for face in part.inspect("faces")["entities"]}
        planes = overlap_halfplanes(x0)
        exposed, patch_areas, shared = Counter(), [], set()
        for key, owners in uses.items():
            body, loop = owners[0]
            points = [archive.points[n] for n in loop]
            coplanar = all(abs(p[2] - 1) < 1e-10 for p in points)
            if key in skin:
                face = cad_faces[skin[key]]
                self.assertEqual(face["owners"][0]["body_tag"], body)
                for point in points:
                    offset = (x-c for x, c in zip(point, face["area_centroid"]))
                    self.assertLess(abs(sum(d*n for d, n in zip(offset, face["normal"]))), 1e-9)
            if len(owners) == 2 and owners[1][0] != body:
                self.assertTrue(coplanar)
                self.assertTrue(all(distance(x, y) >= -1e-10 for x, y, _ in points for distance in planes))
                other = owners[1][1]
                start = other.index(loop[0])
                self.assertEqual(loop, tuple(other[(start-i) % 4] for i in range(4)))
                patch_areas.append(area_xy(points))
                shared.update(loop)
            elif key in skin and coplanar:
                self.assertEqual(skin[key], mating[body])
                self.assertLess(clipped_area(points, planes), 1e-10)
                exposed[body] += area_xy(points)
            elif key in skin:
                self.assertNotIn(skin[key], mating.values())

        self.assertAlmostEqual(math.fsum(patch_areas), area, delta=1e-9)
        self.assertAlmostEqual(exposed[plate], 24-area, delta=1e-9)
        self.assertAlmostEqual(exposed[pad], 2-area, delta=1e-9)
        self.assertEqual(body_nodes[plate] & body_nodes[pad], shared)
        for nodes in body_nodes.values():
            on_patch = {i for i in nodes if abs(archive.points[i][2]-1) < 1e-10 and
                        all(distance(*archive.points[i][:2]) >= -1e-10 for distance in planes)}
            self.assertEqual(on_patch, shared)

        live, = mesh.report["hex"]["interfaces"]
        self.assertEqual(dict(zip(live["body_tags"], live["face_tags"])), mating)
        self.assertEqual((live["shared_quads"], live["shared_nodes"]), (len(patch_areas), len(shared)))
        self.assertAlmostEqual(live["area"], area, delta=1e-9)
        saved = pm.audit_archive(path, interfaces=True, require_boundary=True)
        self.assertTrue(saved["valid"])
        row, = saved["interfaces"]
        self.assertEqual(row["body_tags"], sorted(part.body_tags))
        self.assertEqual((row["shared_faces"], row["opposite_faces"]), (len(patch_areas), len(patch_areas)))
        self.assertEqual(row["shared_nodes"], len(shared))
        self.assertAlmostEqual(row["area"], area, delta=1e-9)

    def test_turned_pad_gap_and_penetration(self):
        for name, _, area in CASES:
            source = PAD.with_name(name).read_text(encoding="ascii")
            # Only the pad occurrence moves. The B-reps of both solids stay intact.
            origin = "#20 = CARTESIAN_POINT('',(0.,0.,0.));"
            self.assertEqual(source.count(origin), 1)
            for offset in (.01, -.01, 1e-8, -1e-8, 1e-11, -1e-11):
                with self.subTest(fixture=name, offset=offset), tempfile.TemporaryDirectory() as directory:
                    path = Path(directory) / name
                    replacement = f"#20 = CARTESIAN_POINT('',(0.,0.,{offset:.12f}));"
                    path.write_text(source.replace(origin, replacement), encoding="ascii")
                    part = pm.read_step(path)
                    with self.assertRaises(pm.MeshingError) as refused:
                        part.mesh(.7, **MAPPED)
                    self.assertEqual(refused.exception.report["reason"], "unresolved_body_interface")
                    report = refused.exception.report["hex"]
                    self.assertEqual(report["interfaces"], [])
                    cad = report["cad_interface"]
                    self.assertCountEqual(cad["body_tags"], part.body_tags)
                    self.assertEqual(cad["relation"], "gap" if offset > 0 else "material_overlap")
                    self.assertAlmostEqual(cad["gap_mm"], max(offset, 0.), delta=1e-12)
                    self.assertAlmostEqual(cad["overlap_mm3"], area * max(-offset, 0.), delta=1e-12)

    def test_turned_pad_uses_automatic_linear_hex_controls(self):
        part = pm.read_step(PAD.with_name(CASES[1][0]))
        for options in (dict(divisions=(2, 2, 2)), dict(grading=(1, 1.5, 1)), dict(order=2)):
            with self.subTest(options=options), self.assertRaises(pm.MeshingError) as refused:
                part.mesh(.7, **MAPPED, **options)
            self.assertEqual(refused.exception.report["reason"], "unsupported_control")

    def test_turned_pad_respects_required_quality(self):
        part = pm.read_step(PAD.with_name(CASES[1][0]))
        minimum = part.mesh(.7, **MAPPED).report["quality"]["minimum"]
        self.assertTrue(0 < minimum < 1)
        accepted = part.mesh(.7, minimum_quality=.9*minimum, **MAPPED)
        self.assertGreaterEqual(accepted.report["quality"]["minimum"], .9*minimum)
        with self.assertRaises(pm.MeshingError) as refused:
            part.mesh(.7, minimum_quality=(1+minimum)/2, **MAPPED)
        self.assertEqual(refused.exception.reason, "quality_requirement_not_met")
        self.assertFalse(refused.exception.report["mesh_published"])
