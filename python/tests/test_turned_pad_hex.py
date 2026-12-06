# SPDX-License-Identifier: MPL-2.0
"""Measure contact and exposed CAD faces in saved, independently rotated pad meshes."""
from collections import Counter, defaultdict
from itertools import combinations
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


def overlap_halfplanes(x0, y0=1., depth=1., cosine=.8, sine=.6, plate=(6., 4.)):
    # Signed distance inside each plate and pad edge. Inverse-rotate the
    # horizontal coordinate to test membership in the pad's original rectangle.
    def along(x, y):
        return cosine*(x-x0) + sine*(y-y0)

    def across(x, y):
        return -sine*(x-x0) + cosine*(y-y0)

    return (lambda x, y: x, lambda x, y: plate[0] - x,
            lambda x, y: y, lambda x, y: plate[1] - y,
            along, lambda x, y: 2 - along(x, y), across, lambda x, y: depth - across(x, y))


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
                    self.check_overlaps(part, mesh, dest, 24., {2.: (area, overlap_halfplanes(x0))})

    def test_two_differently_turned_pads_share_only_their_plate_patches(self):
        part = pm.read_step(PAD.with_name("two_turned_pads.step"))
        self.check_two_pads(part, (.7, 10.), .8, -.6)

    def test_two_pad_angles_with_unequal_magnitudes(self):
        # Change the supported pad's long axis from (4/5, -3/5) to (12/13, -5/13).
        # Rotation through (cos, sin) = (63/65, 16/65) about its base corner
        # (1, 2) requires an occurrence translation of (34/65, -12/65).
        source = PAD.with_name("two_turned_pads.step").read_text(encoding="ascii")
        origin = "#20 = CARTESIAN_POINT('',(0.,0.,0.));"
        direction = "#22 = DIRECTION('',(1.,0.,-0.));"
        self.assertEqual(source.count(origin), 1)
        self.assertEqual(source.count(direction), 1)
        source = source.replace(origin, f"#20 = CARTESIAN_POINT('',({34/65:.16E},{-12/65:.16E},0.));")
        source = source.replace(direction, "#22 = DIRECTION('',(63.,16.,0.));")
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "unequal-angles.step"
            path.write_text(source, encoding="ascii")
            self.check_two_pads(pm.read_step(path), (.7,), 12/13, -5/13)

    def check_two_pads(self, part, sizes, cosine, sine):
        by_volume = {round(b["volume"]): b["tag"] for b in part.inspect("bodies")["entities"]}
        plate, supported, overhang = (by_volume[v] for v in (40, 3, 2))
        pairs = [(plate, supported), (plate, overhang), (supported, overhang)]
        relations = part.body_relations(pairs)["pairs"]
        by_pair = {frozenset((r["first_body_tag"], r["second_body_tag"])): r for r in relations}
        for pair, area in zip(pairs[:2], (3., 11/6)):
            relation = by_pair[frozenset(pair)]
            self.assertEqual(relation["relation"], "face_contact")
            self.assertAlmostEqual(relation["native_contact_area"], area, delta=1e-9)
        self.assertEqual(by_pair[frozenset((supported, overhang))]["relation"], "disconnected")
        plate_size = (8., 5.)
        specs = {3.: (3., overlap_halfplanes(1., 2., depth=1.5, cosine=cosine, sine=sine, plate=plate_size)),
                 2.: (11/6, overlap_halfplanes(6.8, plate=plate_size))}
        for size in sizes:
            with self.subTest(size=size), tempfile.TemporaryDirectory() as directory:
                mesh = part.mesh(size, **MAPPED)
                path = Path(directory) / "two-pads.paacsmesh"
                mesh.write_archive(path)
                self.check_overlaps(part, mesh, path, 40., specs)
                if size == .7:
                    # The original straight subdivision gave 0.0882 for
                    # opposite angles and 0.0448 for the unequal angles.
                    self.assertGreater(mesh.report["quality"]["minimum"], .14)

    def check_overlaps(self, part, mesh, path, plate_area, pad_specs):
        # The three solids are one millimetre thick, so their distinct volumes
        # identify them even when the reader assigns different body tags.
        archive = read_archive(path)
        uses, skin, volumes, body_nodes = self.read_hex_incidence(archive)
        by_volume = {round(volumes[tag]): tag for tag in part.body_tags}
        self.assertEqual(set(by_volume), set(pad_specs) | {plate_area})
        for expected, tag in by_volume.items():
            self.assertAlmostEqual(volumes[tag], expected, delta=1e-9)
        plate = by_volume[plate_area]
        pads = {by_volume[v]: spec for v, spec in pad_specs.items()}
        quality = mesh.report["quality"]
        self.assertEqual(quality["inverted_cells"], 0)
        self.assertGreater(quality["minimum"], 0)

        top, = part.select_faces(body=plate, normal=(0, 0, 1), expect=1)
        mating = {plate: top}
        expected_skin = set(part.face_tags)
        for pad, (area, _) in pads.items():
            mating[pad], = part.select_faces(body=pad, normal=(0, 0, -1), expect=1)
            if math.isclose(area, volumes[pad]):
                expected_skin.remove(mating[pad])
        self.assertEqual(set(skin.values()), expected_skin)
        cad_faces = {face["tag"]: face for face in part.inspect("faces")["entities"]}
        exposed, patch_areas, shared = Counter(), defaultdict(list), defaultdict(set)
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
                pair = {body, owners[1][0]}
                self.assertIn(plate, pair)
                pad, = pair - {plate}
                _, planes = pads[pad]
                self.assertTrue(coplanar)
                self.assertTrue(all(distance(x, y) >= -1e-10 for x, y, _ in points for distance in planes))
                other = owners[1][1]
                start = other.index(loop[0])
                self.assertEqual(loop, tuple(other[(start-i) % 4] for i in range(4)))
                patch_areas[pad].append(area_xy(points))
                shared[pad].update(loop)
            elif key in skin and coplanar:
                self.assertEqual(skin[key], mating[body])
                for _, planes in pads.values():
                    self.assertLess(clipped_area(points, planes), 1e-10)
                exposed[body] += area_xy(points)
            elif key in skin:
                self.assertNotIn(skin[key], mating.values())

        for a, b in combinations(pads, 2):
            self.assertTrue(body_nodes[a].isdisjoint(body_nodes[b]))
        total_area = sum(area for area, _ in pads.values())
        self.assertAlmostEqual(exposed[plate], plate_area-total_area, delta=1e-9)
        saved = pm.audit_archive(path, interfaces=True, require_boundary=True)
        self.assertTrue(saved["valid"])
        for rows in (mesh.report["hex"]["interfaces"], saved["interfaces"]):
            self.assertCountEqual([set(row["body_tags"]) for row in rows], [{plate, pad} for pad in pads])
            for row in rows:
                pad, = set(row["body_tags"]) - {plate}
                area, _ = pads[pad]
                self.assertAlmostEqual(row["area"], area, delta=1e-9)
                self.assertEqual(row["shared_nodes"], len(shared[pad]))
                if "shared_quads" in row:
                    self.assertEqual(row["shared_quads"], len(patch_areas[pad]))
                    self.assertEqual(row["face_tags"], [mating[t] for t in row["body_tags"]])
                else:
                    self.assertEqual(row["shared_faces"], len(patch_areas[pad]))
                    self.assertEqual(row["opposite_faces"], len(patch_areas[pad]))
        for pad, (area, planes) in pads.items():
            self.assertAlmostEqual(math.fsum(patch_areas[pad]), area, delta=1e-9)
            self.assertAlmostEqual(exposed[pad], volumes[pad]-area, delta=1e-9)
            self.assertEqual(body_nodes[plate] & body_nodes[pad], shared[pad])
            for nodes in (body_nodes[plate], body_nodes[pad]):
                on_patch = {i for i in nodes if abs(archive.points[i][2]-1) < 1e-10 and
                            all(distance(*archive.points[i][:2]) >= -1e-10 for distance in planes)}
                self.assertEqual(on_patch, shared[pad])

    def test_turned_pad_gap_and_penetration(self):
        placements = [(name, 20, area, {24, 2}) for name, _, area in CASES]
        placements += [("two_turned_pads.step", 20, 3., {40, 3}),
                       ("two_turned_pads.step", 24, 11/6, {40, 2})]
        for name, entity, area, affected in placements:
            source = PAD.with_name(name).read_text(encoding="ascii")
            # Move only the selected pad. In the three-body case the second
            # contact remains intact and must not mask the failed interface.
            origin = f"#{entity} = CARTESIAN_POINT('',(0.,0.,0.));"
            self.assertEqual(source.count(origin), 1)
            for offset in (.01, -.01, 1e-8, -1e-8, 1e-11, -1e-11):
                with self.subTest(fixture=name, pad=entity, offset=offset), tempfile.TemporaryDirectory() as directory:
                    path = Path(directory) / name
                    replacement = f"#{entity} = CARTESIAN_POINT('',(0.,0.,{offset:.12f}));"
                    path.write_text(source.replace(origin, replacement), encoding="ascii")
                    part = pm.read_step(path)
                    with self.assertRaises(pm.MeshingError) as refused:
                        part.mesh(.7, **MAPPED)
                    self.assertEqual(refused.exception.report["reason"], "unresolved_body_interface")
                    report = refused.exception.report["hex"]
                    self.assertEqual(report["interfaces"], [])
                    cad = report["cad_interface"]
                    volumes = {b["tag"]: round(b["volume"]) for b in part.inspect("bodies")["entities"]}
                    self.assertCountEqual([volumes[t] for t in cad["body_tags"]], affected)
                    self.assertEqual(cad["relation"], "gap" if offset > 0 else "material_overlap")
                    self.assertAlmostEqual(cad["gap_mm"], max(offset, 0.), delta=1e-12)
                    self.assertAlmostEqual(cad["overlap_mm3"], area * max(-offset, 0.), delta=1e-12)

    def test_pads_that_interpenetrate_each_other_are_refused(self):
        source = PAD.with_name("two_turned_pads.step").read_text(encoding="ascii")
        origin = "#24 = CARTESIAN_POINT('',(0.,0.,0.));"
        self.assertEqual(source.count(origin), 1)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "colliding-pads.step"
            path.write_text(source.replace(origin, "#24 = CARTESIAN_POINT('',(-5.,0.75,0.));"), encoding="ascii")
            part = pm.read_step(path)
            by_volume = {round(b["volume"]): b["tag"] for b in part.inspect("bodies")["entities"]}
            pads = [by_volume[2], by_volume[3]]
            native, = part.body_relations([pads])["pairs"]
            self.assertGreater(native["native_overlap_volume"], 0)
            with self.assertRaises(pm.MeshingError) as refused:
                part.mesh(.7, **MAPPED)
            self.assertEqual(refused.exception.reason, "unresolved_body_interface")
            self.assertFalse(refused.exception.report["mesh_published"])
            report = refused.exception.report["hex"]
            self.assertEqual(report["interfaces"], [])
            conflict = report["cad_interface"]
            self.assertCountEqual(conflict["body_tags"], pads)
            self.assertEqual(conflict["relation"], "material_overlap")
            self.assertAlmostEqual(conflict["overlap_mm3"], native["native_overlap_volume"], delta=1e-9)

    def test_turned_pad_uses_automatic_linear_hex_controls(self):
        part = pm.read_step(PAD.with_name(CASES[1][0]))
        for options in (dict(divisions=(2, 2, 2)), dict(grading=(1, 1.5, 1)), dict(order=2)):
            with self.subTest(options=options), self.assertRaises(pm.MeshingError) as refused:
                part.mesh(.7, **MAPPED, **options)
            self.assertEqual(refused.exception.report["reason"], "unsupported_control")

    def test_turned_pad_respects_required_quality(self):
        for name in (CASES[1][0], "two_turned_pads.step"):
            with self.subTest(fixture=name):
                part = pm.read_step(PAD.with_name(name))
                minimum = part.mesh(.7, **MAPPED).report["quality"]["minimum"]
                self.assertTrue(0 < minimum < 1)
                accepted = part.mesh(.7, minimum_quality=.9*minimum, **MAPPED)
                self.assertGreaterEqual(accepted.report["quality"]["minimum"], .9*minimum)
                with self.assertRaises(pm.MeshingError) as refused:
                    part.mesh(.7, minimum_quality=(1+minimum)/2, **MAPPED)
                self.assertEqual(refused.exception.reason, "quality_requirement_not_met")
                self.assertFalse(refused.exception.report["mesh_published"])
