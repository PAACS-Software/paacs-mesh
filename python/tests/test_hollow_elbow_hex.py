# SPDX-License-Identifier: MPL-2.0
"""Measure annular elbows using the public STEP API and saved Hex8 connectivity."""
from collections import Counter, defaultdict
import math
from pathlib import Path
import tempfile
import unittest

import paacs_mesh as pm
from sizing_data import read_archive
from test_partial_face_hex import hex_volume


CAD = Path(__file__).resolve().parents[2] / "tests/fixtures"
QUARTER = CAD / "curved-reference/elbow_hollow.step"
RETURN = CAD / "cad/engineering/hollow_return_elbow.step"


def local_point(point, oblique):
    if not oblique:
        return point
    delta = tuple(x-y for x, y in zip(point, (4., -3., 8.)))
    # Original fixture frame, independent of the imported surface descriptors.
    axes = ((3/5, 4/5, 0.), (-4/13, 3/13, 12/13), (48/65, -36/65, 25/65))
    return tuple(sum(v*w for v, w in zip(delta, axis)) for axis in axes)


def triangle_area(a, b, c):
    u = tuple(x-y for x, y in zip(b, a))
    v = tuple(x-y for x, y in zip(c, a))
    return math.hypot(u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]) / 2


class HollowElbowHexTests(unittest.TestCase):
    def test_automatic_bends_against_cad_and_saved_connectivity(self):
        for path, radius, bore, angle, oblique in (
                (QUARTER, 2., .9, math.pi/2, False),
                (RETURN, 3., .6, math.pi, False),
                (RETURN.with_name("oblique_hollow_return_elbow.step"), 3., .6, math.pi, True)):
            with self.subTest(step=path.name):
                part = pm.read_step(path)
                mesh = part.mesh(.35, family="hex", method="auto")
                self.check_wall(part, mesh, radius, bore, angle, oblique)

    def check_wall(self, part, mesh, radius, bore, angle, oblique, graded_from=None):
        # Outer cross-section radius is 1 mm in all three fixtures.
        annulus = math.pi*(1-bore*bore)
        expected_volume = annulus*radius*angle
        body, = part.inspect("bodies")["entities"]
        self.assertAlmostEqual(body["volume"], expected_volume, delta=1e-8)
        self.assertEqual(mesh.report["quality"]["inverted_cells"], 0)
        self.assertGreater(mesh.report["quality"]["minimum"], 0.)
        self.assertTrue(mesh.audit(require_boundary=True)["valid"])

        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory) / "elbow.paacsmesh"
            mesh.write_archive(target)
            saved = read_archive(target)
            mdpa = target.with_suffix(".mdpa")
            mesh.write(mdpa)
            self.assertTrue(mesh.verify_export(mdpa)["verified"])

        points = [local_point(p, oblique) for p in saved.points]
        # For the canonical torus the nearest point on its centerline has
        # the same azimuth. This gives the tube radius at any wall station.
        radii = [math.hypot(math.hypot(x, y)-radius, z) for x, y, z in points]
        self.assertGreaterEqual(min(radii), bore-1e-9)
        self.assertLessEqual(max(radii), 1+1e-9)
        self.assertTrue(all(y >= -1e-9 for x, y, z in points))
        if angle < math.pi:
            self.assertTrue(all(x >= -1e-9 for x, y, z in points))
        if graded_from is not None:
            # The explicit fixture has radial/azimuth/bend divisions (2,96,64).
            levels = sorted(set(round(r, 10) for r in radii))
            stations = sorted(set(round(math.atan2(max(y, 0.), x), 10) for x, y, z in points))
            self.assertEqual((len(levels), len(stations)), (3, 65))
            self.assertAlmostEqual((levels[2]-levels[1])/(levels[1]-levels[0]), 1.2, delta=1e-7)
            if graded_from[0] < 0:
                stations.reverse()
            ratio = (stations[-1]-stations[-2])/(stations[1]-stations[0])
            self.assertAlmostEqual(ratio, 1.3, delta=1e-7)

        face_nodes = defaultdict(set)
        areas = Counter()
        volumes = []
        for cell in saved.cells:
            vertices = [points[i] for i in cell.nodes]
            if cell.dimension == 3:
                self.assertEqual((cell.kind, cell.tag), (8, body["tag"]))  # Hex8
                volumes.append(hex_volume(vertices))
                # A linear Hex8 lies inside the convex hull of its vertices.
                # Distance to the centerline changes by at most the distance
                # travelled. This lower bound proves the bore's core is empty
                # even between vertices, where the wall consists of flat chords.
                midpoint = tuple(sum(coord)/8 for coord in zip(*vertices))
                x, y, z = midpoint
                center_distance = math.hypot(math.hypot(x, y)-radius, z)
                reach = max(math.dist(midpoint, v) for v in vertices)
                self.assertGreater(center_distance-reach, .5*bore)
            else:
                self.assertEqual((cell.dimension, cell.kind), (2, 4))  # Quad4
                face_nodes[cell.tag].update(cell.nodes)
                a, b, c, d = vertices
                areas[cell.tag] += triangle_area(a, b, c) + triangle_area(a, c, d)
        self.assertGreater(min(volumes), 0.)
        self.assertAlmostEqual(math.fsum(volumes), expected_volume, delta=.01*expected_volume)
        faces = part.inspect("faces")["entities"]
        self.assertEqual(len(faces), 4)
        self.assertEqual(set(areas), {face["tag"] for face in faces})
        cap_centers = []
        for face in faces:
            tag = face["tag"]
            if face["geometry"]["minor_radius"] is None:
                self.assertEqual(face["surface"], "plane")
                center = local_point(face["area_centroid"], oblique)
                # The return caps lie in the same plane. Use the CAD face's
                # own center to detect a swapped cap tag or an unfilled cap.
                cap_centers.append(center)
                theta = math.atan2(center[1], center[0])
                for i in face_nodes[tag]:
                    x, y, z = points[i]
                    self.assertLess(abs(y*math.cos(theta)-x*math.sin(theta)), 1e-8)
                    self.assertLessEqual(math.dist((x,y,z), center), 1+1e-8)
                exact = annulus
            else:
                wall_radius = face["geometry"]["minor_radius"]
                self.assertTrue(math.isclose(wall_radius, bore) or math.isclose(wall_radius, 1.))
                self.assertLess(max(abs(radii[i]-wall_radius) for i in face_nodes[tag]), 1e-8)
                exact = 2*math.pi*wall_radius*radius*angle
            self.assertAlmostEqual(face["area"], exact, delta=1e-8)
            self.assertAlmostEqual(areas[tag], exact, delta=.01*exact)
        self.assertEqual(len(cap_centers), 2)
        for center in ((radius, 0., 0.), (radius*math.cos(angle), radius*math.sin(angle), 0.)):
            self.assertLess(min(math.dist(center, p) for p in cap_centers), 1e-8)

    def test_explicit_return_sweep_in_both_directions(self):
        part = pm.read_step(RETURN)
        first, second = part.select_faces(surface="plane", expect=2).tags
        centers = {face["tag"]: face["area_centroid"] for face in part.inspect("faces")["entities"]}
        divisions = (2, 96, 64)
        for source, target in ((first, second), (second, first)):
            with self.subTest(source=source):
                mesh = part.mesh(.35, family="hex", method="swept", source_face=source,
                                 target_face=target, divisions=divisions, grading=(1.2, 1., 1.3))
                self.assertEqual(mesh.report["cell_counts"]["hex8"], math.prod(divisions))
                self.assertEqual(mesh.report["hex"]["source_face"], source)
                self.assertEqual(mesh.report["hex"]["target_face"], target)
                self.check_wall(part, mesh, 3., .6, math.pi, False, graded_from=centers[source])

    def test_eccentric_bore_is_refused(self):
        part = pm.read_step(RETURN.with_name("eccentric_hollow_return_elbow.step"))
        for method in ("auto", "swept"):
            with self.subTest(method=method), self.assertRaises(pm.MeshingError) as fail:
                part.mesh(.35, family="hex", method=method)
            self.assertFalse(fail.exception.report["mesh_published"])
