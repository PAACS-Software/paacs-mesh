"""Exercise the native audit and exchange verifier through documented Python entry points."""

# PAACS Mesh
# Project author: Paul LeDewhurst
# Copyright PAACS Software Ltd.
# SPDX-License-Identifier: MPL-2.0

import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest

import paacs_mesh as pm


FIXTURES = Path(__file__).resolve().parents[2] / "tests" / "fixtures"


class MeshVerificationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.box = pm.read_step(FIXTURES / "cad" / "box.step")
        cls.cylinder = pm.read_step(FIXTURES / "cad" / "cylinder.step")

    def test_reopen_and_audit_new_volume_families(self):
        wall = self.cylinder.select_faces(surface="cylinder", expect=1)
        cone = pm.read_step(FIXTURES / "curved-reference" / "cone.step")
        for mesh, expected in (
            (self.box.mesh(.35, family="tet"), {"tet4"}),
            (self.cylinder.mesh(.7, family="tet", order=2), {"tet10"}),
            (self.box.mesh(.5, family="hex", method="mapped", divisions=(2, 2, 2)), {"hex8"}),
            (self.box.mesh(.5, family="hex", method="mapped", order=2, divisions=(2, 2, 2)), {"hex27"}),
            (cone.mesh(.5, family="mixed", method="hex-dominant"), {"hex8", "pyramid5"}),
            (self.cylinder.mesh(.6, method="wall-layers", wall_faces=wall,
                                first_layer_height=.04, layer_count=3, layer_growth=1.2), {"tet4", "prism6"}),
        ):
            with self.subTest(families=expected), tempfile.TemporaryDirectory() as directory:
                native = Path(directory) / "part.paacsmesh"
                mesh.write(native)
                report = pm.audit_archive(native, require_boundary=True)
                self.assertTrue(report["valid"], report)
                self.assertTrue(report["topology_valid"])
                self.assertTrue(report["boundary_compared"])
                self.assertEqual({key for key, n in report["volume_cell_counts"].items() if n}, expected)
                self.assertEqual(report["certified_cells"], sum(report["volume_cell_counts"].values()))
                self.assertEqual(mesh.audit(require_boundary=True), report)
                measured = pm.audit_archive(native, interfaces=True)
                self.assertEqual(measured["interfaces"], None if expected & {"tet10", "hex27"} else [])

    def test_perturbed_archive_is_not_qualified(self):
        mesh = self.box.mesh(.35, family="tet")
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "part.paacsmesh"
            mesh.write(path)
            data = bytearray(path.read_bytes())
            _, _, _, node_count, cell_count, _ = struct.unpack_from("<8sIIQQQ", data)
            at = 40 + 32 * node_count
            for _ in range(cell_count):
                cell_type = data[at]
                if cell_type == 5:
                    first, second = struct.unpack_from("<qq", data, at + 12)
                    struct.pack_into("<qq", data, at + 12, second, first)
                    break
                at += 12 + 8 * {0: 2, 2: 3}[cell_type]
            else:
                self.fail("expected Tet4 connectivity")
            path.write_bytes(data)
            result = pm.audit_archive(path)
            self.assertFalse(result["valid"])
            self.assertEqual(result["uncertified_cells"], 1)
            self.assertIsNotNone(result["first_failing_cell"])

    def test_export_verification_and_cli(self):
        mesh = self.box.mesh(.5, family="hex", method="mapped", order=2, divisions=(2, 2, 2))
        with tempfile.TemporaryDirectory() as directory:
            archive = Path(directory) / "part.paacsmesh"
            mesh.write(archive)
            for suffix in (".vtk", ".msh"):
                exchange = archive.with_suffix(suffix)
                mesh.write(exchange)
                result = pm.verify_export(archive, exchange)
                self.assertTrue(result["verified"], result)
                self.assertEqual(result["cells_checked"], mesh.cell_count)
                self.assertEqual(mesh.verify_export(exchange), result)
            arguments = [sys.executable, "-m", "paacs_mesh"]
            audit = subprocess.run(arguments + ["audit", str(archive), "--require-boundary", "--interfaces", "--json"],
                                   capture_output=True, text=True, check=True)
            self.assertEqual(json.loads(audit.stdout)["certified_cells"], 8)
            self.assertIsNone(json.loads(audit.stdout)["interfaces"])
            msh = archive.with_suffix(".msh")
            with msh.open("ab") as stream:
                stream.write(b"unexpected record\n")
            verify = subprocess.run(arguments + ["verify-export", str(archive), str(msh), "--json"],
                                    capture_output=True, text=True)
            self.assertEqual(verify.returncode, 1)
            self.assertFalse(json.loads(verify.stdout)["verified"])


if __name__ == "__main__":
    unittest.main()
