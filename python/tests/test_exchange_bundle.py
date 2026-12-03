"""STEP-backed exchange and qualification through the installed APIs."""

# PAACS Mesh
# Project author: Paul LeDewhurst
# Copyright PAACS Software Ltd.
# SPDX-License-Identifier: MPL-2.0

import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import paacs_mesh as pm


CAD = Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "cad"


class MeshExchangeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.step = CAD / "box.step"
        cls.model = pm.read_step(cls.step)
        cls.model.define_group("Support", cls.model.select_faces(tags=[1]))
        cls.tet = cls.model.mesh(.5, family="tet")
        cls.hex27 = cls.model.mesh(.5, family="hex", method="mapped", order=2, divisions=(2, 2, 2))

    def test_publish_and_verify_each_exchange_bundle(self):
        with tempfile.TemporaryDirectory() as temporary:
            for format in ("mdpa", "vol", "msh", "vtk"):
                with self.subTest(format=format):
                    bundle = Path(temporary) / format
                    result = pm.publish_exchange(self.model, self.tet, bundle, format=format)
                    source = self.step.read_bytes()
                    self.assertEqual((bundle / "source.step").read_bytes(), source)
                    self.assertEqual(result["source_sha256"], hashlib.sha256(source).hexdigest())
                    self.assertEqual(result["units"], "mm")
                    self.assertEqual(result["format"], format)
                    self.assertEqual({p.name for p in bundle.iterdir()},
                                     {"manifest.json", "source.step", "mesh.paacsmesh", f"mesh.{format}"})
                    self.assertIn("Support", result["intent_groups"])
                    face = next(group for group in result["cad_groups"]
                                if group["dimension"] == 2 and group["tag"] == 1)
                    self.assertEqual(face["exported_group"].get("name", "CAD_FACE_1"), "CAD_FACE_1")
                    check = pm.verify_exchange_bundle(bundle)
                    self.assertTrue(check["verified"])
                    self.assertEqual(check["readback"] is not None, format in ("vtk", "msh"))
                    with self.assertRaises(pm.WorkflowError):
                        pm.publish_exchange(self.model, self.tet, bundle, format=format)
                    output = bundle / f"mesh.{format}"
                    with output.open("ab") as stream:
                        stream.write(b"\n")
                    with self.assertRaisesRegex(ValueError, "checksum or size"):
                        pm.verify_exchange_bundle(bundle)

    def test_mdpa_solver_names_and_unsupported_vol_are_safe(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "mesh.mdpa"
            self.tet.write(output)
            data = output.read_text(encoding="ascii")
            self.assertIn("Begin Elements Element3D4N\n", data)
            self.assertIn("Begin Conditions SurfaceCondition3D3N\n", data)
            self.assertIn("Begin SubModelPart CAD_BODY_1\n", data)
            self.assertIn("Begin SubModelPart CAD_FACE_1\n", data)
            self.tet.write_mdpa(output, element_types={"tet4": "SmallDisplacementElement3D4N"})
            self.assertIn("Begin Elements SmallDisplacementElement3D4N\n", output.read_text(encoding="ascii"))
            with self.assertRaises(ValueError):
                self.tet.write_mdpa(self.step)
            volume = Path(temporary) / "mesh.vol"
            volume.write_bytes(b"existing file")
            with self.assertRaises(pm.ExportError):
                self.hex27.write_vol(volume)
            self.assertEqual(volume.read_bytes(), b"existing file")
            bundle = Path(temporary) / "vol"
            with self.assertRaises(pm.ExportError):
                pm.publish_exchange(self.model, self.hex27, bundle, format="vol")
            self.assertFalse(bundle.exists())

    def test_hex27_inspection_and_cli_bundle(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            vtk = root / "inspected.vtk"
            with pm.open_mesh(self.hex27) as inspection:
                inspection.write_vtk(vtk)
            data = vtk.read_text(encoding="ascii")
            counts = self.hex27.report["cell_counts"]
            entries = counts["quad9"] * 10 + counts["hex27"] * 28
            self.assertIn(f"CELLS {self.hex27.cell_count} {entries}\n", data)
            self.assertIn("\n28\n", data)
            self.assertIn("\n29\n", data)
            bundle = root / "cli"
            command = [sys.executable, "-I", "-m", "paacs_mesh"]
            run = subprocess.run([*command, str(self.step), str(bundle), "--size", ".5",
                                  "--bundle-format", "mdpa"], capture_output=True, text=True, timeout=90)
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertEqual(json.loads(run.stdout)["exchange_bundle"]["format"], "mdpa")
            verify = subprocess.run([*command, "verify-bundle", str(bundle), "--json"],
                                    capture_output=True, text=True, timeout=90)
            self.assertEqual(verify.returncode, 0, verify.stderr)
            self.assertTrue(json.loads(verify.stdout)["verified"])

    def test_unrelated_source_cannot_publish(self):
        other = pm.read_step(CAD / "cylinder.step")
        with tempfile.TemporaryDirectory() as temporary:
            bundle = Path(temporary) / "wrong-source"
            with self.assertRaises(pm.WorkflowError) as error:
                pm.publish_exchange(other, self.tet, bundle)
            self.assertEqual(error.exception.reason, "source_mismatch")
            self.assertFalse(bundle.exists())


if __name__ == "__main__":
    unittest.main()
