# SPDX-License-Identifier: MPL-2.0
"""Measure imported engineering STEP meshes in a fresh process for each case."""
import argparse
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
from importlib.metadata import version

FIXTURES = Path(__file__).resolve().parents[1] / "tests/fixtures/cad/engineering"
LAYERS = dict(family="mixed", method="wall-layers", first_layer_height=.04, layer_count=3, layer_growth=1.2)
SWEEP = dict(family="hex", method="swept", source_face=7, target_face=8)
CASES = {
    "branch_junction": ("branch_junction", 7, dict(family="tet")),
    "blind_pocket": ("blind_pocket", 22, dict(family="tet")),
    "rectangular_duct": ("rectangular_duct", 8, dict(LAYERS, wall_faces=[5, 6])),
    "narrowing_passage": ("narrowing_passage", 5.6, dict(LAYERS, wall_faces=[1, 3])),
    "rotated_narrowing_duct": ("rotated_narrowing_duct", 5.6, dict(LAYERS, wall_faces=[1, 3])),
    "tight_passage": ("tight_passage", .54, dict(LAYERS, wall_faces=[5, 6], fit_layers_to_gap=True)),
    "l_section_hex8": ("l_section", 16, SWEEP),
    "l_section_hex27": ("l_section", 16, dict(SWEEP, order=2)),
    "thin_l_beam_hex8": ("thin_l_beam", 21.375, SWEEP),
    "thin_l_beam_hex27": ("thin_l_beam", 21.375, dict(SWEEP, order=2)),
    "elbow_both": ("rectangular_elbow", 1.2*(4+3*math.pi/2),
                   dict(LAYERS, wall_faces=[1, 2, 3, 5, 6, 7], max_relative_volume_error=.002)),
    "elbow_rotated_outer": ("rotated_rectangular_elbow", 1.2*(4+3*math.pi/2),
                            dict(LAYERS, wall_faces=[1, 2, 3], max_relative_volume_error=.002)),
}


def peak_bytes():
    if os.name != "nt":
        import resource
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return rss if sys.platform == "darwin" else 1024 * rss
    import ctypes
    from ctypes import wintypes
    class Counters(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("faults", wintypes.DWORD),
                    ("peak", ctypes.c_size_t), ("working", ctypes.c_size_t),
                    ("unused", ctypes.c_size_t * 6)]
    counters = Counters()
    counters.cb = ctypes.sizeof(counters)
    current = ctypes.windll.kernel32.GetCurrentProcess
    current.restype = wintypes.HANDLE
    read = ctypes.windll.psapi.GetProcessMemoryInfo
    read.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
    if not read(current(), ctypes.byref(counters), counters.cb):
        raise ctypes.WinError()
    return counters.peak


def measure(case, size):
    import paacs_mesh as pm
    name, volume, opts = CASES[case]
    start = time.perf_counter()
    part = pm.read_step(FIXTURES / (name + ".step"))
    loaded = time.perf_counter()
    mesh = part.mesh(size, **opts)
    meshed = time.perf_counter()
    audit = mesh.audit(require_boundary=True)
    elapsed = time.perf_counter() - start
    quality = mesh.report["quality"]
    error = abs(quality["total_volume"] - volume) / volume
    if not audit["valid"] or set(part.face_tags) != set(mesh.face_tags) or error > opts.get("max_relative_volume_error", 1e-8):
        raise ValueError(f"Failed boundary audit, CAD classification or volume check for {case}, error={error}")
    return dict(case=case, size_mm=size, cells=audit["certified_cells"], kinds=audit["volume_cell_counts"],
                cad_faces=len(part.face_tags), relative_volume_error=error, minimum_subtet_mean_ratio=quality["minimum"],
                quality_scope=quality.get("scope", "linear volume cells"), step_read_seconds=loaded-start,
                mesh_seconds=meshed-loaded, read_mesh_audit_seconds=elapsed, process_peak_bytes=peak_bytes())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES)
    parser.add_argument("--size", type=float, nargs="+", default=[.9, .65, .45])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.case:
        print(json.dumps(measure(args.case, args.size[0])))
        return
    results = []
    for name in CASES:
        for size in args.size:
            proc = subprocess.run([sys.executable, "-I", __file__, "--case", name, "--size", str(size)],
                                  text=True, capture_output=True)
            if proc.returncode:
                raise RuntimeError(f"{name}, {size} mm\n{proc.stderr}")
            results.append(json.loads(proc.stdout.splitlines()[-1]))
    data = dict(version=version("paacs-mesh"), python=platform.python_version(),
                platform=platform.platform(), results=results)
    report = json.dumps(data, indent=2)
    if args.output:
        args.output.write_text(report + "\n", encoding="utf8")
    else:
        print(report)


if __name__ == "__main__":
    main()

