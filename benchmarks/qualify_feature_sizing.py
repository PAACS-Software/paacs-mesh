# SPDX-License-Identifier: MPL-2.0
"""Measure two STEP face-refinement profiles against uniform Tet4 meshes."""
import argparse
import json
import math
from pathlib import Path
import sys
import tempfile
import time

import paacs_mesh as pm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python/tests"))
from sizing_data import read_archive, stats

FIXTURES = ROOT / "tests/fixtures/cad/engineering"
GLOBAL, LOCAL, BAND = .9, .17, .1
EXACT_VOLUME = 6 * 1.6 + 2.4 * 1.4 + .6**2 * (1 - math.pi / 4) - math.pi * .65**2
PROFILES = {"growth": {"growth": 1.55}, "distance": {"transition_distance": 1.1}}


def face_lengths(archive, tag):
    edges = set()
    for cell in archive.cells:
        if cell.kind == 2 and cell.dimension == 2 and cell.tag == tag:
            nodes = cell.nodes
            edges.update(tuple(sorted(pair)) for pair in zip(nodes, nodes[1:] + nodes[:1]))
    if not edges:
        raise ValueError(f"Expected classified triangles on face {tag}")
    return stats([math.dist(archive.points[a], archive.points[b]) for a, b in edges])


def measure(part, faces, mode, path):
    h = LOCAL if mode == "fine" else GLOBAL
    controls = []
    if mode in PROFILES:
        profile = dict(PROFILES[mode], fine_band=BAND)
        controls = [(faces[k], LOCAL, profile) for k in ("bore", "fillet")]
    start = time.perf_counter()
    mesh = part.mesh(h, assembly="conforming", native_sizing=True, selected_face_sizes=controls)
    seconds = time.perf_counter() - start
    audit = mesh.audit(require_boundary=True)
    quality = mesh.report["quality"]
    error = abs(quality["total_volume"] - EXACT_VOLUME) / EXACT_VOLUME
    if (not audit["valid"] or mesh.tetrahedron_count != audit["certified_cells"] or
            set(mesh.face_tags) != set(part.face_tags) or set(mesh.body_tags) != set(part.body_tags)
            or error > .005 or quality["minimum"] <= 0):
        raise ValueError(f"{mode}: failed boundary, Tet4, CAD group, volume or quality check")
    mesh.write_archive(path)
    archive = read_archive(path)
    return dict(tet4=mesh.tetrahedron_count, mesh_seconds=seconds, global_mm=h,
                profile=PROFILES.get(mode), fine_band_mm=BAND if controls else None,
                face_target_mm=LOCAL if controls else None, minimum_quality=quality["minimum"],
                cad_volume_mm3=EXACT_VOLUME, relative_volume_error=error,
                face_edges_mm={k: face_lengths(archive, f.tags[0]) for k, f in faces.items()})


def qualify(name, work):
    part = pm.read_step(FIXTURES / (name + ".step"))
    faces = dict(bore=part.select_faces(surface="cylinder", radius=(.64, .66), expect=1),
                 fillet=part.select_faces(surface="cylinder", radius=(.59, .61), expect=1),
                 far_end=part.select_faces(surface="plane", area=(1.59, 1.61), expect=1))
    runs = {mode: measure(part, faces, mode, work / (mode + ".paacsmesh"))
            for mode in ("coarse", "growth", "distance", "fine")}
    for profile in PROFILES:
        local = runs[profile]
        if not runs["coarse"]["tet4"] < local["tet4"] < runs["fine"]["tet4"]:
            raise ValueError(f"{name}/{profile}: unexpected local refinement cost")
        for face in ("bore", "fillet"):
            def median(run):
                return runs[run]["face_edges_mm"][face]["median"]
            if not (median(profile) < .9 * median("coarse") and
                    abs(median(profile) - median("fine")) < .10 * median("fine")):
                raise ValueError(f"{name}/{profile}: selected face {face} missed the measured refinement")
        if local["face_edges_mm"]["far_end"]["median"] <= runs["fine"]["face_edges_mm"]["far_end"]["median"]:
            raise ValueError(f"{name}/{profile}: far end lost coarse spacing")
    return runs


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        results = {name: qualify(name, Path(tmp)) for name in ("sizing_bracket", "rotated_sizing_bracket")}
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for name, modes in results.items():
        print(name, {mode: run["tet4"] for mode, run in modes.items()})
