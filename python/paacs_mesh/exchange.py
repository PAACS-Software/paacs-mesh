"""Atomic STEP and mesh exchange bundles with format-specific group mappings."""

# PAACS Mesh
# Project author: Paul LeDewhurst
# Copyright PAACS Software Ltd.
# SPDX-License-Identifier: MPL-2.0

from pathlib import Path
import os
import tempfile

from . import _native
from ._cad_common import TAG_SCHEME, integer, json_text, load_json
from .cad import CadModel
from .mesh_archive import file_hash
from .workflow import DEFAULT_SOURCE_BYTES, WorkflowError, _rename_new_directory


_SCHEMA = "paacs-mesh-exchange-bundle-v1"
_FORMATS = ("mdpa", "vol", "msh", "vtk")
_ENTITIES = (("vertices", "VERTEX"), ("edges", "EDGE"), ("faces", "FACE"), ("bodies", "BODY"))


def _groups(model, mesh, format):
    counts = {(dimension, tag): (nodes, cells)
              for dimension, tag, nodes, cells in mesh._exchange_classifications()}
    groups = []
    for dimension, (kind, prefix) in enumerate(_ENTITIES):
        tags = [tag for dim, tag in counts if dim == dimension and tag > 0]
        records = model._records(kind, tags)
        group_id = int(format == "vol" and counts.get((dimension, 0), (0, 0))[1] > 0)
        for tag, record in zip(tags, records):
            nodes, cells = counts[dimension, tag]
            label = f"CAD_{prefix}_{tag}"
            exported = None
            if format == "msh":
                exported = {"kind": "physical_group", "id": tag, "name": label}
            elif format == "vtk":
                exported = {"kind": "entity_classification", "id": tag}
            elif format == "mdpa" and cells and dimension in (1, 2, 3):
                exported = {"kind": "submodel_part", "name": label}
            elif format == "vol" and cells and dimension in (2, 3):
                group_id += 1
                exported = {"kind": "boundary" if dimension == 2 else "domain",
                            "id": group_id, "name": label}
            groups.append({"dimension": dimension, "tag": tag, "name": record.get("name"),
                           "names": record.get("names", []), "name_status": record.get("name_status"),
                           "classified_nodes": nodes, "classified_cells": cells, "exported_group": exported})
    return groups


def publish_exchange(model, mesh, directory, *, format="mdpa", element_types=None,
                     condition_types=None, max_source_bytes=DEFAULT_SOURCE_BYTES):
    """Publish an exchange file, its native archive, exact STEP bytes and a group manifest."""
    if not isinstance(model, CadModel) or not isinstance(mesh, _native.Mesh):
        raise TypeError("Expected an imported CAD model and a native mesh")
    if format not in _FORMATS:
        raise ValueError("Exchange format must be mdpa, vol, msh or vtk")
    if format != "mdpa" and (element_types is not None or condition_types is not None):
        raise ValueError("Element and condition type overrides are for MDPA")
    maximum = integer(max_source_bytes, "max_source_bytes")
    report = mesh.report
    if (report["source_sha256"] != model.source_sha256
            or report["kernel_version"] != model.kernel_version):
        raise WorkflowError("source_mismatch", "The mesh and CAD model have different source identities",
                            stage="publication")
    if model.info["file_bytes"] > maximum:
        raise WorkflowError("source_budget", "Source embedding exceeds max_source_bytes", stage="publication")
    destination = Path(directory).absolute()
    destination = destination.parent.resolve(strict=True) / destination.name
    if os.path.lexists(destination):
        raise WorkflowError("output_exists", "Publication never replaces an existing output", stage="publication")
    source = model._source_snapshot()
    if len(source) > maximum:
        raise WorkflowError("source_budget", "Source embedding exceeds max_source_bytes", stage="publication")
    groups = _groups(model, mesh, format)
    intent_groups = model.groups
    output = f"mesh.{format}"
    names = ("source.step", "mesh.paacsmesh", output)
    with tempfile.TemporaryDirectory(prefix=".paacs-exchange-", dir=destination.parent) as temporary:
        staging = Path(temporary) / "bundle"
        staging.mkdir()
        (staging / "source.step").write_bytes(source)
        mesh.write_archive(staging / "mesh.paacsmesh")
        profile = {}
        if format == "mdpa":
            profile = {"element_types": dict(element_types or {}), "condition_types": dict(condition_types or {})}
            mesh.write_mdpa(staging / output, **profile)
        else:
            mesh.write(staging / output)
        readback = mesh.verify_export(staging / output, **profile)
        if not readback["verified"]:
            raise WorkflowError("readback_failed", "The exported mesh differs from its native reference",
                                readback, stage="publication")
        files = {name: {"bytes": (staging / name).stat().st_size,
                        "sha256": file_hash(staging / name)} for name in names}
        manifest = {"schema": _SCHEMA, "format": format, "units": report["units"], "files": files,
                    "source_sha256": model.source_sha256, "kernel_version": model.kernel_version,
                    "engine_version": _native.engine_version, "tag_scheme": TAG_SCHEME,
                    "cad_groups": groups, "intent_groups": intent_groups}
        if format == "mdpa":
            manifest["mdpa_types"] = profile
        manifest_bytes = (json_text(manifest) + "\n").encode("utf-8")
        (staging / "manifest.json").write_bytes(manifest_bytes)
        try:
            _rename_new_directory(staging, destination)
        except FileExistsError as error:
            raise WorkflowError("output_exists", "Another writer created the publication output",
                                stage="publication") from error
    return {"path": str(destination), **manifest}


def verify_exchange_bundle(directory, *, max_file_bytes=1 << 30):
    """Check bundle file checksums and compare exported mesh records with the native archive."""
    maximum = integer(max_file_bytes, "max_file_bytes")
    root = Path(directory)
    manifest_path = root / "manifest.json"
    if manifest_path.is_symlink() or not manifest_path.is_file():
        raise ValueError("Bundle manifest must be a regular local file")
    manifest = load_json(manifest_path)
    if not isinstance(manifest, dict) or manifest.get("schema") != _SCHEMA:
        raise ValueError("Unsupported exchange bundle schema")
    format = manifest.get("format")
    if format not in _FORMATS or manifest.get("units") != "mm":
        raise ValueError("Invalid bundle format or units")
    output = f"mesh.{format}"
    files = manifest.get("files")
    if not isinstance(files, dict) or set(files) != {"source.step", "mesh.paacsmesh", output}:
        raise ValueError("Unexpected bundle file inventory")
    for name, receipt in files.items():
        path = root / name
        if path.is_symlink() or not path.is_file() or not isinstance(receipt, dict):
            raise ValueError(f"Invalid bundle member {name}")
        size = path.stat().st_size
        if size > maximum or size != receipt.get("bytes") or file_hash(path) != receipt.get("sha256"):
            raise ValueError(f"Bundle checksum or size differs for {name}")
    source_hash = files["source.step"]["sha256"]
    if source_hash != manifest.get("source_sha256"):
        raise ValueError("STEP checksum differs from source identity")
    profile = {}
    if "mdpa_types" in manifest:
        profile = manifest["mdpa_types"]
        if (format != "mdpa" or not isinstance(profile, dict)
                or set(profile) != {"element_types", "condition_types"}
                or any(not isinstance(table, dict) or
                       any(not isinstance(key, str) or not isinstance(value, str) for key, value in table.items())
                       for table in profile.values())):
            raise ValueError("Invalid MDPA type profile")
    readback = _native.verify_export(root / "mesh.paacsmesh", root / output, max_bytes=maximum, **profile)
    if not readback["verified"]:
        raise ValueError(f"Bundle exchange readback failed at {readback['issue_field']} "
                         f"(record {readback['issue_record']}): {readback['reason']}")
    return {"verified": True, "format": format, "source_sha256": source_hash, "readback": readback}
