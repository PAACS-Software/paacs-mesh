"""PAACS Mesh: native STEP import, audited meshing and tagged export.

STEP coordinates and mesh sizes use millimetres. ``Mesh.report`` contains the
native audit, quality, timings and assembly interference results. The default
assembly policy preserves independently validated parts; overlapping parts do
not constitute a globally non-overlapping material domain.

Native import and mesh calls are serialized across models in this initial API.
The active mesh job may use the requested internal workers. Its cooperative
``max_seconds`` deadline starts after it acquires the native operation gate.

``FaceSize`` and ``BoxSize`` are read-only sizing controls. A control's unset
growth inherits ``mesh(growth=...)``. Face and box controls select the native
spatial sizing route by default, which currently requires one solid and an
explicit ``assembly="conforming"`` request. ``native_sizing=False`` retains the
legacy face-cap route; volume boxes require native spatial sizing.

``Mesh.to_numpy()`` makes independent, initially read-only coordinate,
connectivity and CAD-classification arrays. NumPy is optional and loaded only
for extraction; import, meshing and export work without it.
"""

# PAACS Mesh
# Project author: Paul LeDewhurst
# Copyright PAACS Software Ltd.
# SPDX-License-Identifier: MPL-2.0

import os
from pathlib import Path


def _configure_bundled_resources():
    resources = Path(__file__).resolve().parent / "_occt" / "resources"
    for variable, directory in (
        ("CSF_XSMessage", "XSMessage"),
        ("CSF_SHMessage", "SHMessage"),
        ("CSF_STEPDefaults", "XSTEPResource"),
        ("CSF_IGESDefaults", "XSTEPResource"),
    ):
        target = resources / directory
        if target.is_dir():
            os.environ.setdefault(variable, str(target))


_configure_bundled_resources()

from ._native import (  # noqa: E402: configure OCCT resources before loading it
    BoxSize, CadImportError, ExportError, FaceSize, Mesh, MeshingError,
    audit_archive, verify_export, engine_version as native_version,
)
from .cad import CadModel, FaceSelection, read_step  # noqa: E402
from ._cad_common import IntentError, SelectionError  # noqa: E402
from .preview import CadPreview  # noqa: E402
from .workflow import (  # noqa: E402
    WorkflowError, WorkflowResult, create_recipe, load_recipe, publish_result,
    run_recipe, run_saved_recipe, save_recipe,
)
from .diagnostics import capabilities, diagnose, format_diagnostics  # noqa: E402
from .exchange import publish_exchange, verify_exchange_bundle  # noqa: E402
from .mesh_inspection import MeshInspection, inspect_mesh, open_mesh  # noqa: E402
from .mesh_archive import InspectionError  # noqa: E402
from .mesh_comparison import compare_meshes  # noqa: E402
from .mesh_visualization import visualize_mesh  # noqa: E402
from .cad_proximity import query_facial_proximity  # noqa: E402

__all__ = [
    "BoxSize", "CadImportError", "CadModel", "ExportError", "FaceSize", "Mesh", "MeshingError", "read_step",
    "native_version", "FaceSelection", "SelectionError", "IntentError",
    "CadPreview", "WorkflowError", "WorkflowResult", "create_recipe", "load_recipe",
    "publish_result", "run_recipe", "run_saved_recipe", "save_recipe",
    "capabilities", "diagnose", "format_diagnostics",
    "MeshInspection", "InspectionError", "inspect_mesh", "open_mesh",
    "compare_meshes", "visualize_mesh",
    "query_facial_proximity",
    "audit_archive", "verify_export", "publish_exchange", "verify_exchange_bundle",
]

try:
    from importlib.metadata import PackageNotFoundError, version

    __version__ = version("paacs-mesh")
except PackageNotFoundError:
    __version__ = native_version.replace("-rc.", "rc")
