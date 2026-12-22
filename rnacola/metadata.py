#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Input metadata inspection (the implementation behind ``rnacola check``).

This module does one thing: **tell the user which keys and columns the input
actually contains**, so they know what to pass for ``--points-table``,
``--gene-col``, ``--x-col``, ``--y-col``, and ``--celltype-col``.

Why it is needed: SpatialData zarr element names (table names under
``points`` / ``tables``) and column names are not fixed -- different
platforms (Xenium / MERFISH / CosMx / Visium) export completely different
keys. Rather than making users dig through notebooks or guess, give them a
command that prints it directly.

Design constraints:
    * **Read-only**: never modify or move any input.
    * **No full scan by default**: expensive info such as row counts is only
      computed with ``--deep``, to avoid wasting minutes on a 20M-row table.
    * **Graceful degradation**: without spatialdata installed, walk the zarr
      directory directly and still list key names, just without column names
      and dtypes.

Main entry points:
    :func:`inspect_any`      auto-detect input type and return a metadata dict
    :func:`render_report`    render the metadata dict into readable text
    :func:`write_json`       write the metadata dict to JSON
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Mapping, Sequence

# ---------------------------------------------------------------------
# Column name candidates: used by check to suggest parameters
# ---------------------------------------------------------------------

GENE_COLUMN_CANDIDATES = (
    "feature_name",
    "gene",
    "gene_name",
    "gene_symbol",
    "gene_id",
    "target",
    "symbol",
    "Gene",
)

X_COLUMN_CANDIDATES = (
    "x",
    "x_location",
    "global_x",
    "xcoord",
    "x_pos",
    "x_global",
    "X",
)

Y_COLUMN_CANDIDATES = (
    "y",
    "y_location",
    "global_y",
    "ycoord",
    "y_pos",
    "y_global",
    "Y",
)

CELLTYPE_COLUMN_CANDIDATES = (
    "cell_type",
    "CellType",
    "celltype",
    "cell_type_annot",
    "celltype_annot",
    "annotation",
    "cell_subtype",
    "celltype_minor",
    "cell_type_minor",
)

CELLID_COLUMN_CANDIDATES = (
    "cell_id",
    "cell",
    "barcode",
    "cellid",
    "cell_id_str",
    "cell_barcode",
)

# Required columns of the Stage 1 output table (matches RNAcola.read_clscore checks)
CLSCORE_REQUIRED_COLUMNS = (
    "observe_gene",
    "reference_gene",
    "p_value",
    "min_p_value",
    "effect_area",
    "last_intersection",
    "max_enrichment",
    "max_z_score",
    "max_enrichment_radius",
    "max_z_radius",
)

# Metadata columns in gene_loc tables that are not treated as localization regions (matches RNAcola internals)
GENE_LOC_METADATA_COLUMNS = ("gene", "types", "count", "evidence_source")

# Common spellings of null / missing values
_NULL_TOKENS = ("", "NA", "NAN", "NONE", "NULL", "N/A")


# ---------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------


def _pick_column(columns: Sequence[str], candidates: Sequence[str]) -> str | None:
    """Pick the first matching column from ``columns`` by candidate list (case-insensitive).

    Args:
        columns: Actual column names.
        candidates: Candidate column names, in priority order.

    Returns:
        The matching original column name; ``None`` if none match.
    """
    lowered = {str(column).strip().lower(): str(column) for column in columns}
    for candidate in candidates:
        hit = lowered.get(candidate.strip().lower())
        if hit is not None:
            return hit
    return None


def _truncate(items: Sequence[Any], limit: int) -> list[Any]:
    """Truncate a list, appending a ``"..."`` marker when it overflows."""
    listed = list(items)
    if len(listed) <= limit:
        return listed
    return listed[:limit] + ["..."]


def _count_newlines(path: Path) -> int:
    """Count newlines in binary chunks, an order of magnitude faster than Python line iteration.

    Note: if fields contain raw newlines (quoted multi-line fields), the count
    will be too high. The transcript tables and clscore result tables handled by
    this tool contain no such fields.
    """
    total = 0
    with path.open("rb") as handle:
        while True:
            block = handle.read(1 << 20)
            if not block:
                break
            total += block.count(b"\n")
    return total


def _classify_value(text: str) -> str:
    """Coarsely classify a single cell as ``int`` / ``float`` / ``str`` / ``empty``."""
    stripped = text.strip()
    if stripped == "" or stripped.upper() in _NULL_TOKENS:
        return "empty"
    try:
        int(stripped)
        return "int"
    except ValueError:
        pass
    try:
        float(stripped)
        return "float"
    except ValueError:
        pass
    return "str"


def _sniff_delimiter(path: Path, first_line: str) -> str:
    """Detect the delimiter: content first (a tab means TSV), then extension."""
    cleaned = first_line.lstrip("\ufeff")
    if "\t" in cleaned:
        return "\t"
    if "," in cleaned:
        return ","
    suffix = path.suffix.lower()
    if suffix in (".tsv", ".tab"):
        return "\t"
    return ","


def detect_kind(path: str | Path) -> str:
    """Detect the input kind.

    Args:
        path: Input path.

    Returns:
        ``"spatialdata"``, ``"anndata"``, or ``"tabular"``.

    Raises:
        FileNotFoundError: Path does not exist.
    """
    source = Path(path)
    if not source.exists():
        raise FileNotFoundError(f"input does not exist: {source}")

    if source.is_dir():
        # SpatialData zarr: zarr metadata at the root, or fixed subdirectories
        # such as images/points/tables.
        markers = ("zarr.json", ".zgroup", ".zattrs")
        if any((source / marker).exists() for marker in markers):
            return "spatialdata"
        known_dirs = ("points", "tables", "shapes", "images", "labels")
        if any((source / name).is_dir() for name in known_dirs):
            return "spatialdata"
        return "unknown-directory"

    if source.suffix.lower() in (".h5ad", ".h5"):
        return "anndata"

    return "tabular"


# ---------------------------------------------------------------------
# Tabular files (TSV / CSV)
# ---------------------------------------------------------------------


def inspect_tabular(
    path: str | Path,
    *,
    count_rows: bool = True,
    sample_rows: int = 200,
) -> dict[str, Any]:
    """Inspect a TSV / CSV file: header, row count, column types, sample values.

    Args:
        path: Table file path.
        count_rows: Whether to count total rows. Keep True for big files
            (binary counting is fast); set False when only peeking at the header.
        sample_rows: Number of sample rows used to infer column types.

    Returns:
        Metadata dict with keys such as ``columns``, ``n_rows``,
        ``column_types``, ``sample_values``, ``looks_like``, ``suggestions``.

    Raises:
        FileNotFoundError: File does not exist.
        ValueError: File is empty or has no header.
    """
    source = Path(path)
    if not source.exists():
        raise FileNotFoundError(f"input file does not exist: {source}")

    with source.open("r", encoding="utf-8", errors="replace") as handle:
        first_line = handle.readline()
    if first_line == "":
        raise ValueError(f"file is empty: {source}")

    has_bom = first_line.startswith("\ufeff")
    delimiter = _sniff_delimiter(source, first_line)
    cleaned_first = first_line.lstrip("\ufeff").rstrip("\r\n")
    header = next(csv.reader([cleaned_first], delimiter=delimiter))
    header = [str(column).strip() for column in header]

    if not header:
        raise ValueError(f"cannot parse header: {source}")

    # ---- Infer column types by sampling ----
    type_counts: dict[str, dict[str, int]] = {
        column: {"int": 0, "float": 0, "str": 0, "empty": 0} for column in header
    }
    sample_values: dict[str, list[str]] = {column: [] for column in header}

    sampled = 0
    with source.open("r", encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter=delimiter)
        next(reader, None)  # skip the header
        for row in reader:
            sampled += 1
            for index, column in enumerate(header):
                if index >= len(row):
                    type_counts[column]["empty"] += 1
                    continue
                value = row[index]
                type_counts[column][_classify_value(value)] += 1
                if len(sample_values[column]) < 3 and value.strip():
                    sample_values[column].append(value.strip()[:60])
            if sampled >= sample_rows:
                break

    column_types: dict[str, str] = {}
    for column in header:
        counts = type_counts[column]
        if counts["str"] > 0:
            column_types[column] = "str"
        elif counts["float"] > 0:
            column_types[column] = "float"
        elif counts["int"] > 0:
            column_types[column] = "int"
        else:
            column_types[column] = "empty"

    if count_rows:
        n_rows = max(_count_newlines(source) - 1, 0)
    else:
        n_rows = None

    looks_like = _guess_tabular_role(header, n_columns=len(header))

    return {
        "path": str(source),
        "kind": "tabular",
        "delimiter": "\\t" if delimiter == "\t" else delimiter,
        "has_bom": has_bom,
        "n_columns": len(header),
        "columns": header,
        "n_rows": n_rows,
        "sampled_rows": sampled,
        "column_types": column_types,
        "sample_values": sample_values,
        "looks_like": looks_like,
        "suggestions": suggest_for_tabular(header, looks_like),
    }


def _guess_tabular_role(header: Sequence[str], *, n_columns: int) -> str:
    """Roughly decide whether this table is Stage 1 input, output, a community table, or a localization table."""
    lowered = {str(column).strip().lower() for column in header}

    if {"observe_gene", "reference_gene"} <= lowered:
        return "clscore"
    if n_columns == 2 and {"community", "gene"} <= lowered:
        return "communities"
    if {"community", "region"} <= lowered:
        return "local_enrichment"
    if "gene" in lowered and ({"x", "y"} <= lowered or {"feature_name"} <= lowered):
        return "transcripts"
    if "gene" in lowered:
        return "gene_loc"
    if {"x", "y"} <= lowered:
        return "transcripts"
    return "unknown"


def suggest_for_tabular(
    header: Sequence[str], role: str | None = None
) -> dict[str, Any]:
    """Suggest CLI parameters based on the header.

    Args:
        header: Header column names.
        role: Already-determined table role; re-detected internally when ``None``.

    Returns:
        Suggestion dict that can be pasted straight into a command line.
    """
    if role is None:
        role = _guess_tabular_role(header, n_columns=len(header))

    suggestions: dict[str, Any] = {"role": role}

    if role == "clscore":
        missing = [c for c in CLSCORE_REQUIRED_COLUMNS if c not in header]
        suggestions["required_columns_present"] = not missing
        suggestions["missing_columns"] = missing
        suggestions["next"] = (
            "rnacola community -i <this file> -o ./out --pval-threshold 0.05"
        )
        return suggestions

    if role == "communities":
        suggestions["next"] = (
            "rnacola annotate -c <this file> -o ./out --email you@example.com"
        )
        return suggestions

    if role == "local_enrichment":
        suggestions["next"] = (
            "this file is produced by the region-enrichment step of "
            "`rnacola community --gene-loc ...` and needs no further input."
        )
        return suggestions

    if role == "transcripts":
        suggestions["gene_col"] = _pick_column(header, GENE_COLUMN_CANDIDATES)
        suggestions["x_col"] = _pick_column(header, X_COLUMN_CANDIDATES)
        suggestions["y_col"] = _pick_column(header, Y_COLUMN_CANDIDATES)
        suggestions["celltype_col"] = _pick_column(
            header, CELLTYPE_COLUMN_CANDIDATES
        )
        if suggestions["celltype_col"] is None:
            suggestions["warning"] = (
                "no cell type column found; if using --permutation-mode cell_type, "
                "specify --celltype-col explicitly, or switch to --permutation-mode global."
            )
        suggestions["next"] = (
            "rnacola clscore -i <this file> -o pair.result.tsv "
            "--n-permutations 100 "
            f"--gene-col {suggestions['gene_col']} "
            f"--x-col {suggestions['x_col']} "
            f"--y-col {suggestions['y_col']} "
            f"--celltype-col {suggestions['celltype_col']}"
        )
        return suggestions

    if role == "gene_loc":
        region_columns = [
            column
            for column in header
            if column not in GENE_LOC_METADATA_COLUMNS
        ]
        suggestions["gene_col"] = _pick_column(header, ("gene",))
        suggestions["region_columns"] = region_columns
        suggestions["next"] = (
            "rnacola community -c ./out/communities.tsv "
            "--gene-loc <this file> -o ./out"
        )
        return suggestions

    suggestions["next"] = (
        "cannot determine the role of this table; if it is a transcript table, "
        "specify columns explicitly with --gene-col/--x-col/--y-col/--celltype-col."
    )
    return suggestions


# ---------------------------------------------------------------------
# SpatialData zarr
# ---------------------------------------------------------------------


def _element_names(container: Any) -> list[str]:
    """Best-effort extraction of a name list from a spatialdata element container."""
    try:
        return [str(name) for name in container.keys()]
    except Exception:  # noqa: BLE001 - container types vary by version; fall through
        try:
            return [str(name) for name in container]
        except Exception:  # noqa: BLE001
            return []


def _describe_array(element: Any) -> dict[str, Any]:
    """Describe a DataArray / DataTree / array-like element.

    In spatialdata, Images / Labels are often ``DataTree`` (multi-resolution
    pyramids). DataTree's ``dims`` returns ``Frozen(ChainMap({dim: length}))``
    rather than a sequence of dim names; the real ``shape`` / ``dtype`` live on
    the variables of its ``.ds`` (Dataset). Peel back layers here to get as much
    useful info as possible.
    """
    info: dict[str, Any] = {"type": type(element).__name__}

    node = element

    # DataTree: drill down to the node that has .ds
    if hasattr(node, "children"):
        try:
            info["levels"] = [str(name) for name in node.children.keys()]
        except Exception:  # noqa: BLE001
            pass
        for name in list(getattr(node, "children", {}).keys()):
            child = node.children[name]
            if hasattr(child, "ds"):
                node = child
                break

    # Get shape / dtype from the Dataset variables
    dataset = getattr(node, "ds", None)
    if dataset is not None:
        try:
            variables = list(dataset.data_vars)
            if variables:
                first = dataset[variables[0]]
                info["dims"] = "".join(str(d) for d in first.dims)
                info["shape"] = [int(s) for s in first.shape]
                info["dtype"] = str(first.dtype)
                info["n_variables"] = len(variables)
                return info
        except Exception:  # noqa: BLE001
            pass

    # Fall back to DataArray's own attributes
    dims = getattr(node, "dims", None)
    if dims is not None:
        # DataArray dims is a tuple of dim names; DataTree's is Frozen(ChainMap)
        if isinstance(dims, tuple):
            info["dims"] = "".join(str(d) for d in dims)
        else:
            try:
                info["dims"] = ", ".join(
                    f"{key}={value}" for key, value in dict(dims).items()
                )
            except Exception:  # noqa: BLE001
                info["dims"] = str(dims)

    shape = getattr(node, "shape", None)
    if shape is not None:
        try:
            info["shape"] = [int(s) for s in shape]
        except (TypeError, ValueError):
            info["shape"] = str(shape)

    dtype = getattr(node, "dtype", None)
    if dtype is not None:
        info["dtype"] = str(dtype)

    return info


def inspect_spatialdata(
    zarr_path: str | Path,
    *,
    deep: bool = False,
) -> dict[str, Any]:
    """Inspect a SpatialData zarr: list keys and column names per element type.

    Args:
        zarr_path: SpatialData zarr directory.
        deep: When True, also compute actual point / shape row counts (slower).

    Returns:
        Metadata dict.

    Raises:
        FileNotFoundError: Path does not exist.
        RuntimeError: spatialdata unavailable and cannot fall back to directory walk.
    """
    source = Path(zarr_path)
    if not source.exists():
        raise FileNotFoundError(f"zarr directory does not exist: {source}")

    try:
        import spatialdata as sd
    except ImportError:
        return _inspect_zarr_raw(source)

    sdata = sd.read_zarr(str(source))

    meta: dict[str, Any] = {
        "path": str(source),
        "kind": "spatialdata",
        "spatialdata_version": getattr(sd, "__version__", None),
        "coordinate_systems": [],
        "elements": {
            "images": [],
            "labels": [],
            "points": [],
            "shapes": [],
            "tables": [],
        },
    }

    # Coordinate systems (attribute names differ across versions; try each)
    for attribute in ("coordinate_systems", "coordinate_system"):
        try:
            systems = getattr(sdata, attribute)
            if systems:
                meta["coordinate_systems"] = [str(s) for s in systems]
                break
        except Exception:  # noqa: BLE001
            continue

    # ---- Images / Labels ----
    for group in ("images", "labels"):
        try:
            container = getattr(sdata, group)
        except Exception:  # noqa: BLE001
            continue
        for name in _element_names(container):
            try:
                element = container[name]
            except Exception as exc:  # noqa: BLE001
                meta["elements"][group].append(
                    {"name": name, "error": f"{type(exc).__name__}: {exc}"}
                )
                continue
            entry = {"name": name, **_describe_array(element)}
            meta["elements"][group].append(entry)

    # ---- Points ----
    try:
        points_container = sdata.points
    except Exception:  # noqa: BLE001
        points_container = {}
    for name in _element_names(points_container):
        try:
            frame = points_container[name]
        except Exception as exc:  # noqa: BLE001
            meta["elements"]["points"].append(
                {"name": name, "error": f"{type(exc).__name__}: {exc}"}
            )
            continue

        columns = [str(c) for c in getattr(frame, "columns", [])]
        dtypes = {}
        try:
            dtypes = {str(c): str(t) for c, t in frame.dtypes.items()}
        except Exception:  # noqa: BLE001
            pass

        n_rows = None
        if deep:
            try:
                n_rows = int(len(frame))
            except Exception:  # noqa: BLE001
                n_rows = None

        meta["elements"]["points"].append(
            {
                "name": name,
                "n_columns": len(columns),
                "columns": columns,
                "dtypes": dtypes,
                "n_rows": n_rows,
                "backend": "dask" if hasattr(frame, "to_delayed") else "pandas",
            }
        )

    # ---- Shapes ----
    try:
        shapes_container = sdata.shapes
    except Exception:  # noqa: BLE001
        shapes_container = {}
    for name in _element_names(shapes_container):
        try:
            frame = shapes_container[name]
        except Exception as exc:  # noqa: BLE001
            meta["elements"]["shapes"].append(
                {"name": name, "error": f"{type(exc).__name__}: {exc}"}
            )
            continue
        columns = [str(c) for c in getattr(frame, "columns", [])]
        n_rows = None
        try:
            n_rows = int(len(frame))
        except Exception:  # noqa: BLE001
            pass
        meta["elements"]["shapes"].append(
            {
                "name": name,
                "n_rows": n_rows,
                "columns": columns,
                "index_name": getattr(frame.index, "name", None),
            }
        )

    # ---- Tables ----
    try:
        tables_container = sdata.tables
    except Exception:  # noqa: BLE001
        tables_container = {}
    for name in _element_names(tables_container):
        try:
            adata = tables_container[name]
        except Exception as exc:  # noqa: BLE001
            meta["elements"]["tables"].append(
                {"name": name, "error": f"{type(exc).__name__}: {exc}"}
            )
            continue

        obs_columns = [str(c) for c in getattr(adata.obs, "columns", [])]
        var_columns = [str(c) for c in getattr(adata.var, "columns", [])]
        obsm_keys = []
        try:
            obsm_keys = [str(k) for k in adata.obsm.keys()]
        except Exception:  # noqa: BLE001
            pass
        layers = []
        try:
            layers = [str(k) for k in adata.layers.keys()]
        except Exception:  # noqa: BLE001
            pass

        meta["elements"]["tables"].append(
            {
                "name": name,
                "shape": [int(adata.n_obs), int(adata.n_vars)],
                "obs_columns": obs_columns,
                "var_columns": var_columns,
                "obsm_keys": obsm_keys,
                "layers": layers,
                "obs_index_name": getattr(adata.obs.index, "name", None),
            }
        )

    meta["suggestions"] = suggest_for_spatialdata(meta)
    return meta


def _inspect_zarr_raw(zarr_path: Path) -> dict[str, Any]:
    """Degraded fallback when spatialdata is unavailable: walk the directory to list zarr keys.

    Only reports which keys exist, without column names or dtypes; but that is
    enough for users to know what to pass for ``--points-table``.
    """
    arrays: list[str] = []
    groups: list[str] = []

    for current, dirnames, filenames in os_walk(zarr_path):
        relative = Path(current).relative_to(zarr_path)
        if any(name in filenames for name in ("zarr.json", ".zarray")):
            if relative == Path("."):
                continue
            arrays.append(str(relative).replace("\\", "/"))
        elif any(name in filenames for name in (".zgroup",)):
            if relative == Path("."):
                continue
            groups.append(str(relative).replace("\\", "/"))

    return {
        "path": str(zarr_path),
        "kind": "spatialdata",
        "spatialdata_version": None,
        "degraded": True,
        "note": "spatialdata is not installed; only zarr keys are listed, without column names or dtypes.",
        "elements": {
            "images": [],
            "labels": [],
            "points": [{"name": name.split("/")[0]} for name in groups if "/" in name],
            "shapes": [],
            "tables": [],
        },
        "zarr_arrays": _truncate(sorted(arrays), 40),
        "zarr_groups": _truncate(sorted(groups), 40),
        "suggestions": {},
    }


def os_walk(root: Path):
    """Thin wrapper around ``os.walk`` to avoid importing os at module top."""
    import os

    return os.walk(root)


def suggest_for_spatialdata(meta: Mapping[str, Any]) -> dict[str, Any]:
    """Suggest CLI parameters based on zarr metadata.

    Key decision: whether the cell type column lives in the ``points`` table or
    in ``tables``' ``obs``. These two paths need completely different CLI flags.

    Args:
        meta: Return value of :func:`inspect_spatialdata`.

    Returns:
        Suggestion dict.
    """
    points = meta.get("elements", {}).get("points", [])
    tables = meta.get("elements", {}).get("tables", [])

    suggestions: dict[str, Any] = {}

    # Pick the points element most like a transcript table: must have gene and x/y columns
    chosen = None
    for entry in points:
        if entry.get("error"):
            continue
        columns = entry.get("columns") or []
        gene = _pick_column(columns, GENE_COLUMN_CANDIDATES)
        x = _pick_column(columns, X_COLUMN_CANDIDATES)
        y = _pick_column(columns, Y_COLUMN_CANDIDATES)
        if gene and x and y:
            chosen = entry
            break

    if chosen is None and points:
        # Fallback: take the first points table without an error
        for entry in points:
            if not entry.get("error"):
                chosen = entry
                break

    if chosen is None:
        suggestions["error"] = "no usable points table found."
        return suggestions

    columns = chosen.get("columns") or []
    suggestions["points_table"] = chosen["name"]
    suggestions["gene_col"] = _pick_column(columns, GENE_COLUMN_CANDIDATES)
    suggestions["x_col"] = _pick_column(columns, X_COLUMN_CANDIDATES)
    suggestions["y_col"] = _pick_column(columns, Y_COLUMN_CANDIDATES)
    suggestions["cell_id_col"] = _pick_column(columns, CELLID_COLUMN_CANDIDATES)

    celltype_in_points = _pick_column(columns, CELLTYPE_COLUMN_CANDIDATES)

    if celltype_in_points:
        suggestions["celltype_col"] = celltype_in_points
        suggestions["celltype_source"] = "points"
        suggestions["celltype_table"] = None
        suggestions["celltype_obs_col"] = None
        return suggestions

    # Cell types not in points -> look in tables obs
    for table in tables:
        if table.get("error"):
            continue
        obs_columns = table.get("obs_columns") or []
        celltype_obs = _pick_column(obs_columns, CELLTYPE_COLUMN_CANDIDATES)
        if celltype_obs:
            suggestions["celltype_col"] = celltype_obs
            suggestions["celltype_source"] = "table"
            suggestions["celltype_table"] = table["name"]
            suggestions["celltype_obs_col"] = celltype_obs
            obs_cell_id = _pick_column(obs_columns, CELLID_COLUMN_CANDIDATES)
            if obs_cell_id:
                suggestions["cell_id_obs_col"] = obs_cell_id
            break

    if "celltype_table" not in suggestions:
        # Neither points nor tables has cell types -> mark as none, don't mislead
        suggestions["celltype_source"] = "none"
        suggestions["celltype_col"] = None
        suggestions["celltype_table"] = None
        suggestions["celltype_obs_col"] = None
        suggestions["warning"] = (
            "neither the points table nor tables.obs has a cell type column; "
            "use --permutation-mode global, or supply your own annotation table."
        )

    return suggestions


def inspect_anndata(path: str | Path) -> dict[str, Any]:
    """Inspect an h5ad file: obs / var column names and shape.

    Mainly for the "cell type annotation table" case: the user has an h5ad and
    wants to know whether it can backfill cell_type for zarr transcripts.
    """
    source = Path(path)
    if not source.exists():
        raise FileNotFoundError(f"file does not exist: {source}")

    try:
        import anndata as ad
    except ImportError as exc:
        raise RuntimeError(
            "inspecting h5ad requires anndata; please run: pip install anndata"
        ) from exc

    adata = ad.read_h5ad(str(source), backed="r")

    obs_columns = [str(c) for c in adata.obs.columns]
    var_columns = [str(c) for c in adata.var.columns]

    meta: dict[str, Any] = {
        "path": str(source),
        "kind": "anndata",
        "shape": [int(adata.n_obs), int(adata.n_vars)],
        "obs_columns": obs_columns,
        "var_columns": var_columns,
        "obs_index_name": getattr(adata.obs.index, "name", None),
        "suggestions": {},
    }

    cell_id = _pick_column(obs_columns, CELLID_COLUMN_CANDIDATES)
    celltype = _pick_column(obs_columns, CELLTYPE_COLUMN_CANDIDATES)
    meta["suggestions"] = {
        "cell_id_col": cell_id,
        "celltype_col": celltype,
        "next": (
            "can serve as a cell type annotation source: map cell_id -> cell_type "
            "from obs back to the transcripts table."
            if cell_id and celltype
            else "did not find both cell_id and cell_type columns; cannot be used directly as an annotation source."
        ),
    }

    try:
        adata.file.close()
    except Exception:  # noqa: BLE001
        pass

    return meta


def inspect_any(
    path: str | Path,
    *,
    deep: bool = False,
    count_rows: bool = True,
    sample_rows: int = 200,
) -> dict[str, Any]:
    """Auto-detect the input type and return metadata.

    Args:
        path: Input path (zarr directory / h5ad / TSV / CSV).
        deep: Whether to count actual rows for SpatialData.
        count_rows: Whether to count total rows for tabular input.
        sample_rows: Number of sample rows for tabular input.

    Returns:
        Metadata dict.

    Raises:
        FileNotFoundError: Path does not exist.
        ValueError: Unrecognized input type.
    """
    kind = detect_kind(path)

    if kind == "spatialdata":
        return inspect_spatialdata(path, deep=deep)
    if kind == "anndata":
        return inspect_anndata(path)
    if kind == "tabular":
        return inspect_tabular(
            path, count_rows=count_rows, sample_rows=sample_rows
        )
    raise ValueError(
        f"unrecognized input type: {path} (neither a zarr directory nor a table file)"
    )


# ---------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------


def _rule(title: str = "", width: int = 78) -> str:
    """Build a titled separator rule."""
    if not title:
        return "=" * width
    return f"== {title} " + "=" * max(width - len(title) - 4, 0)


def render_report(meta: Mapping[str, Any]) -> str:
    """Render the metadata dict into readable text.

    Args:
        meta: Return value of :func:`inspect_any`.

    Returns:
        A multi-line string ready to print.
    """
    kind = meta.get("kind")
    if kind == "spatialdata":
        return _render_spatialdata(meta)
    if kind == "anndata":
        return _render_anndata(meta)
    return _render_tabular(meta)


def render_suggestions(meta: Mapping[str, Any]) -> str:
    """Render only the "suggested parameters / next step" section.

    Used by ``rnacola check --quiet``: users often only care about which
    parameters to pass, not the full element listing.

    Args:
        meta: Return value of :func:`inspect_any`.

    Returns:
        A multi-line string.
    """
    full = render_report(meta)
    lines = full.splitlines()

    # Find the last separator starting with "Suggestions" and slice to the end.
    start = None
    for index, line in enumerate(lines):
        stripped = line.strip()
        if stripped.startswith("==") and "Suggestions" in stripped:
            start = index
        elif stripped.startswith("Suggestions") and not stripped.startswith("=="):
            start = index

    if start is None:
        # Fallback: if there is no suggestions section, return the whole report
        return full.strip()

    return "\n".join(lines[start:]).strip()


def _render_tabular(meta: Mapping[str, Any]) -> str:
    lines: list[str] = []
    lines.append(_rule("Input"))
    lines.append(f"Path: {meta['path']}")
    lines.append(f"Type: tabular file (delimiter {meta['delimiter']})")
    lines.append(f"Header columns: {meta['n_columns']}")
    if meta.get("has_bom"):
        lines.append("Note: file has a UTF-8 BOM (automatically ignored by this tool)")
    if meta.get("n_rows") is None:
        lines.append("Data rows: not counted (--no-count-rows)")
    else:
        lines.append(f"Data rows: {meta['n_rows']}")
    lines.append(f"Detected role: {meta['looks_like']}")
    lines.append("")

    lines.append(_rule("Columns"))
    for column in meta["columns"]:
        ctype = meta["column_types"].get(column, "?")
        samples = meta["sample_values"].get(column, [])
        sample_text = ", ".join(samples[:3]) if samples else ""
        lines.append(f"  {column:<28} {ctype:<6} {sample_text}")
    lines.append("")

    suggestions = meta.get("suggestions", {})
    lines.append(_rule("Suggestions"))
    if suggestions.get("gene_col") is not None:
        lines.append(f"  --gene-col      {suggestions['gene_col']}")
        lines.append(f"  --x-col         {suggestions['x_col']}")
        lines.append(f"  --y-col         {suggestions['y_col']}")
        lines.append(f"  --celltype-col  {suggestions['celltype_col']}")
    if suggestions.get("region_columns"):
        lines.append(
            f"  Localization region columns ({len(suggestions['region_columns'])}): "
            + ", ".join(_truncate(suggestions["region_columns"], 12))
        )
    if suggestions.get("missing_columns"):
        lines.append(
            "  Missing required clscore columns: " + ", ".join(suggestions["missing_columns"])
        )
    if suggestions.get("warning"):
        lines.append(f"  Warning: {suggestions['warning']}")
    if suggestions.get("next"):
        lines.append("")
        lines.append("  Next step:")
        lines.append(f"    {suggestions['next']}")
    lines.append("")
    return "\n".join(lines)


def _render_spatialdata(meta: Mapping[str, Any]) -> str:
    lines: list[str] = []
    lines.append(_rule("Input"))
    lines.append(f"Path: {meta['path']}")
    version = meta.get("spatialdata_version") or "unknown"
    lines.append(f"Type: SpatialData zarr (spatialdata {version})")
    if meta.get("degraded"):
        lines.append(f"Note: {meta.get('note')}")
    if meta.get("coordinate_systems"):
        lines.append(
            "Coordinate systems: " + ", ".join(meta["coordinate_systems"])
        )
    lines.append("")

    elements = meta.get("elements", {})

    images = elements.get("images", [])
    lines.append(_rule(f"Images ({len(images)})"))
    for entry in images:
        if entry.get("error"):
            lines.append(f"  {entry['name']:<24} read failed: {entry['error']}")
            continue
        detail = (
            f"dims={entry.get('dims', '?')}  shape={entry.get('shape', '?')}  "
            f"dtype={entry.get('dtype', '?')}"
        )
        if entry.get("levels"):
            detail += f"  levels={len(entry['levels'])}"
        lines.append(f"  {entry['name']:<24} {detail}")
    lines.append("")

    labels = elements.get("labels", [])
    lines.append(_rule(f"Labels ({len(labels)})"))
    for entry in labels:
        if entry.get("error"):
            lines.append(f"  {entry['name']:<24} read failed: {entry['error']}")
            continue
        detail = (
            f"dims={entry.get('dims', '?')}  shape={entry.get('shape', '?')}"
        )
        if entry.get("levels"):
            detail += f"  levels={len(entry['levels'])}"
        lines.append(f"  {entry['name']:<24} {detail}")
    lines.append("")

    points = elements.get("points", [])
    lines.append(_rule(f"Points ({len(points)}) -- pick --points-table from here"))
    for entry in points:
        if entry.get("error"):
            lines.append(f"  {entry['name']:<24} read failed: {entry['error']}")
            continue
        lines.append(
            f"  [{entry['name']}]  n_columns={entry.get('n_columns', '?')}  "
            f"n_rows={entry.get('n_rows') if entry.get('n_rows') is not None else 'not counted'}  "
            f"backend={entry.get('backend', '?')}"
        )
        columns = entry.get("columns") or []
        dtypes = entry.get("dtypes") or {}
        for column in columns:
            dtype = dtypes.get(column, "")
            lines.append(f"      {column:<26} {dtype}")
    lines.append("")

    shapes = elements.get("shapes", [])
    lines.append(_rule(f"Shapes ({len(shapes)})"))
    for entry in shapes:
        if entry.get("error"):
            lines.append(f"  {entry['name']:<24} read failed: {entry['error']}")
            continue
        lines.append(
            f"  {entry['name']:<24} n_rows={entry.get('n_rows', '?')}  "
            f"columns={', '.join(entry.get('columns') or [])}"
        )
    lines.append("")

    tables = elements.get("tables", [])
    lines.append(_rule(f"Tables ({len(tables)}) -- cell type annotations usually live here"))
    for entry in tables:
        if entry.get("error"):
            lines.append(f"  {entry['name']:<24} read failed: {entry['error']}")
            continue
        shape = entry.get("shape") or [None, None]
        lines.append(
            f"  [{entry['name']}]  AnnData shape=({shape[0]}, {shape[1]})"
        )
        obs_columns = entry.get("obs_columns") or []
        lines.append(f"      obs columns ({len(obs_columns)}):")
        for column in _truncate(obs_columns, 40):
            lines.append(f"          {column}")
        var_columns = entry.get("var_columns") or []
        lines.append(
            f"      var columns ({len(var_columns)}): "
            + ", ".join(_truncate(var_columns, 12))
        )
        if entry.get("obsm_keys"):
            lines.append(
                "      obsm: " + ", ".join(entry["obsm_keys"])
            )
        if entry.get("layers"):
            lines.append("      layers: " + ", ".join(entry["layers"]))
    lines.append("")

    suggestions = meta.get("suggestions", {})
    lines.append(_rule("Suggestions"))
    if suggestions.get("error"):
        lines.append(f"  {suggestions['error']}")
        lines.append("")
        return "\n".join(lines)

    lines.append(f"  --points-table   {suggestions.get('points_table')}")
    lines.append(f"  --gene-col       {suggestions.get('gene_col')}")
    lines.append(f"  --x-col          {suggestions.get('x_col')}")
    lines.append(f"  --y-col          {suggestions.get('y_col')}")
    if suggestions.get("celltype_col"):
        lines.append(f"  --celltype-col   {suggestions.get('celltype_col')}")
    elif suggestions.get("celltype_source") == "none":
        lines.append("  --celltype-col   (none; this data has no cell type column)")
    lines.append(f"  --cell-id-col    {suggestions.get('cell_id_col')}")

    if suggestions.get("celltype_source") == "table" and suggestions.get(
        "celltype_table"
    ):
        lines.append("")
        lines.append(
            "  Note: cell types are not in the points table; backfill from tables:"
        )
        lines.append(
            f"    --celltype-table    {suggestions.get('celltype_table')}"
        )
        lines.append(
            f"    --celltype-obs-col  {suggestions.get('celltype_obs_col')}"
        )
        if suggestions.get("cell_id_obs_col"):
            lines.append(
                f"    --cell-id-obs-col   {suggestions['cell_id_obs_col']}"
            )
        lines.append("  Also consider filtering unassigned transcripts:")
        lines.append("    --drop-cell-ids UNASSIGNED")

    if suggestions.get("warning"):
        lines.append("")
        lines.append(f"  Warning: {suggestions['warning']}")

    # ---- Build the next command; use placeholders instead of literal None ----
    lines.append("")
    lines.append("  Next step (copy and run):")

    gene = suggestions.get("gene_col") or "<gene column>"
    x = suggestions.get("x_col") or "<x column>"
    y = suggestions.get("y_col") or "<y column>"
    celltype = suggestions.get("celltype_col")
    cell_id = suggestions.get("cell_id_col") or "<cell_id column>"

    command_lines = [
        f"    rnacola clscore -i {meta['path']} -o pair.result.tsv \\",
        f"        --points-table {suggestions.get('points_table')} \\",
        f"        --gene-col {gene} --x-col {x} --y-col {y} \\",
    ]

    if suggestions.get("celltype_source") == "table" and suggestions.get(
        "celltype_table"
    ):
        command_lines.append(
            f"        --cell-id-col {cell_id} \\"
        )
        command_lines.append(
            f"        --celltype-table {suggestions['celltype_table']} \\"
        )
        command_lines.append(
            f"        --celltype-obs-col {suggestions['celltype_obs_col']} \\"
        )
        command_lines.append("        --drop-cell-ids UNASSIGNED")
    elif celltype:
        command_lines.append(
            f"        --celltype-col {celltype} \\"
        )
        command_lines.append("        --drop-cell-ids UNASSIGNED")
    else:
        command_lines.append(
            "        --permutation-mode global"
        )
        lines.append(
            "  (this data has no cell type column, so global permutation mode is used)"
        )

    lines.extend(command_lines)
    lines.append("")
    return "\n".join(lines)


def _render_anndata(meta: Mapping[str, Any]) -> str:
    lines: list[str] = []
    lines.append(_rule("Input"))
    lines.append(f"Path: {meta['path']}")
    lines.append(
        f"Type: AnnData h5ad, shape=({meta['shape'][0]}, {meta['shape'][1]})"
    )
    lines.append("")

    lines.append(_rule(f"obs columns ({len(meta['obs_columns'])})"))
    for column in meta["obs_columns"]:
        lines.append(f"  {column}")
    lines.append("")

    lines.append(_rule(f"var columns ({len(meta['var_columns'])})"))
    for column in _truncate(meta["var_columns"], 30):
        lines.append(f"  {column}")
    lines.append("")

    suggestions = meta.get("suggestions", {})
    lines.append(_rule("Suggestions"))
    lines.append(f"  --cell-id-col   {suggestions.get('cell_id_col')}")
    lines.append(f"  --celltype-col  {suggestions.get('celltype_col')}")
    lines.append(f"  {suggestions.get('next', '')}")
    lines.append("")
    return "\n".join(lines)


def write_json(meta: Mapping[str, Any], path: str | Path) -> Path:
    """Write the metadata as JSON, for script consumption or archiving.

    Args:
        meta: Metadata dict.
        path: Output path.

    Returns:
        The path actually written.
    """
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(
        json.dumps(meta, ensure_ascii=False, indent=2, default=str),
        encoding="utf-8",
    )
    return target
