#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Unified input sources: convert TSV or SpatialData zarr into a 6-column CSV
that Stage 1 can read.

Stage 1 (``cal_clscore.py``) reads input by **fixed column positions**:

    row[0] = gene
    row[1] = x
    row[2] = y
    row[5] = cell_type

So whether the input is TSV or zarr, it must end up in this layout.

The two paths differ:

* **TSV**: column names are given by the user via ``--gene-col`` etc.; a
  streaming read/write keeps memory usage constant.
* **zarr**: pull the transcript table from ``sdata.points[table]`` and select
  columns by user-specified names; if cell types are not in the points table,
  backfill from ``sdata.tables[table].obs`` by cell_id. This usually requires
  ``compute()`` on the points table into memory, so process one sample at a
  time rather than concatenating all samples at once.

This module is purely functional: it only reads input and writes a temporary
CSV, never modifying any raw data.
"""

from __future__ import annotations

import csv
import os
from pathlib import Path
from typing import Any, Sequence

# Fixed column names expected by Stage 1
STAGE1_COLUMNS = ("gene", "x", "y", "z", "unused", "cell_type")

# Values meaning "not assigned to any cell"; dropped by default
DEFAULT_DROP_CELL_IDS = ("UNASSIGNED",)


# ---------------------------------------------------------------------
# Column resolution
# ---------------------------------------------------------------------


def strip_bom(text: str) -> str:
    """Strip a leading UTF-8 BOM from a string."""
    return str(text).lstrip("\ufeff")


def resolve_column(columns: Sequence[str], spec: str | int) -> str:
    """Resolve a column name or 1-based index to the actual column name.

    Args:
        columns: Actual column names.
        spec: Column name (case-insensitive) or 1-based index.

    Returns:
        The matching original column name.

    Raises:
        ValueError: If the column cannot be resolved.
    """
    cleaned = [strip_bom(str(column)).strip() for column in columns]
    text = strip_bom(str(spec)).strip()

    if text.isdigit():
        index = int(text) - 1
        if 0 <= index < len(cleaned):
            return columns[index]
        raise ValueError(
            f"column index {text} out of range ({len(cleaned)} columns): {cleaned}"
        )

    if text in cleaned:
        return columns[cleaned.index(text)]

    lowered = [column.lower() for column in cleaned]
    if text.lower() in lowered:
        return columns[lowered.index(text.lower())]

    raise ValueError(f"column {text!r} not found; available columns: {cleaned}")


# ---------------------------------------------------------------------
# TSV / CSV path
# ---------------------------------------------------------------------


def _sniff_delimiter(path: Path) -> str:
    """Detect the delimiter: content first, then file extension."""
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        first_line = handle.readline()
    cleaned = first_line.lstrip("\ufeff")
    if "\t" in cleaned:
        return "\t"
    if "," in cleaned:
        return ","
    if path.suffix.lower() in (".tsv", ".tab"):
        return "\t"
    return ","


def convert_tabular(
    input_path: str | os.PathLike,
    output_path: str | os.PathLike,
    *,
    gene_col: str,
    x_col: str,
    y_col: str,
    celltype_col: str,
    drop_cell_ids: Sequence[str] | None = None,
) -> dict[str, Any]:
    """Reorder any transcript table into the Stage 1 6-column layout (streaming).

    Args:
        input_path: Raw CSV / TSV.
        output_path: Reordered CSV.
        gene_col: Gene column (name or 1-based index).
        x_col: x column.
        y_col: y column.
        celltype_col: Cell type column.
        drop_cell_ids: Cell type values to drop (e.g. ``UNASSIGNED``).

    Returns:
        Stats dict: ``rows_in``, ``rows_out``, ``dropped``, ``delimiter``.

    Raises:
        FileNotFoundError: Input does not exist.
        ValueError: Input is empty or a column is missing.
    """
    source = Path(input_path)
    target = Path(output_path)

    if not source.exists():
        raise FileNotFoundError(f"input file does not exist: {source}")

    delimiter = _sniff_delimiter(source)
    drop_set = {str(value) for value in (drop_cell_ids or ())}

    target.parent.mkdir(parents=True, exist_ok=True)

    rows_in = 0
    rows_out = 0
    dropped = 0

    with source.open("r", encoding="utf-8", errors="replace", newline="") as fin:
        reader = csv.reader(fin, delimiter=delimiter)
        header = next(reader, None)
        if header is None:
            raise ValueError(f"input file is empty: {source}")

        header = [strip_bom(str(column)).strip() for column in header]
        gene_index = header.index(resolve_column(header, gene_col))
        x_index = header.index(resolve_column(header, x_col))
        y_index = header.index(resolve_column(header, y_col))
        celltype_index = header.index(resolve_column(header, celltype_col))
        needed = max(gene_index, x_index, y_index, celltype_index)

        with target.open("w", encoding="utf-8", newline="") as fout:
            writer = csv.writer(fout)
            writer.writerow(STAGE1_COLUMNS)

            for row in reader:
                rows_in += 1
                if len(row) <= needed:
                    continue

                celltype = row[celltype_index].strip()
                if drop_set and celltype in drop_set:
                    dropped += 1
                    continue

                gene = strip_bom(row[gene_index]).strip()
                if not gene:
                    dropped += 1
                    continue

                writer.writerow(
                    [
                        gene,
                        row[x_index],
                        row[y_index],
                        "0",
                        "x",
                        celltype,
                    ]
                )
                rows_out += 1

    return {
        "source": "tabular",
        "delimiter": "\\t" if delimiter == "\t" else delimiter,
        "rows_in": rows_in,
        "rows_out": rows_out,
        "dropped": dropped,
    }


# ---------------------------------------------------------------------
# SpatialData zarr path
# ---------------------------------------------------------------------


def list_points_tables(zarr_path: str | os.PathLike) -> list[str]:
    """List all points table names in the zarr.

    Args:
        zarr_path: SpatialData zarr directory.

    Returns:
        List of table names; empty list if spatialdata is unavailable.
    """
    try:
        import spatialdata as sd
    except ImportError:
        return []

    try:
        sdata = sd.read_zarr(str(zarr_path))
        return [str(name) for name in sdata.points.keys()]
    except Exception:  # noqa: BLE001 - let the caller report read failures
        return []


def _resolve_points_table(sdata: Any, points_table: str | None) -> str:
    """Determine which points table to read.

    Args:
        sdata: SpatialData object.
        points_table: User-specified table name; auto-selected when ``None``.

    Returns:
        Table name.

    Raises:
        ValueError: The table does not exist, or auto-selection failed.
    """
    available = [str(name) for name in sdata.points.keys()]
    if not available:
        raise ValueError("this zarr contains no points tables.")

    if points_table:
        if points_table not in available:
            raise ValueError(
                f"points table {points_table!r} does not exist; available tables: {available}. "
                f"Run `rnacola check` to inspect the full metadata."
            )
        return points_table

    # Auto-select: prefer one named transcripts, otherwise take the first
    for name in available:
        if name.lower() in ("transcripts", "transcript", "points"):
            return name
    return available[0]


def convert_spatialdata(
    zarr_path: str | os.PathLike,
    output_path: str | os.PathLike,
    *,
    points_table: str | None = None,
    gene_col: str,
    x_col: str,
    y_col: str,
    celltype_col: str | None = None,
    cell_id_col: str | None = None,
    celltype_table: str | None = None,
    celltype_obs_col: str | None = None,
    cell_id_obs_col: str | None = None,
    drop_cell_ids: Sequence[str] | None = None,
    chunk_rows: int = 2_000_000,
) -> dict[str, Any]:
    """Convert a SpatialData zarr transcript table into the Stage 1 6-column CSV.

    Cell types come from three sources, in priority order:

    1. **obs backfill**: ``--celltype-table`` + ``--celltype-obs-col``, joined
       via ``--cell-id-col`` / ``--cell-id-obs-col``.
    2. **Already in the points table**: use the column given by
       ``--celltype-col``.
    3. **Neither**: pass ``celltype_col=None``; a constant ``"all"`` is then
       written, to be used with ``--permutation-mode global``.

    Args:
        zarr_path: SpatialData zarr directory.
        output_path: Output CSV.
        points_table: Points table name; auto-selected when ``None``.
        gene_col: Gene column in the points table.
        x_col: x column.
        y_col: y column.
        celltype_col: Cell type column name; ``None`` means the data has no
            cell types.
        cell_id_col: Cell id column in the points table (used for the join).
        celltype_table: tables table name providing cell types.
        celltype_obs_col: Cell type column in tables.obs.
        cell_id_obs_col: Cell id column in tables.obs (defaults to the index name).
        drop_cell_ids: Cell ids to drop (e.g. ``UNASSIGNED``).
        chunk_rows: Rows per chunk (effective for the pandas backend).

    Returns:
        Stats dict.

    Raises:
        FileNotFoundError: The zarr does not exist.
        RuntimeError: spatialdata is unavailable.
        ValueError: A table or column does not exist.
    """
    source = Path(zarr_path)
    if not source.exists():
        raise FileNotFoundError(f"zarr directory does not exist: {source}")

    try:
        import spatialdata as sd
    except ImportError as exc:
        raise RuntimeError(
            "reading zarr requires spatialdata; please run: pip install spatialdata"
        ) from exc

    sdata = sd.read_zarr(str(source))
    table_name = _resolve_points_table(sdata, points_table)
    frame = sdata.points[table_name]

    columns = [str(column) for column in frame.columns]
    gene_column = resolve_column(columns, gene_col)
    x_column = resolve_column(columns, x_col)
    y_column = resolve_column(columns, y_col)

    # ---- Determine the cell type source ----
    celltype_from_obs = bool(celltype_table) or bool(celltype_obs_col)
    constant_celltype: str | None = None

    if celltype_from_obs:
        if not celltype_table:
            raise ValueError(
                "using cell types from obs also requires --celltype-table."
            )
        if not celltype_obs_col:
            raise ValueError(
                "using cell types from obs also requires --celltype-obs-col."
            )
        if not cell_id_col:
            raise ValueError(
                "backfilling cell types from obs requires --cell-id-col (the id column in the points table)."
            )

        available_tables = [str(name) for name in sdata.tables.keys()]
        if celltype_table not in available_tables:
            raise ValueError(
                f"tables table {celltype_table!r} does not exist; available tables: {available_tables}."
            )

        adata = sdata.tables[celltype_table]
        obs = adata.obs

        obs_cell_id = cell_id_obs_col or getattr(obs.index, "name", None)
        if obs_cell_id and obs_cell_id in obs.columns:
            id_series = obs[obs_cell_id]
        else:
            # cell id is stored in the index
            id_series = obs.index.to_series()

        if celltype_obs_col not in obs.columns:
            raise ValueError(
                f"obs column {celltype_obs_col!r} does not exist; available obs columns: "
                f"{[str(c) for c in obs.columns]}"
            )

        celltype_series = obs[celltype_obs_col]
        id_to_type = dict(
            zip(id_series.astype(str), celltype_series.astype(str))
        )

        cell_id_column = resolve_column(columns, cell_id_col)
    elif celltype_col:
        celltype_column = resolve_column(columns, celltype_col)
        id_to_type = None
        cell_id_column = (
            resolve_column(columns, cell_id_col) if cell_id_col else None
        )
    else:
        # No cell types: emit a constant for global permutation mode
        constant_celltype = "all"
        id_to_type = None
        cell_id_column = (
            resolve_column(columns, cell_id_col) if cell_id_col else None
        )

    drop_set = {str(value) for value in (drop_cell_ids or ())}

    target = Path(output_path)
    target.parent.mkdir(parents=True, exist_ok=True)

    rows_in = 0
    rows_out = 0
    dropped_unassigned = 0
    dropped_empty_gene = 0
    unmapped_celltype = 0

    # ---- Write in chunks to avoid computing the whole table at once ----
    #
    # Note: dask DataFrame .iloc only supports column selection, not row
    # slicing, so iterate over partitions one by one. Each partition is
    # written out and released right after compute().
    with target.open("w", encoding="utf-8", newline="") as fout:
        writer = csv.writer(fout)
        writer.writerow(STAGE1_COLUMNS)

        for block in _iter_blocks(frame, chunk_rows):
            genes = block[gene_column].astype(str)
            xs = block[x_column]
            ys = block[y_column]

            cell_id_list = (
                block[cell_id_column].astype(str).tolist()
                if cell_id_column
                else [None] * len(block)
            )

            if id_to_type is not None:
                celltypes = [
                    id_to_type.get(identifier) for identifier in cell_id_list
                ]
            elif constant_celltype is not None:
                # No cell type info in the data: fill with a constant for global permutation mode
                celltypes = [constant_celltype] * len(block)
            else:
                celltypes = block[celltype_column].astype(str).tolist()

            for gene, xv, yv, celltype, cell_id in zip(
                genes.tolist(),
                xs.tolist(),
                ys.tolist(),
                celltypes,
                cell_id_list,
            ):
                rows_in += 1

                if drop_set:
                    identifier = celltype if cell_id_column is None else cell_id
                    if str(identifier) in drop_set:
                        dropped_unassigned += 1
                        continue

                gene_text = strip_bom(str(gene)).strip()
                if not gene_text:
                    dropped_empty_gene += 1
                    continue

                try:
                    x_float = float(xv)
                    y_float = float(yv)
                except (TypeError, ValueError):
                    dropped_empty_gene += 1
                    continue

                if x_float != x_float or y_float != y_float:  # NaN check
                    dropped_empty_gene += 1
                    continue

                # Count unmapped cell types only on rows that were not dropped;
                # otherwise rows like UNASSIGNED that are meant to be dropped
                # would inflate the count.
                if celltype is None:
                    unmapped_celltype += 1
                    celltype_text = "Unknown"
                else:
                    celltype_text = str(celltype)

                writer.writerow(
                    [gene_text, x_float, y_float, "0", "x", celltype_text]
                )
                rows_out += 1

    if constant_celltype is not None:
        celltype_source = "constant"
    elif celltype_from_obs:
        celltype_source = "table"
    else:
        celltype_source = "points"

    return {
        "source": "spatialdata",
        "points_table": table_name,
        "celltype_source": celltype_source,
        "rows_in": rows_in,
        "rows_out": rows_out,
        "dropped_unassigned": dropped_unassigned,
        "dropped_empty_gene": dropped_empty_gene,
        "unmapped_celltype": unmapped_celltype,
    }


def _iter_blocks(frame: Any, chunk_rows: int):
    """Iterate over a dask or pandas DataFrame in chunks.

    For dask DataFrame, pull each partition and ``compute()`` it; for pandas
    DataFrame, slice directly. Both backends can thus run in constant memory.

    Args:
        frame: A dask or pandas DataFrame.
        chunk_rows: Rows per chunk for the pandas backend (ignored by dask,
            which follows its partitions).

    Yields:
        pandas DataFrame chunks.
    """
    # dask: has a partitions attribute
    if hasattr(frame, "partitions"):
        n_partitions = getattr(frame, "npartitions", 1)
        for index in range(n_partitions):
            block = frame.partitions[index]
            try:
                block = block.compute()
            except Exception:  # noqa: BLE001
                pass
            if len(block):
                yield block
        return

    # pandas: slice directly
    try:
        total = len(frame)
    except TypeError:
        total = 0

    if total == 0:
        return

    for start in range(0, total, chunk_rows):
        yield frame.iloc[start : start + chunk_rows]


# ---------------------------------------------------------------------
# Unified entry point
# ---------------------------------------------------------------------


def is_spatialdata(path: str | os.PathLike) -> bool:
    """Return whether the input is a SpatialData zarr directory."""
    source = Path(path)
    if not source.is_dir():
        return False
    markers = ("zarr.json", ".zgroup", ".zattrs")
    if any((source / marker).exists() for marker in markers):
        return True
    return any(
        (source / name).is_dir()
        for name in ("points", "tables", "shapes", "images", "labels")
    )


def prepare_stage1_input(
    input_path: str | os.PathLike,
    output_path: str | os.PathLike,
    *,
    gene_col: str,
    x_col: str,
    y_col: str,
    celltype_col: str | None = None,
    points_table: str | None = None,
    cell_id_col: str | None = None,
    celltype_table: str | None = None,
    celltype_obs_col: str | None = None,
    cell_id_obs_col: str | None = None,
    drop_cell_ids: Sequence[str] | None = None,
) -> dict[str, Any]:
    """Convert any input (TSV / zarr) into the Stage 1 6-column CSV.

    Args:
        input_path: Input path.
        output_path: Output CSV.
        gene_col: Gene column.
        x_col: x column.
        y_col: y column.
        celltype_col: Cell type column; ``None`` means the data has no cell
            types (supported only for zarr input, written as constant ``"all"``).
        points_table: Points table name in the zarr.
        cell_id_col: Cell id column in the zarr.
        celltype_table: tables table name providing cell types.
        celltype_obs_col: obs column holding the cell types.
        cell_id_obs_col: Cell id column in obs.
        drop_cell_ids: Values to drop.

    Returns:
        Stats dict.

    Raises:
        FileNotFoundError: Input does not exist.
        ValueError: Missing parameters or column does not exist.
    """
    source = Path(input_path)
    if not source.exists():
        raise FileNotFoundError(f"input does not exist: {source}")

    if is_spatialdata(source):
        return convert_spatialdata(
            source,
            output_path,
            points_table=points_table,
            gene_col=gene_col,
            x_col=x_col,
            y_col=y_col,
            celltype_col=celltype_col,
            cell_id_col=cell_id_col,
            celltype_table=celltype_table,
            celltype_obs_col=celltype_obs_col,
            cell_id_obs_col=cell_id_obs_col,
            drop_cell_ids=drop_cell_ids,
        )

    if not celltype_col:
        raise ValueError(
            "tabular (TSV/CSV) input requires --celltype-col; "
            "only zarr input may omit it (written as constant all)."
        )

    return convert_tabular(
        source,
        output_path,
        gene_col=gene_col,
        x_col=x_col,
        y_col=y_col,
        celltype_col=celltype_col,
        drop_cell_ids=drop_cell_ids,
    )
