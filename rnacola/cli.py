#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""RNAcola v4 integrated command line.

Three changes compared with v3:

1. **New ``check``**: read the input (SpatialData zarr / h5ad / TSV / CSV),
   print its keys and columns, and directly suggest values for
   ``--points-table``, ``--gene-col``, ``--x-col``, ``--y-col``,
   ``--celltype-col``.
2. **``clscore`` accepts two input kinds**: it can still read the original
   TSV/CSV, and can now read a SpatialData zarr directory directly. For zarr
   you must give ``--points-table`` and the column names; if cell types live
   in ``tables``' ``obs``, backfill them with ``--celltype-table`` +
   ``--celltype-obs-col``.
3. **All ``--gene-col`` etc. flags are kept**: key names in both zarr and TSV
   vary by platform, so users must specify them explicitly; ``check`` merely
   helps find out what to fill in.

Subcommands::

    rnacola check            # input metadata inspection (new)
    rnacola clscore          # Stage 1: TSV or zarr -> colocalization TSV
    rnacola community        # Stage 2-1: Leiden community detection
    rnacola go-annotate      # Stage 2-2: DAVID GO functional enrichment
    rnacola local-annotate   # Stage 2-3: subcellular region enrichment
    rnacola lscore           # optional: single-cell localization scoring
    rnacola run              # chain clscore -> community -> go -> local

This version is **pure Python** with no C code.

Typical usage::

    # 0. First see what is inside the zarr
    rnacola check --input sample.zarr

    # 1. Run Stage 1 following check's suggestions
    rnacola clscore -i sample.zarr -o pair.result.tsv \\
        --points-table transcripts \\
        --gene-col feature_name --x-col x --y-col y \\
        --celltype-col cell_type \\
        --cell-id-col cell_id \\
        --celltype-table table --celltype-obs-col cell_type \\
        --drop-cell-ids UNASSIGNED

    # 2. The rest is the same as v3
    rnacola community -i pair.result.tsv -o ./out
    rnacola go-annotate -c ./out/communities.tsv -o ./out --email you@example.com
    rnacola local-annotate -c ./out/communities.tsv --gene-loc gene_loc.csv -o ./out
"""

from __future__ import annotations

import argparse
import csv
import logging
import os
import platform
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from ._version import __version__

LOGGER = logging.getLogger("rnacola")

# ---------------------------------------------------------------------
# Path constants
# ---------------------------------------------------------------------

PACKAGE_ROOT = Path(__file__).resolve().parent.parent

DEFAULT_CLSCORE_SCRIPT = PACKAGE_ROOT / "script" / "cal_clscore.py"
DEFAULT_RELEASE_DIR = PACKAGE_ROOT / "release"

DEFAULT_ENSG_MAP = "/mnt/dfc_data2/project/linyusen/database/02_hg/hg38/ensg_gene"

GENE_LOC_METADATA_COLUMNS = {"gene", "types", "count", "evidence_source"}

CLSCORE_REQUIRED_COLUMNS = [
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
]


# ---------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------


def _silence_third_party_warnings() -> None:
    """Silence deprecation warnings third-party libraries spew during import."""
    import warnings

    warnings.simplefilter("ignore")
    os.environ.setdefault("PYTHONWARNINGS", "ignore")


def configure_logging(level: str = "INFO") -> None:
    """Configure the unified log format ``[rnacola] LEVEL message``."""
    numeric = getattr(logging, str(level).upper(), logging.INFO)
    LOGGER.setLevel(numeric)
    LOGGER.handlers.clear()

    handler = logging.StreamHandler(stream=sys.stderr)
    handler.setLevel(numeric)
    handler.setFormatter(
        logging.Formatter(fmt="[rnacola] %(levelname)s %(message)s")
    )
    LOGGER.addHandler(handler)
    LOGGER.propagate = False

    if numeric > logging.DEBUG:
        _silence_third_party_warnings()


def _current_umask() -> int:
    """Read the current process umask (immediately restored after reading)."""
    current = os.umask(0)
    os.umask(current)
    return current


def _finalize_permissions(path: Path) -> None:
    """Set file permissions to ``0o666 & ~umask``.

    Files created by ``tempfile.mkstemp`` default to 0600; after
    ``os.replace`` the output file would be unreadable to the group. Fix the
    permissions once according to the umask.
    """
    try:
        os.chmod(path, 0o666 & ~_current_umask())
    except OSError:
        pass


def _atomic_write_csv(
    frame: Any,
    path: str | os.PathLike,
    *,
    sep: str = "\t",
    index: bool = False,
) -> Path:
    """Atomically write a DataFrame to CSV/TSV."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)

    handle = tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        newline="",
        dir=str(target.parent),
        prefix=f".{target.name}.",
        suffix=".tmp",
        delete=False,
    )
    temporary = Path(handle.name)
    try:
        with handle:
            frame.to_csv(handle, sep=sep, index=index)
        os.replace(temporary, target)
        _finalize_permissions(target)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise
    return target


def _missing_module(exc: ImportError) -> str:
    """Extract the missing module name from an ImportError (top-level package name)."""
    name = getattr(exc, "name", None) or ""
    return name.split(".")[0] if name else ""


def load_rnacola(require_david: bool = False):
    """Import RNAcola and location_enrichment, turning missing dependencies into readable hints."""
    if require_david:
        try:
            from suds.client import Client as _SudsClient  # noqa: F401
        except ImportError as exc:
            LOGGER.error(
                "go-annotate requires suds-py3; please run: pip install suds-py3"
            )
            raise SystemExit(2) from exc

        if not getattr(_SudsClient, "__module__", "").startswith("suds"):
            LOGGER.error(
                "go-annotate requires suds-py3; please run: pip install suds-py3"
            )
            raise SystemExit(2)

    try:
        from . import RNAcola, location_enrichment

        return RNAcola, location_enrichment

    except ImportError as exc:
        missing = _missing_module(exc)

        hints = {
            "suds": "pip install suds-py3",
            "minisom": "pip install minisom",
            "spatialdata": "pip install spatialdata spatialdata-plot",
            "igraph": "pip install python-igraph",
            "leidenalg": "pip install leidenalg",
            "anndata": "pip install anndata",
            "networkx": "pip install networkx",
            "seaborn": "pip install seaborn",
            "statsmodels": "pip install statsmodels",
            "shapely": "pip install shapely",
            "sklearn": "pip install scikit-learn",
        }
        hint = hints.get(missing, "pip install -e .")
        LOGGER.error(
            "failed to import rnacola; missing dependency %s; please run: %s",
            missing or exc,
            hint,
        )
        raise SystemExit(2) from exc


def _strip_bom(text: str) -> str:
    """Strip a leading UTF-8 BOM from a string."""
    return str(text).lstrip("\ufeff")


def _resolve_column_index(header: Sequence[str], spec: str) -> int:
    """Resolve a column name or 1-based column index to a 0-based index."""
    text = _strip_bom(str(spec).strip())
    cleaned_header = [_strip_bom(column).strip() for column in header]

    if text.isdigit():
        index = int(text) - 1
        if 0 <= index < len(cleaned_header):
            return index
        raise ValueError(
            f"column index {text} is out of header range ({len(cleaned_header)} columns)."
        )

    if text in cleaned_header:
        return cleaned_header.index(text)

    lowered = [column.lower() for column in cleaned_header]
    if text.lower() in lowered:
        return lowered.index(text.lower())

    raise ValueError(
        f"column {text!r} is not in the header; available columns: {cleaned_header}"
    )


# ---------------------------------------------------------------------
# Subcommand 0: check (new)
# ---------------------------------------------------------------------


def cmd_check(args: argparse.Namespace) -> int:
    """Run ``rnacola check``: print input metadata and suggested parameters.

    Args:
        args: Parsed command-line arguments.

    Returns:
        Process exit code.
    """
    from .metadata import (
        inspect_any,
        render_report,
        render_suggestions,
        write_json,
    )

    source = Path(args.input)
    if not source.exists():
        LOGGER.error("input does not exist: %s", source)
        return 2

    try:
        meta = inspect_any(
            source,
            deep=args.deep,
            count_rows=not args.no_count_rows,
            sample_rows=args.sample_rows,
        )
    except (ValueError, RuntimeError, FileNotFoundError) as exc:
        LOGGER.error("%s", exc)
        return 2

    report = render_report(meta)

    if args.json:
        LOGGER.info("metadata written to: %s", write_json(meta, args.json))
    elif args.json_only:
        print(report)
        return 0

    if args.output:
        target = Path(args.output)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(report, encoding="utf-8")
        LOGGER.info("report written to: %s", target)

    if args.quiet:
        # --quiet prints only "suggested parameters / next step" so the command can be copied directly
        print(render_suggestions(meta))
    else:
        print(report)

    return 0


# ---------------------------------------------------------------------
# Stage 1 input preparation
# ---------------------------------------------------------------------


def _zarr_params_given(args: argparse.Namespace) -> bool:
    """Return whether the user passed any zarr-specific parameters."""
    return any(
        [
            args.points_table,
            args.cell_id_col,
            args.celltype_table,
            args.celltype_obs_col,
            args.cell_id_obs_col,
            args.drop_cell_ids,
        ]
    )


def prepare_stage1_input(
    args: argparse.Namespace,
    source: Path,
    workdir: Path,
) -> tuple[Path, dict[str, Any] | None]:
    """Prepare the input as a 6-column CSV readable by Stage 1.

    Three paths:

    * TSV/CSV input with no columns specified -> use as-is (fastest, no copy).
    * TSV/CSV input with columns specified -> reorder into a temporary CSV.
    * zarr input -> extract the points table (backfilling obs cell types if
      needed) into a temporary CSV.

    Args:
        args: Arguments of the ``clscore`` subcommand.
        source: Input path.
        workdir: Temporary directory.

    Returns:
        Tuple ``(stage_input, stats)``; ``stats`` is ``None`` for the "use as-is" path.

    Raises:
        ValueError: Missing parameters or a column does not exist.
    """
    from .sources import is_spatialdata, prepare_stage1_input as prepare

    column_args = [args.gene_col, args.x_col, args.y_col, args.celltype_col]

    if is_spatialdata(source):
        # The gene / x / y columns must be given explicitly.
        # The cell type column is only needed for --permutation-mode cell_type:
        #   * when backfilling from obs, --celltype-obs-col handles it;
        #   * global mode does not need cell types at all.
        required_pairs = [
            ("--gene-col", args.gene_col),
            ("--x-col", args.x_col),
            ("--y-col", args.y_col),
        ]
        celltype_from_obs = bool(args.celltype_table) or bool(args.celltype_obs_col)
        needs_celltype = (
            args.permutation_mode == "cell_type" and not celltype_from_obs
        )
        if needs_celltype:
            required_pairs.append(("--celltype-col", args.celltype_col))

        missing = [name for name, value in required_pairs if not value]
        if missing:
            raise ValueError(
                f"zarr input requires explicit column names; missing: {', '.join(missing)}. "
                f"Run `rnacola check --input {source}` first to see available keys."
            )

        stage_input = workdir / "transcripts_from_zarr.csv"
        stats = prepare(
            source,
            stage_input,
            points_table=args.points_table,
            gene_col=args.gene_col,
            x_col=args.x_col,
            y_col=args.y_col,
            # Cell type column priority:
            #   1. --celltype-col (already in the points table)
            #   2. --celltype-obs-col (backfill from tables.obs)
            #   3. None -> sources writes constant "all", for --permutation-mode global
            celltype_col=(
                args.celltype_col
                or args.celltype_obs_col
                or None
            ),
            cell_id_col=args.cell_id_col,
            celltype_table=args.celltype_table,
            celltype_obs_col=args.celltype_obs_col,
            cell_id_obs_col=args.cell_id_obs_col,
            drop_cell_ids=args.drop_cell_ids,
        )
        return stage_input, stats

    # ---- Tabular input ----
    if not any(column_args):
        if _zarr_params_given(args):
            LOGGER.warning(
                "input is a tabular file; ignoring zarr-specific parameters (--points-table etc.)."
            )
        return source, None

    if not all(column_args):
        raise ValueError(
            "column reordering requires all of --gene-col, --x-col, --y-col, --celltype-col."
        )

    stage_input = workdir / "transcripts_reordered.csv"
    stats = prepare(
        source,
        stage_input,
        gene_col=args.gene_col,
        x_col=args.x_col,
        y_col=args.y_col,
        celltype_col=args.celltype_col,
        drop_cell_ids=args.drop_cell_ids,
    )
    return stage_input, stats


# ---------------------------------------------------------------------
# Stage 1 executable and command assembly
# ---------------------------------------------------------------------


def resolve_clscore_executable(
    backend: str,
    *,
    clscore_script: str | os.PathLike | None,
    release_dir: str | os.PathLike | None = None,
) -> list[str]:
    """Determine the invocation prefix for Stage 1."""
    if backend == "python":
        script = Path(clscore_script) if clscore_script else DEFAULT_CLSCORE_SCRIPT
        if not script.exists():
            LOGGER.error(
                "cannot find the Stage 1 Python implementation: %s (use --clscore-script to specify)",
                script,
            )
            raise SystemExit(2)
        return [sys.executable, str(script)]

    directory = Path(release_dir) if release_dir else DEFAULT_RELEASE_DIR
    system = platform.system().lower()

    if system == "windows":
        candidates = [directory / "clscore.exe"]
    else:
        candidates = [
            directory / "clscore-x86_64-unknown-linux-musl",
            directory / "clscore-x86_64-unknown-linux-gnu",
            directory / "clscore",
        ]

    for candidate in candidates:
        if candidate.exists():
            if system != "windows":
                candidate.chmod(candidate.stat().st_mode | 0o111)
            return [str(candidate)]

    LOGGER.error(
        "no usable C binary found under %s; tried: %s. "
        "v4 is a pure Python version; please use --backend python.",
        directory,
        [path.name for path in candidates],
    )
    raise SystemExit(2)


def build_clscore_command(args: argparse.Namespace, input_path: Path) -> list[str]:
    """Assemble the full Stage 1 command line from the parsed arguments."""
    prefix = resolve_clscore_executable(
        args.backend,
        clscore_script=args.clscore_script,
        release_dir=args.release_dir,
    )

    command: list[str] = [
        *prefix,
        "-i",
        str(input_path),
        "-o",
        str(args.output),
        "--tile-size",
        str(args.tile_size),
        "--max-radius",
        str(args.max_radius),
        "--radius-step",
        str(args.radius_step),
        "--n-permutations",
        str(args.n_permutations),
        "--permutation-mode",
        args.permutation_mode,
        "--n-workers",
        str(args.n_workers),
        "--min-observe-count",
        str(args.min_observe_count),
        "--eps",
        repr(args.eps),
        "--random-seed",
        str(args.random_seed),
    ]

    if args.select_cell:
        command.append("--select-cell")
        command.extend(args.select_cell)

    if args.pair_file:
        command.extend(["--pair-file", str(args.pair_file)])
    if args.no_reverse:
        command.append("--no-reverse")

    if args.checkpoint_dir:
        command.extend(["--checkpoint-dir", str(args.checkpoint_dir)])
    command.extend(["--checkpoint-every", str(args.checkpoint_every)])
    if args.no_resume:
        command.append("--no-resume")
    if args.clear_checkpoint:
        command.append("--clear-checkpoint")

    return command


def cmd_clscore(args: argparse.Namespace) -> int:
    """Run ``rnacola clscore``: convert TSV or zarr into colocalization results."""
    source = Path(args.input)
    if not source.exists():
        LOGGER.error("input does not exist: %s", source)
        return 2

    if args.pair_file and not Path(args.pair_file).exists():
        LOGGER.error("gene pair file does not exist: %s", args.pair_file)
        return 2

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)

    temp_dir = tempfile.TemporaryDirectory(prefix="rnacola_clscore_")
    workdir = Path(temp_dir.name)

    try:
        stage_input, stats = prepare_stage1_input(args, source, workdir)
    except (ValueError, RuntimeError, FileNotFoundError) as exc:
        LOGGER.error("input preparation failed: %s", exc)
        temp_dir.cleanup()
        return 2

    if stats is not None:
        LOGGER.info(
            "input converted: %s (%d rows -> %d rows, dropped %d rows)",
            stats.get("source"),
            stats.get("rows_in", 0),
            stats.get("rows_out", 0),
            stats.get("rows_in", 0) - stats.get("rows_out", 0),
        )
        if stats.get("source") == "spatialdata":
            LOGGER.info(
                "points table=%s, cell type source=%s",
                stats.get("points_table"),
                stats.get("celltype_source"),
            )
            if stats.get("unmapped_celltype"):
                LOGGER.warning(
                    "%d rows had no matching cell type and were filled as Unknown",
                    stats["unmapped_celltype"],
                )

    # If the user asked to keep the intermediate file, copy it out (for debugging)
    if args.keep_staged_input:
        kept = Path(args.keep_staged_input)
        kept.parent.mkdir(parents=True, exist_ok=True)
        import shutil

        shutil.copyfile(stage_input, kept)
        LOGGER.info("intermediate file kept: %s", kept)

    command = build_clscore_command(args, stage_input)

    LOGGER.info("equivalent command: %s", " ".join(command))
    LOGGER.info("starting Stage 1 computation (backend=%s)...", args.backend)

    try:
        completed = subprocess.run(command, check=False)
    except KeyboardInterrupt:
        LOGGER.warning("interrupted; Stage 1 keeps a checkpoint and the same command can resume.")
        temp_dir.cleanup()
        return 130
    except OSError as exc:
        LOGGER.error("cannot start the Stage 1 process: %s", exc)
        temp_dir.cleanup()
        return 2
    finally:
        temp_dir.cleanup()

    if completed.returncode != 0:
        LOGGER.error("Stage 1 exited with code %d.", completed.returncode)
        return completed.returncode

    output = Path(args.output)
    if not output.exists():
        LOGGER.error("Stage 1 reported success but the output file does not exist: %s", output)
        return 1

    rows = _count_data_rows(output)
    LOGGER.info("Stage 1 finished: %s (%d data rows)", output, rows)
    return 0


def _count_data_rows(path: Path) -> int:
    """Count data rows of a TSV (excluding the header)."""
    with path.open("r", encoding="utf-8", newline="") as handle:
        return max(sum(1 for _ in handle) - 1, 0)


# ---------------------------------------------------------------------
# Reading / writing community results
# ---------------------------------------------------------------------


def read_communities(path: str | os.PathLike) -> dict[int, list[str]]:
    """Read ``communities.tsv`` (two columns: community, gene)."""
    source = Path(path)
    if not source.exists():
        raise ValueError(f"community file does not exist: {source}")

    with source.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"community file is empty: {source}")

        missing = {"community", "gene"} - set(reader.fieldnames)
        if missing:
            raise ValueError(
                f"community file is missing columns: {sorted(missing)}; "
                f"actual header: {reader.fieldnames}"
            )

        communities: dict[int, list[str]] = {}
        for row in reader:
            raw_id = (row["community"] or "").strip()
            gene = (row["gene"] or "").strip()
            if not raw_id or not gene:
                continue

            try:
                community_id = int(raw_id)
            except ValueError:
                community_id = raw_id  # type: ignore[assignment]

            communities.setdefault(community_id, []).append(gene)

    return communities


def _read_gene_loc(path: str | os.PathLike) -> Any:
    """Read a localization table, supporting both "with index column" and "without index column" forms.

    RNAcola internally uses ``pd.read_csv(index_col=0)``, which requires the
    first column to be an index plus a separate ``gene`` column. But small
    hand-written tables often start directly with ``gene``. Normalize both into
    the internal form here, avoiding a "missing gene column" error caused by a
    missing index column.

    Args:
        path: Path to the localization table CSV.

    Returns:
        DataFrame with a ``gene`` column and several region columns.
    """
    import pandas as pd

    frame = pd.read_csv(path, index_col=0)
    if "gene" in frame.columns:
        return frame

    # The first column got swallowed as the index: restore it as a plain column and retry
    frame = pd.read_csv(path)
    if "gene" in frame.columns:
        return frame

    raise ValueError(
        f"localization table is missing the gene column; actual columns: {list(frame.columns)}. "
        f"Need a gene column plus several localization region columns (value 1 means belonging to that region)."
    )


def write_communities(
    communities: Mapping[Any, Iterable[str]],
    path: str | os.PathLike,
) -> Path:
    """Write the community mapping as a two-column TSV (community, gene)."""
    import pandas as pd

    records = []
    for community_id, genes in communities.items():
        for gene in sorted({str(g) for g in genes}):
            records.append({"community": community_id, "gene": gene})

    frame = pd.DataFrame(records, columns=["community", "gene"])
    if not frame.empty:
        frame = frame.sort_values(
            ["community", "gene"], kind="mergesort"
        ).reset_index(drop=True)

    return _atomic_write_csv(frame, path, sep="\t", index=False)


def _community_edge_counts(
    communities: Mapping[Any, Iterable[str]],
    graph: Any,
) -> dict[Any, int]:
    """Count edges of each community within its induced subgraph."""
    if graph is None:
        return {community_id: 0 for community_id in communities}

    counts: dict[Any, int] = {}
    for community_id, genes in communities.items():
        subgraph = graph.subgraph(set(str(g) for g in genes))
        counts[community_id] = subgraph.number_of_edges()
    return counts


# ---------------------------------------------------------------------
# Subcommand B: community
# ---------------------------------------------------------------------


def cmd_community(args: argparse.Namespace) -> int:
    """Run ``rnacola community``: read clscore results and perform Leiden clustering."""
    import pandas as pd

    RNAcola, _ = load_rnacola()

    clscore_path = Path(args.clscore)
    if not clscore_path.exists():
        LOGGER.error("clscore result does not exist: %s", clscore_path)
        return 2

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    LOGGER.info("reading clscore result: %s", clscore_path)
    rdata = RNAcola()
    rdata.read_clscore(clscore_path)

    LOGGER.info(
        "building the colocalization network and running Leiden clustering"
        " (pval_threshold=%s, resolution=%s, seed=%s)...",
        args.pval_threshold,
        args.resolution,
        args.random_seed,
    )
    communities = rdata.build_gene_colocation_communities(
        pval_threshold=args.pval_threshold,
        resolution=args.resolution,
        random_seed=args.random_seed,
    )

    if not communities:
        LOGGER.error(
            "no community detected: check the p_value column of the clscore result, "
            "or relax --pval-threshold."
        )
        return 1

    total_before = len(communities)
    dropped = {
        community_id: len(genes)
        for community_id, genes in communities.items()
        if len(genes) < args.min_community_size
    }
    if dropped:
        LOGGER.warning(
            "dropping %d communities smaller than --min-community-size=%d: %s",
            len(dropped),
            args.min_community_size,
            dict(sorted(dropped.items())),
        )
        communities = {
            community_id: genes
            for community_id, genes in communities.items()
            if len(genes) >= args.min_community_size
        }
        rdata.gene_colocation_community = communities

    if not communities:
        LOGGER.error(
            "all communities are smaller than --min-community-size=%d; nothing to output.",
            args.min_community_size,
        )
        return 1

    communities_path = write_communities(communities, outdir / "communities.tsv")
    LOGGER.info(
        "wrote %s (%d communities, %d genes)",
        communities_path,
        len(communities),
        sum(len(genes) for genes in communities.values()),
    )

    community_dir = outdir / "community"
    rdata.save_communities(output_dir=community_dir)

    edge_counts = _community_edge_counts(communities, rdata.gene_colocation_graph)
    summary = pd.DataFrame(
        [
            {
                "community": community_id,
                "n_genes": len(genes),
                "n_edges": edge_counts.get(community_id, 0),
            }
            for community_id, genes in sorted(
                communities.items(), key=lambda item: item[0]
            )
        ],
        columns=["community", "n_genes", "n_edges"],
    )
    summary_path = _atomic_write_csv(
        summary, outdir / "community_summary.tsv", sep="\t", index=False
    )

    LOGGER.info(
        "community detection done: %d originally, %d kept; summary at %s",
        total_before,
        len(communities),
        summary_path,
    )
    return 0


# ---------------------------------------------------------------------
# ENSG mapping
# ---------------------------------------------------------------------


def load_ensg_map(path: str | os.PathLike) -> tuple[dict[str, str], dict[str, str]]:
    """Parse the ``ensg_gene`` mapping file (``ENSG00000223972.5"DDX11L1`` format)."""
    source = Path(path)
    if not source.exists():
        raise ValueError(f"ENSG mapping file does not exist: {source}")

    gene_to_ensg: dict[str, str] = {}
    ensg_to_gene: dict[str, str] = {}

    with source.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            row = line.strip("\n").split('"')
            if len(row) < 2:
                continue

            ensg = row[0].split(".")[0].strip()
            gene = row[1].strip()
            if not ensg or not gene:
                continue

            gene_to_ensg[gene] = ensg
            ensg_to_gene[ensg] = gene

    return gene_to_ensg, ensg_to_gene


def _select_communities(
    communities: Mapping[Any, Iterable[str]],
    selector: str,
) -> dict[Any, list[str]]:
    """Filter communities by ``all`` or comma-separated community ids."""
    if str(selector).strip().lower() == "all":
        return {
            community_id: list(genes)
            for community_id, genes in communities.items()
        }

    wanted = []
    for token in str(selector).split(","):
        token = token.strip()
        if not token:
            continue
        try:
            wanted.append(int(token))
        except ValueError as exc:
            raise ValueError(
                f"--community expects all or comma-separated integers, got: {token!r}"
            ) from exc

    if not wanted:
        raise ValueError("--community cannot be empty.")

    available = set(communities)
    missing = [
        community_id for community_id in wanted if community_id not in available
    ]
    if missing:
        raise ValueError(
            f"community ids do not exist: {missing}; available ids: {sorted(available)}"
        )

    return {
        community_id: list(communities[community_id])
        for community_id in wanted
    }


# ---------------------------------------------------------------------
# Subcommand C: go-annotate
# ---------------------------------------------------------------------


def _read_gene_list(path: str | os.PathLike) -> list[str]:
    """Read a one-gene-per-line plain-text gene list (blank lines and comments skipped automatically)."""
    source = Path(path)
    if not source.exists():
        raise ValueError(f"gene list file does not exist: {source}")

    genes = []
    with source.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            gene = line.strip()
            if gene and not gene.startswith("#"):
                genes.append(gene)
    return genes


def cmd_go_annotate(args: argparse.Namespace) -> int:
    """Run ``rnacola go-annotate``: DAVID GO enrichment on community genes."""
    import pandas as pd

    if not args.email:
        LOGGER.error("go-annotate requires --email (your registered DAVID email).")
        return 2

    RNAcola, _ = load_rnacola(require_david=True)

    # 1. Get the gene groups to analyze
    if args.communities:
        try:
            all_communities = read_communities(args.communities)
        except ValueError as exc:
            LOGGER.error("%s", exc)
            return 2

        try:
            selected = _select_communities(all_communities, args.community)
        except ValueError as exc:
            LOGGER.error("%s", exc)
            return 2
    elif args.gene_list:
        try:
            genes = _read_gene_list(args.gene_list)
        except ValueError as exc:
            LOGGER.error("%s", exc)
            return 2
        selected = {0: genes}
    else:
        LOGGER.error("either --communities or --gene-list is required.")
        return 2

    if not selected:
        LOGGER.error("no communities to analyze.")
        return 1

    # 2. symbol -> ENSG
    try:
        gene_to_ensg, _ = load_ensg_map(args.ensg_map)
    except ValueError as exc:
        LOGGER.error("%s", exc)
        return 2

    LOGGER.info("loaded ENSG mapping table with %d records (%s)", len(gene_to_ensg), args.ensg_map)

    outdir = Path(args.outdir)
    go_dir = outdir / "go"
    go_dir.mkdir(parents=True, exist_ok=True)

    rdata = RNAcola()
    summary_rows = []

    for community_id, genes in sorted(selected.items(), key=lambda item: item[0]):
        ensg_list = []
        unmapped = []
        for gene in genes:
            ensg = gene_to_ensg.get(gene)
            if ensg:
                ensg_list.append(ensg)
            else:
                unmapped.append(gene)

        LOGGER.info(
            "community %s: %d genes, %d mapped, %d unmapped",
            community_id,
            len(genes),
            len(ensg_list),
            len(unmapped),
        )
        if unmapped:
            LOGGER.debug("unmapped genes: %s", unmapped)

        row: dict[str, Any] = {
            "community": community_id,
            "n_genes": len(genes),
            "n_mapped": len(ensg_list),
            "n_terms": 0,
            "top_term": "",
            "min_benjamini": None,
            "error": "",
        }

        if not ensg_list:
            row["error"] = "no ENSG to submit (all genes unmapped)"
            LOGGER.warning("community %s skipped: %s", community_id, row["error"])
            summary_rows.append(row)
            continue

        csv_path = go_dir / f"community_{community_id}_go.csv"
        png_path = go_dir / f"community_{community_id}_go.png"

        try:
            go_df = rdata.run_david_go(
                ensg_list,
                args.email,
                gene_id_type=args.gene_id_type,
                list_name=f"community_{community_id}",
                categories=args.categories,
                pval_threshold=args.pval_threshold,
                min_gene_count=args.min_gene_count,
                timeout=args.timeout,
            )
        except Exception as exc:  # noqa: BLE001 - one community failing must not abort the rest
            row["error"] = f"{type(exc).__name__}: {exc}"
            LOGGER.error("community %s DAVID query failed: %s", community_id, exc)
            summary_rows.append(row)
            continue

        _atomic_write_csv(go_df, csv_path, sep=",", index=False)
        row["n_terms"] = int(len(go_df))

        if not go_df.empty:
            ordered = go_df.copy()
            ordered["benjamini"] = pd.to_numeric(
                ordered["benjamini"], errors="coerce"
            )
            ordered = ordered.sort_values("benjamini")
            row["top_term"] = str(ordered.iloc[0]["termName"]).split("~")[-1]
            row["min_benjamini"] = float(ordered.iloc[0]["benjamini"])

            try:
                RNAcola.draw_go_plot(
                    go_df,
                    title=f"comm.{community_id}",
                    color=args.color,
                    figsize=tuple(args.figsize),
                    save_path=png_path,
                    top_n=args.top_n,
                )
                LOGGER.info("community %s: GO plot saved %s", community_id, png_path)
            except Exception as exc:  # noqa: BLE001 - plot failure must not affect the table
                LOGGER.warning(
                    "community %s GO plot failed (table saved): %s", community_id, exc
                )
        else:
            LOGGER.warning("community %s: DAVID returned no significant terms.", community_id)

        LOGGER.info("community %s: GO results saved %s", community_id, csv_path)
        summary_rows.append(row)

    summary = pd.DataFrame(
        summary_rows,
        columns=[
            "community",
            "n_genes",
            "n_mapped",
            "n_terms",
            "top_term",
            "min_benjamini",
            "error",
        ],
    )
    summary_path = _atomic_write_csv(
        summary, outdir / "go_summary.tsv", sep="\t", index=False
    )

    failed = int((summary["error"] != "").sum())
    LOGGER.info(
        "GO enrichment finished: %d communities, %d failed; summary at %s",
        len(summary),
        failed,
        summary_path,
    )
    return 0 if failed == 0 else 1


# ---------------------------------------------------------------------
# Subcommand D: local-annotate
# ---------------------------------------------------------------------


def cmd_local_annotate(args: argparse.Namespace) -> int:
    """Run ``rnacola local-annotate``: Fisher enrichment of communities x subcellular regions."""
    import pandas as pd

    RNAcola, location_enrichment = load_rnacola()

    try:
        communities = read_communities(args.communities)
    except ValueError as exc:
        LOGGER.error("%s", exc)
        return 2

    if not communities:
        LOGGER.error("the community file contains no genes.")
        return 1

    gene_loc_path = Path(args.gene_loc)
    if not gene_loc_path.exists():
        LOGGER.error("localization table does not exist: %s", gene_loc_path)
        return 2

    LOGGER.info("reading localization table: %s", gene_loc_path)
    try:
        frame = _read_gene_loc(gene_loc_path)
    except ValueError as exc:
        LOGGER.error("%s", exc)
        return 2

    region_columns = [
        column
        for column in frame.columns
        if column not in GENE_LOC_METADATA_COLUMNS
    ]
    if not region_columns:
        LOGGER.error("the localization table has no usable region columns.")
        return 2

    LOGGER.info("%d localization regions: %s", len(region_columns), region_columns)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    all_rows = []
    pvalue_map: dict[Any, dict[str, float]] = {}

    for region in region_columns:
        target_mask = frame[region].eq(args.target_value)
        target_genes = {
            str(gene) for gene in frame.loc[target_mask, "gene"].dropna()
        }

        LOGGER.debug("region %s: %d marker genes", region, len(target_genes))

        result = location_enrichment(
            communities=communities,
            target_genes=target_genes,
            alternative=args.alternative,
            fdr_method=args.fdr_method,
        )

        if result.empty:
            LOGGER.warning("region %s has no testable community (empty intersection).", region)
            continue

        for row in result.itertuples(index=False):
            all_rows.append(
                {
                    "community": row.community,
                    "region": region,
                    "comm_size": row.comm_size,
                    "target_in_comm": row.target_in_comm,
                    "target_fraction": row.target_fraction,
                    "expected_target": row.expected_target,
                    "enrichment": row.enrichment,
                    "odds_ratio": row.odds_ratio,
                    "p_value": row.p_value,
                    "p_adjusted": row.p_adjusted,
                    "enriched": bool(row.enriched),
                }
            )
            pvalue_map.setdefault(row.community, {})[region] = float(row.p_value)

    if not all_rows:
        LOGGER.error("no region produced usable enrichment results.")
        return 1

    table = pd.DataFrame(
        all_rows,
        columns=[
            "community",
            "region",
            "comm_size",
            "target_in_comm",
            "target_fraction",
            "expected_target",
            "enrichment",
            "odds_ratio",
            "p_value",
            "p_adjusted",
            "enriched",
        ],
    )
    table = table.sort_values(
        ["community", "region"], kind="mergesort"
    ).reset_index(drop=True)

    table_path = _atomic_write_csv(
        table, outdir / "local_enrichment.tsv", sep="\t", index=False
    )

    n_enriched = int(table["enriched"].sum())
    LOGGER.info(
        "region enrichment finished: %d rows, %d significant; results at %s",
        len(table),
        n_enriched,
        table_path,
    )

    heatmap_path = outdir / "local_heatmap.png"
    rdata = RNAcola()
    rdata.gene_colocation_community = {
        community_id: list(genes) for community_id, genes in communities.items()
    }
    rdata.community_enrich_data = dict(
        sorted(pvalue_map.items(), key=lambda item: item[0])
    )

    try:
        rdata.draw_community_enrich(
            save_path=heatmap_path,
            figsize=tuple(args.figsize),
            cmap=args.cmap,
            dpi=args.dpi,
        )
        LOGGER.info("heatmap saved: %s", heatmap_path)
    except Exception as exc:  # noqa: BLE001 - plot failure must not affect the table
        LOGGER.warning("heatmap drawing failed (table saved): %s", exc)

    return 0


# ---------------------------------------------------------------------
# Subcommand E: lscore (optional)
# ---------------------------------------------------------------------


def cmd_lscore(args: argparse.Namespace) -> int:
    """Run ``rnacola lscore``: compute single-cell gene localization scores from a zarr."""
    RNAcola, _ = load_rnacola()

    try:
        from spatialdata import read_zarr
    except ImportError:
        LOGGER.error("lscore requires spatialdata; please run: pip install spatialdata")
        return 2

    zarr_path = Path(args.zarr)
    if not zarr_path.exists():
        LOGGER.error("zarr directory does not exist: %s", zarr_path)
        return 2

    LOGGER.info("reading zarr: %s", zarr_path)
    sdata = read_zarr(str(zarr_path))

    rdata = RNAcola(
        images=sdata.images,
        labels=sdata.labels,
        points=sdata.points,
        shapes=sdata.shapes,
        tables=sdata.tables,
    )

    # 1. Determine which cells to score
    if args.cell_ids:
        cell_ids = [str(value) for value in args.cell_ids]
    else:
        if args.shapes not in rdata.shapes:
            LOGGER.error(
                "%r does not exist in shapes; available: %s",
                args.shapes,
                list(rdata.shapes),
            )
            return 2
        boundaries = rdata.shapes[args.shapes]
        column = (
            "cell_id" if "cell_id" in boundaries.columns else boundaries.columns[0]
        )
        cell_ids = [
            str(value) for value in boundaries[column].tolist()[: args.n_cells]
        ]

    if not cell_ids:
        LOGGER.error("no cells to score.")
        return 1

    LOGGER.info("computing lscore for %d cells...", len(cell_ids))

    try:
        adata = rdata.compute_cell_lscore(
            cell_ids,
            points_elements=args.points,
            element_name=args.element_name,
            region=args.region,
            cell_col=args.cell_col,
            gene_col=args.gene_col,
            x_col=args.x_col,
            y_col=args.y_col,
            num_workers=args.n_workers,
        )
    except Exception as exc:  # noqa: BLE001
        LOGGER.error("localization scoring failed: %s", exc)
        return 1

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    output = outdir / f"{args.element_name}.h5ad"

    adata.write_h5ad(output)
    LOGGER.info(
        "lscore finished: %s (%d cells x %d genes)",
        output,
        adata.n_obs,
        adata.n_vars,
    )
    return 0


# ---------------------------------------------------------------------
# Subcommand F: run
# ---------------------------------------------------------------------


def cmd_run(args: argparse.Namespace) -> int:
    """Run ``rnacola run``: chain clscore -> community -> go -> local.

    Stops if any stage fails, naming the failed stage in the log.
    """
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    clscore_output = (
        Path(args.clscore_output)
        if args.clscore_output
        else outdir / "pair.result.tsv"
    )

    # Stage 1
    LOGGER.info("=== stage 1/4: clscore ===")
    clscore_args = argparse.Namespace(
        input=args.input,
        output=str(clscore_output),
        backend=args.backend,
        clscore_script=args.clscore_script,
        release_dir=None,
        tile_size=args.tile_size,
        max_radius=args.max_radius,
        radius_step=args.radius_step,
        n_permutations=args.n_permutations,
        permutation_mode=args.permutation_mode,
        n_workers=args.n_workers,
        min_observe_count=args.min_observe_count,
        eps=args.eps,
        random_seed=args.random_seed,
        select_cell=args.select_cell,
        pair_file=args.pair_file,
        no_reverse=args.no_reverse,
        checkpoint_dir=None,
        checkpoint_every=1,
        no_resume=False,
        clear_checkpoint=False,
        gene_col=args.gene_col,
        x_col=args.x_col,
        y_col=args.y_col,
        celltype_col=args.celltype_col,
        points_table=args.points_table,
        cell_id_col=args.cell_id_col,
        celltype_table=args.celltype_table,
        celltype_obs_col=args.celltype_obs_col,
        cell_id_obs_col=args.cell_id_obs_col,
        drop_cell_ids=args.drop_cell_ids,
        keep_staged_input=None,
    )
    status = cmd_clscore(clscore_args)
    if status != 0:
        LOGGER.error("stage 1 (clscore) failed with exit code %d.", status)
        return status

    # Stage 2
    LOGGER.info("=== stage 2/4: community ===")
    community_args = argparse.Namespace(
        clscore=str(clscore_output),
        outdir=str(outdir),
        pval_threshold=args.pval_threshold,
        resolution=args.resolution,
        random_seed=args.random_seed,
        min_community_size=args.min_community_size,
    )
    status = cmd_community(community_args)
    if status != 0:
        LOGGER.error("stage 2 (community) failed with exit code %d.", status)
        return status

    communities_path = outdir / "communities.tsv"

    # Stage 3
    if args.email:
        LOGGER.info("=== stage 3/4: go-annotate ===")
        go_args = argparse.Namespace(
            communities=str(communities_path),
            gene_list=None,
            community=args.community,
            ensg_map=args.ensg_map,
            email=args.email,
            gene_id_type=args.gene_id_type,
            categories=args.categories,
            pval_threshold=args.go_pval_threshold,
            min_gene_count=args.go_min_gene_count,
            top_n=args.go_top_n,
            timeout=args.go_timeout,
            color=args.go_color,
            figsize=args.go_figsize,
            outdir=str(outdir),
        )
        status = cmd_go_annotate(go_args)
        if status != 0:
            LOGGER.warning("stage 3 (go-annotate) returned %d; continuing with later stages.", status)
    else:
        LOGGER.warning("--email not provided; skipping stage 3 (go-annotate).")

    # Stage 4
    if args.gene_loc:
        LOGGER.info("=== stage 4/4: local-annotate ===")
        local_args = argparse.Namespace(
            communities=str(communities_path),
            gene_loc=args.gene_loc,
            target_value=args.target_value,
            alternative=args.alternative,
            fdr_method=args.fdr_method,
            cmap=args.cmap,
            figsize=args.local_figsize,
            dpi=args.dpi,
            outdir=str(outdir),
        )
        status = cmd_local_annotate(local_args)
        if status != 0:
            LOGGER.error("stage 4 (local-annotate) failed with exit code %d.", status)
            return status
    else:
        LOGGER.warning("--gene-loc not provided; skipping stage 4 (local-annotate).")

    LOGGER.info("all stages finished; results directory: %s", outdir)
    return 0


# ---------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------


def _add_common_output(parser: argparse.ArgumentParser) -> None:
    """Add --outdir and --log-level to a subcommand."""
    parser.add_argument(
        "-o", "--outdir", required=True, help="Output directory (created automatically if missing)."
    )
    parser.add_argument(
        "--log-level",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        help="Log level (default INFO).",
    )


def _add_log_level(parser: argparse.ArgumentParser) -> None:
    """Add --log-level to a subcommand."""
    parser.add_argument(
        "--log-level",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        help="Log level (default INFO).",
    )


def _add_input_columns(parser: argparse.ArgumentParser) -> None:
    """Add input column parameters (shared by clscore and run).

    These parameters must be kept for both TSV and zarr input: key names vary
    by platform in both, so users must specify them. ``rnacola check`` suggests values.
    """
    parser.add_argument(
        "--gene-col",
        default=None,
        help="Gene column (name or 1-based index). Required for zarr input.",
    )
    parser.add_argument("--x-col", default=None, help="x coordinate column. Required for zarr input.")
    parser.add_argument("--y-col", default=None, help="y coordinate column. Required for zarr input.")
    parser.add_argument(
        "--celltype-col",
        default=None,
        help="Cell type column. Required for zarr input; if in tables.obs, give the obs column name.",
    )
    parser.add_argument(
        "--points-table",
        default=None,
        help=(
            "points table name of the zarr (e.g. transcripts). Auto-selected when omitted; "
            "this key varies by platform, check with `rnacola check`."
        ),
    )
    parser.add_argument(
        "--cell-id-col",
        default=None,
        help="cell id column in the points table (required when backfilling cell types from tables.obs).",
    )
    parser.add_argument(
        "--celltype-table",
        default=None,
        help="tables table name providing cell types (used when cell types are not in points).",
    )
    parser.add_argument(
        "--celltype-obs-col",
        default=None,
        help="Cell type column name in tables.obs.",
    )
    parser.add_argument(
        "--cell-id-obs-col",
        default=None,
        help="cell id column name in tables.obs (defaults to the obs index name).",
    )
    parser.add_argument(
        "--drop-cell-ids",
        nargs="*",
        default=None,
        help="cell id / cell type values to drop (e.g. UNASSIGNED).",
    )


def build_parser() -> argparse.ArgumentParser:
    """Build the complete argparse parser."""
    parser = argparse.ArgumentParser(
        prog="rnacola",
        description=(
            "RNAcola v4 integrated command line: input inspection + Stage 1 colocalization + "
            "Stage 2 community detection, GO enrichment and subcellular region enrichment. Pure Python."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Full pipeline example:\n"
            "  rnacola check --input sample.zarr\n"
            "  rnacola clscore -i sample.zarr -o pair.result.tsv \\\n"
            "      --points-table transcripts --gene-col feature_name \\\n"
            "      --x-col x --y-col y --celltype-col cell_type\n"
            "  rnacola community -i pair.result.tsv -o ./out\n"
            "  rnacola go-annotate -c ./out/communities.tsv -o ./out --email you@example.com\n"
            "  rnacola local-annotate -c ./out/communities.tsv --gene-loc gene_loc.csv -o ./out\n"
        ),
    )
    parser.add_argument(
        "--version", action="version", version=f"rnacola {__version__}"
    )

    subparsers = parser.add_subparsers(dest="command", metavar="<command>")

    # ---------------- check ----------------
    check = subparsers.add_parser(
        "check",
        help="Inspect input metadata: list keys and columns in zarr / TSV and suggest parameters",
        description=(
            "Read input and print its structure: SpatialData zarr lists keys and columns under "
            "images / labels / points / shapes / tables; tabular files list header, "
            "row count and column types. Finally suggests values for --points-table / --gene-col / --x-col / "
            "--y-col / --celltype-col."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  rnacola check --input sample.zarr\n"
            "  rnacola check --input sample.zarr --deep --json meta.json\n"
            "  rnacola check --input transcripts.csv --sample-rows 500\n"
        ),
    )
    check.add_argument(
        "-i", "--input", required=True, help="Input path (zarr directory / h5ad / TSV / CSV)."
    )
    check.add_argument(
        "--deep",
        action="store_true",
        help="For zarr, also count actual rows of points tables (slower).",
    )
    check.add_argument(
        "--no-count-rows",
        action="store_true",
        help="For tabular input, skip counting total rows (fast header peek only).",
    )
    check.add_argument(
        "--sample-rows",
        type=int,
        default=200,
        help="Number of sample rows for column type inference (default 200).",
    )
    check.add_argument(
        "--json", default=None, help="Write metadata as JSON to the given path."
    )
    check.add_argument(
        "--json-only",
        action="store_true",
        help="Print the rendered text as JSON (for pipelines).",
    )
    check.add_argument(
        "--output", default=None, help="Save the readable report as a text file."
    )
    check.add_argument(
        "--quiet", action="store_true", help="Do not print the report; only write files."
    )
    _add_log_level(check)
    check.set_defaults(func=cmd_check)

    # ---------------- clscore ----------------
    clscore = subparsers.add_parser(
        "clscore",
        help="Stage 1: compute gene-pair colocalization (supports TSV/CSV and SpatialData zarr)",
        description=(
            "Compute gene-pair colocalization. Input can be a transcript CSV/TSV or a "
            "SpatialData zarr directory. Column names vary by platform for both input kinds, "
            "so --gene-col / --x-col / --y-col / --celltype-col must be given explicitly; "
            "run `rnacola check` first to see available keys."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Example (TSV input, columns already aligned):\n"
            "  rnacola clscore -i transcripts.csv -o pair.result.tsv \\\n"
            "      --n-permutations 100\n\n"
            "Example (TSV input, columns need reordering):\n"
            "  rnacola clscore -i gene_loc.v2.csv -o pair.tsv \\\n"
            "      --gene-col feature_name --x-col x --y-col y \\\n"
            "      --celltype-col cell_type\n\n"
            "Example (zarr input, cell types in the points table):\n"
            "  rnacola clscore -i sample.zarr -o pair.tsv \\\n"
            "      --points-table transcripts \\\n"
            "      --gene-col feature_name --x-col x --y-col y \\\n"
            "      --celltype-col cell_type --drop-cell-ids UNASSIGNED\n\n"
            "Example (zarr input, cell types in tables.obs):\n"
            "  rnacola clscore -i sample.zarr -o pair.tsv \\\n"
            "      --points-table transcripts \\\n"
            "      --gene-col feature_name --x-col x --y-col y \\\n"
            "      --celltype-col cell_type --cell-id-col cell_id \\\n"
            "      --celltype-table table --celltype-obs-col cell_type \\\n"
            "      --drop-cell-ids UNASSIGNED\n"
        ),
    )
    clscore.add_argument(
        "-i", "--input", required=True, help="Input (transcript CSV/TSV or zarr directory)."
    )
    clscore.add_argument(
        "-o", "--output", required=True, help="Output TSV (10-column colocalization results)."
    )
    _add_input_columns(clscore)
    clscore.add_argument(
        "--keep-staged-input",
        default=None,
        help="Save the converted 6-column intermediate CSV to the given path (for debugging).",
    )
    clscore.add_argument(
        "--tile-size", type=int, default=100, help="Spatial tile size (default 100)."
    )
    clscore.add_argument(
        "--max-radius", type=float, default=2.0, help="Max radius (default 2.0)."
    )
    clscore.add_argument(
        "--radius-step", type=float, default=0.2, help="Radius step (default 0.2)."
    )
    clscore.add_argument(
        "--n-permutations", type=int, default=100, help="Number of permutations (default 100)."
    )
    clscore.add_argument(
        "--permutation-mode",
        default="cell_type",
        choices=["global", "cell_type"],
        help="Permutation mode (default cell_type).",
    )
    clscore.add_argument(
        "--n-workers", type=int, default=5, help="Number of worker processes (default 5)."
    )
    clscore.add_argument(
        "--min-observe-count",
        type=int,
        default=5,
        help="Minimum transcripts per gene (default 5).",
    )
    clscore.add_argument(
        "--eps", type=float, default=1e-12, help="Numerical epsilon (default 1e-12)."
    )
    clscore.add_argument(
        "--random-seed", type=int, default=42, help="Random seed (default 42)."
    )
    clscore.add_argument(
        "--select-cell",
        nargs="*",
        default=None,
        help="Keep only these cell types; omit to use all.",
    )
    clscore.add_argument(
        "--pair-file",
        default=None,
        help="Two-column CSV (observe_gene,reference_gene); compute only these gene pairs.",
    )
    clscore.add_argument(
        "--no-reverse",
        action="store_true",
        help="With --pair-file: do not add the reverse pairs automatically.",
    )
    clscore.add_argument(
        "--checkpoint-dir", default=None, help="Checkpoint directory (defaults to output directory)."
    )
    clscore.add_argument(
        "--checkpoint-every",
        type=int,
        default=1,
        help="Write a checkpoint every N permutations (default 1).",
    )
    clscore.add_argument(
        "--no-resume", action="store_true", help="Ignore an existing checkpoint and recompute."
    )
    clscore.add_argument(
        "--clear-checkpoint", action="store_true", help="Delete the checkpoint after success."
    )
    clscore.add_argument(
        "--backend",
        default="python",
        choices=["python"],
        help="Stage 1 implementation (v4 is pure Python, only python is supported).",
    )
    clscore.add_argument(
        "--clscore-script",
        default=None,
        help="Path to cal_clscore.py (default: auto-locate script/cal_clscore.py in the project).",
    )
    clscore.add_argument(
        "--release-dir",
        default=None,
        help="(unused in v4; kept for compatibility with old scripts).",
    )
    _add_log_level(clscore)
    clscore.set_defaults(func=cmd_clscore)

    # ---------------- community ----------------
    community = subparsers.add_parser(
        "community",
        help="Stage 2-1: build the colocalization network and cluster communities with Leiden",
        description=(
            "Read Stage 1's TSV, build a graph by p-value threshold, cluster communities "
            "with Leiden, and export communities.tsv, the community edge table and a summary."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Example:\n"
            "  rnacola community -i pair.result.tsv -o ./out \\\n"
            "      --pval-threshold 0.05 --resolution 1.0 --random-seed 42\n"
        ),
    )
    community.add_argument("-i", "--clscore", required=True, help="TSV output from Stage 1.")
    _add_common_output(community)
    community.add_argument(
        "--pval-threshold", type=float, default=0.05, help="p-value threshold for graph construction (default 0.05)."
    )
    community.add_argument(
        "--resolution", type=float, default=1.0, help="Leiden resolution (default 1.0)."
    )
    community.add_argument(
        "--random-seed", type=int, default=42, help="Leiden random seed (default 42)."
    )
    community.add_argument(
        "--min-community-size",
        type=int,
        default=1,
        help="Minimum genes per community; smaller ones are dropped with a warning (default 1).",
    )
    community.set_defaults(func=cmd_community)

    # ---------------- go-annotate ----------------
    go = subparsers.add_parser(
        "go-annotate",
        help="Stage 2-2: DAVID GO functional enrichment on community genes",
        description=(
            "Map each community's gene symbols to ENSG, submit to DAVID, "
            "and output a GO table and bar plot per community plus a summary table."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Example:\n"
            "  rnacola go-annotate -c ./out/communities.tsv -o ./out \\\n"
            "      --email you@example.com --community 1\n\n"
            "  Or give a gene list directly:\n"
            "  rnacola go-annotate --gene-list genes.txt -o ./out \\\n"
            "      --email you@example.com\n"
        ),
    )
    go.add_argument("-c", "--communities", default=None, help="Path to communities.tsv.")
    go.add_argument(
        "--gene-list", default=None, help="One-gene-per-line list file (alternative to -c)."
    )
    go.add_argument(
        "--community",
        default="all",
        help="Communities to analyze: all or comma-separated ids (default all).",
    )
    go.add_argument(
        "--ensg-map", default=DEFAULT_ENSG_MAP, help="Path to the symbol -> ENSG mapping table."
    )
    go.add_argument("--email", required=True, help="Registered DAVID email.")
    go.add_argument(
        "--gene-id-type", default="ENSEMBL_GENE_ID", help="DAVID gene ID type."
    )
    go.add_argument(
        "--categories",
        default="GOTERM_BP_DIRECT,GOTERM_CC_DIRECT,GOTERM_MF_DIRECT",
        help="DAVID category string (default: three GO DIRECT groups).",
    )
    go.add_argument(
        "--pval-threshold", type=float, default=0.1, help="DAVID p-value threshold (default 0.1)."
    )
    go.add_argument(
        "--min-gene-count", type=int, default=2, help="Minimum genes per term (default 2)."
    )
    go.add_argument(
        "--top-n", type=int, default=10, help="Number of terms shown in the plot (default 10)."
    )
    go.add_argument(
        "--timeout", type=int, default=120, help="SOAP timeout in seconds (default 120)."
    )
    go.add_argument("--color", default="aquamarine", help="GO bar plot color.")
    go.add_argument(
        "--figsize",
        nargs=2,
        type=float,
        default=[7.0, 3.0],
        metavar=("W", "H"),
        help="GO plot size (default 7 3).",
    )
    _add_common_output(go)
    go.set_defaults(func=cmd_go_annotate)

    # ---------------- local-annotate ----------------
    local = subparsers.add_parser(
        "local-annotate",
        help="Stage 2-3: Fisher enrichment of communities x subcellular regions",
        description=(
            "Apply Fisher's exact test to each subcellular region of each community "
            "using the localization marker table, and output the full long statistics table and heatmap."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Example:\n"
            "  rnacola local-annotate -c ./out/communities.tsv \\\n"
            "      --gene-loc gene_loc.csv -o ./out\n"
        ),
    )
    local.add_argument("-c", "--communities", required=True, help="Path to communities.tsv.")
    local.add_argument(
        "--gene-loc", required=True, help="APEX localization marker table CSV (must contain a gene column)."
    )
    local.add_argument(
        "--target-value",
        type=float,
        default=1,
        help="Value in a localization column meaning 'belongs to this region' (default 1).",
    )
    local.add_argument(
        "--alternative",
        default="greater",
        choices=["greater", "less", "two-sided"],
        help="Fisher test alternative hypothesis (default greater).",
    )
    local.add_argument(
        "--fdr-method", default="fdr_bh", help="Multiple testing correction method (default fdr_bh)."
    )
    local.add_argument("--cmap", default="Reds", help="Heatmap colormap (default Reds).")
    local.add_argument(
        "--figsize",
        nargs=2,
        type=float,
        default=[5.0, 6.0],
        metavar=("W", "H"),
        help="Heatmap size (default 5 6).",
    )
    local.add_argument("--dpi", type=int, default=300, help="Heatmap DPI (default 300).")
    _add_common_output(local)
    local.set_defaults(func=cmd_local_annotate)

    # ---------------- lscore ----------------
    lscore = subparsers.add_parser(
        "lscore",
        help="Optional: compute single-cell gene localization scores from a zarr (requires spatialdata)",
        description=(
            "Read a SpatialData zarr, compute gene localization scores for the given cells, "
            "and save results as CSV."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Example:\n"
            "  rnacola lscore --zarr sample.zarr -o ./out \\\n"
            "      --points transcripts --shapes cell_boundaries --n-cells 10\n"
        ),
    )
    lscore.add_argument("--zarr", required=True, help="SpatialData zarr directory.")
    _add_common_output(lscore)
    lscore.add_argument(
        "--points", default="transcripts", help="points element name (default transcripts)."
    )
    lscore.add_argument(
        "--shapes",
        default="cell_boundaries",
        help="shapes element name used to get cell_id (default cell_boundaries).",
    )
    lscore.add_argument(
        "--cell-ids", nargs="*", default=None, help="Explicit list of cell IDs."
    )
    lscore.add_argument(
        "--n-cells", type=int, default=10, help="Take the first N when cell-ids is not given (default 10)."
    )
    lscore.add_argument(
        "--element-name", default="gene_loc", help="Result table name (default gene_loc)."
    )
    lscore.add_argument(
        "--region", default="cell_boundaries", help="shapes element name the results relate to."
    )
    lscore.add_argument(
        "--cell-col", default="cell_id", help="cell ID column name."
    )
    lscore.add_argument("--gene-col", default="feature_name", help="Gene column name.")
    lscore.add_argument("--x-col", default="x", help="x column name.")
    lscore.add_argument("--y-col", default="y", help="y column name.")
    lscore.add_argument("--n-workers", type=int, default=32, help="Number of worker processes.")
    lscore.set_defaults(func=cmd_lscore)

    # ---------------- run ----------------
    run = subparsers.add_parser(
        "run",
        help="Chain clscore -> community -> go -> local in one command",
        description=(
            "Run the four stages in order. Stop on any stage failure and name the failed stage; "
            "skip GO when --email is missing, and skip region enrichment when --gene-loc is missing."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Example (zarr input):\n"
            "  rnacola run -i sample.zarr -o ./out \\\n"
            "      --points-table transcripts --gene-col feature_name \\\n"
            "      --x-col x --y-col y --celltype-col cell_type \\\n"
            "      --cell-id-col cell_id --celltype-table table \\\n"
            "      --celltype-obs-col cell_type --drop-cell-ids UNASSIGNED \\\n"
            "      --n-permutations 100 --email you@example.com \\\n"
            "      --gene-loc gene_loc.csv\n"
        ),
    )
    run.add_argument("-i", "--input", required=True, help="Input (CSV/TSV or zarr directory).")
    _add_common_output(run)
    _add_input_columns(run)
    run.add_argument(
        "--clscore-output",
        default=None,
        help="Stage 1 output path (default <outdir>/pair.result.tsv).",
    )
    run.add_argument(
        "--backend", default="python", choices=["python"], help="Stage 1 implementation."
    )
    run.add_argument("--clscore-script", default=None, help="Path to cal_clscore.py.")
    run.add_argument("--tile-size", type=int, default=100, help="Spatial tile size.")
    run.add_argument("--max-radius", type=float, default=2.0, help="Max radius.")
    run.add_argument("--radius-step", type=float, default=0.2, help="Radius step.")
    run.add_argument("--n-permutations", type=int, default=100, help="Number of permutations.")
    run.add_argument(
        "--permutation-mode",
        default="cell_type",
        choices=["global", "cell_type"],
        help="Permutation mode.",
    )
    run.add_argument("--n-workers", type=int, default=5, help="Number of worker processes.")
    run.add_argument("--min-observe-count", type=int, default=5, help="Minimum transcripts per gene.")
    run.add_argument("--eps", type=float, default=1e-12, help="Numerical epsilon.")
    run.add_argument("--random-seed", type=int, default=42, help="Random seed.")
    run.add_argument("--select-cell", nargs="*", default=None, help="Keep only these cell types.")
    run.add_argument("--pair-file", default=None, help="Compute only these gene pairs.")
    run.add_argument("--no-reverse", action="store_true", help="Do not add reverse pairs.")

    run.add_argument(
        "--pval-threshold", type=float, default=0.05, help="p-value threshold for graph construction."
    )
    run.add_argument("--resolution", type=float, default=1.0, help="Leiden resolution.")
    run.add_argument(
        "--min-community-size", type=int, default=1, help="Minimum genes per community."
    )

    run.add_argument("--email", default=None, help="Registered DAVID email (omit to skip GO).")
    run.add_argument(
        "--ensg-map", default=DEFAULT_ENSG_MAP, help="Path to the symbol -> ENSG mapping table."
    )
    run.add_argument(
        "--community", default="all", help="Communities to analyze: all or comma-separated ids."
    )
    run.add_argument(
        "--gene-id-type", default="ENSEMBL_GENE_ID", help="DAVID gene ID type."
    )
    run.add_argument(
        "--categories",
        default="GOTERM_BP_DIRECT,GOTERM_CC_DIRECT,GOTERM_MF_DIRECT",
        help="DAVID category string.",
    )
    run.add_argument(
        "--go-pval-threshold", type=float, default=0.1, help="DAVID p-value threshold."
    )
    run.add_argument("--go-min-gene-count", type=int, default=2, help="Minimum genes per term.")
    run.add_argument("--go-top-n", type=int, default=10, help="Number of terms shown in the GO plot.")
    run.add_argument("--go-timeout", type=int, default=120, help="SOAP timeout in seconds.")
    run.add_argument("--go-color", default="aquamarine", help="GO plot color.")
    run.add_argument(
        "--go-figsize", nargs=2, type=float, default=[7.0, 3.0], metavar=("W", "H"),
        help="GO plot size.",
    )

    run.add_argument("--gene-loc", default=None, help="Localization table (omit to skip region enrichment).")
    run.add_argument("--target-value", type=float, default=1, help="Target value in localization columns.")
    run.add_argument(
        "--alternative",
        default="greater",
        choices=["greater", "less", "two-sided"],
        help="Fisher alternative hypothesis.",
    )
    run.add_argument("--fdr-method", default="fdr_bh", help="Multiple testing correction method.")
    run.add_argument("--cmap", default="Reds", help="Heatmap colormap.")
    run.add_argument(
        "--local-figsize", nargs=2, type=float, default=[5.0, 6.0], metavar=("W", "H"),
        help="Heatmap size.",
    )
    run.add_argument("--dpi", type=int, default=300, help="Heatmap DPI.")
    run.set_defaults(func=cmd_run)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Command-line entry point."""
    parser = build_parser()
    args = parser.parse_args(argv)

    if not getattr(args, "command", None):
        parser.print_help()
        return 0

    configure_logging(getattr(args, "log_level", "INFO"))

    try:
        return int(args.func(args))
    except SystemExit:
        raise
    except KeyboardInterrupt:
        LOGGER.warning("interrupted.")
        return 130
    except Exception as exc:  # noqa: BLE001 - top-level catch to avoid a bare traceback
        LOGGER.error("%s: %s", type(exc).__name__, exc)
        if LOGGER.isEnabledFor(logging.DEBUG):
            LOGGER.exception("Detailed traceback:")
        return 1


if __name__ == "__main__":
    sys.exit(main())
