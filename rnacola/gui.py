#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Web GUI for the RNAcola command line (``rnacola gui``), built with Dash.

Design goals
------------
* **Dash only**: the UI is a normal Dash app (``dash.html`` / ``dash.dcc``),
  so it can be themed or extended like any other Dash project.
* **One tab per existing sub-command**: check / clscore / community /
  annotate.  Nothing is reimplemented here -- pressing
  *Start* runs ``python -m rnacola <sub-command> ...`` in a subprocess and the
  log is streamed back to the page.
* **Pipeline hand-over**: when a stage finishes successfully the parameters
  of the next stage (input paths, output directories) are filled in
  automatically -- unless the user has already typed something there -- so a
  full pipeline only needs *Start* clicks.
* **Everything lands in one working directory**: ``./temp`` relative to the
  directory the server was started in, unless ``--workdir`` is given; the
  page can switch it at runtime.  Intermediate files (check metadata, staged
  input, checkpoints, logs) and results all live under it.

Usage::

    rnacola gui                          # http://0.0.0.0:7464, workdir ./temp
    rnacola gui --port 8000 --workdir /data/run1
    rnacola gui --no-browser             # remote server
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import socket
import subprocess
import sys
import threading
import time
import uuid
import webbrowser
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping, Sequence

from ._version import __version__

PACKAGE_ROOT = Path(__file__).resolve().parent.parent

DEFAULT_HOST = "0.0.0.0"
DEFAULT_PORT = 7464
DEFAULT_WORKDIR_NAME = "temp"

LOG_LEVELS = ["DEBUG", "INFO", "WARNING", "ERROR"]
MAX_LOG_CHARS = 200_000

# ---------------------------------------------------------------------
# Stage / field schema
# ---------------------------------------------------------------------
#
# ``default`` may contain the ``{workdir}`` placeholder, substituted with the
# current working directory.  ``type`` is one of:
# path, text, int, float, bool, select, list, pair.

STAGES: list[dict[str, Any]] = [
    {
        "id": "check",
        "command": "check",
        "title": "Check 输入检查",
        "summary": "读取输入（zarr / h5ad / TSV / CSV），列出键与列名，并给出 clscore 的参数建议。",
        "fields": [
            {
                "key": "input",
                "flag": "--input",
                "label": "输入路径",
                "type": "path",
                "required": True,
                "group": "基本",
                "help": "SpatialData zarr 目录 / h5ad / TSV / CSV。",
            },
            {
                "key": "deep",
                "flag": "--deep",
                "label": "深度模式（统计 points 实际行数）",
                "type": "bool",
                "group": "基本",
                "help": "zarr 输入时统计真实行数，较慢。",
            },
            {
                "key": "json",
                "flag": "--json",
                "label": "元数据 JSON 输出",
                "type": "path",
                "default": "{workdir}/check/meta.json",
                "group": "基本",
                "help": "完成后读取该 JSON，把建议参数填入 clscore 选项卡。",
            },
            {
                "key": "output",
                "flag": "--output",
                "label": "可读报告输出",
                "type": "path",
                "default": "{workdir}/check/report.txt",
                "group": "基本",
                "help": "把文本报告另存一份。",
            },
            {"key": "no_count_rows", "flag": "--no-count-rows", "label": "不统计总行数（表格输入）", "type": "bool", "group": "高级"},
            {"key": "sample_rows", "flag": "--sample-rows", "label": "类型推断采样行数", "type": "int", "default": 200, "group": "高级"},
            {"key": "quiet", "flag": "--quiet", "label": "只输出建议参数", "type": "bool", "group": "高级"},
        ],
    },
    {
        "id": "clscore",
        "command": "clscore",
        "title": "clscore 共定位",
        "summary": "Stage 1：计算基因对共定位，输出 10 列结果表（优先使用 release/rnacola-c 加速）。",
        "fields": [
            {
                "key": "input",
                "flag": "--input",
                "label": "输入路径",
                "type": "path",
                "required": True,
                "group": "基本",
                "help": "转录本 CSV/TSV 或 SpatialData zarr 目录。",
            },
            {
                "key": "output",
                "flag": "--output",
                "label": "输出 TSV",
                "type": "path",
                "required": True,
                "default": "{workdir}/clscore/pair.result.tsv",
                "group": "基本",
                "help": "完成后自动填入 community 选项卡。",
            },
            {
                "key": "backend",
                "flag": "--backend",
                "label": "计算后端",
                "type": "select",
                "choices": ["auto", "c", "python"],
                "default": "auto",
                "group": "基本",
                "help": "auto 优先 release/rnacola-c，不可用时回退 Python。",
            },
            {"key": "gene_col", "flag": "--gene-col", "label": "基因列", "type": "text", "group": "输入列", "help": "列名或 1 起始列号；zarr 输入必填。"},
            {"key": "x_col", "flag": "--x-col", "label": "x 列", "type": "text", "group": "输入列"},
            {"key": "y_col", "flag": "--y-col", "label": "y 列", "type": "text", "group": "输入列"},
            {"key": "celltype_col", "flag": "--celltype-col", "label": "细胞类型列", "type": "text", "group": "输入列"},
            {"key": "points_table", "flag": "--points-table", "label": "points 表名", "type": "text", "group": "输入列", "help": "zarr 的 points 元素名，如 transcripts。"},
            {"key": "cell_id_col", "flag": "--cell-id-col", "label": "cell id 列", "type": "text", "group": "输入列"},
            {"key": "celltype_table", "flag": "--celltype-table", "label": "celltype 所在 table", "type": "text", "group": "输入列", "help": "细胞类型不在 points 中时，从 tables.obs 回填。"},
            {"key": "celltype_obs_col", "flag": "--celltype-obs-col", "label": "obs 中的细胞类型列", "type": "text", "group": "输入列"},
            {"key": "cell_id_obs_col", "flag": "--cell-id-obs-col", "label": "obs 中的 cell id 列", "type": "text", "group": "输入列"},
            {"key": "drop_cell_ids", "flag": "--drop-cell-ids", "label": "丢弃的 cell id", "type": "list", "group": "输入列", "help": "多个值用空格或逗号分隔，例如 UNASSIGNED。"},
            {"key": "n_permutations", "flag": "--n-permutations", "label": "置换次数", "type": "int", "default": 100, "group": "计算参数"},
            {"key": "permutation_mode", "flag": "--permutation-mode", "label": "置换模式", "type": "select", "choices": ["cell_type", "global"], "default": "cell_type", "group": "计算参数"},
            {"key": "n_workers", "flag": "--n-workers", "label": "并行进程数", "type": "int", "default": 5, "group": "计算参数"},
            {"key": "max_radius", "flag": "--max-radius", "label": "最大半径", "type": "float", "default": 2.0, "group": "计算参数"},
            {"key": "radius_step", "flag": "--radius-step", "label": "半径步长", "type": "float", "default": 0.2, "group": "计算参数"},
            {"key": "tile_size", "flag": "--tile-size", "label": "空间分块大小", "type": "int", "default": 100, "group": "计算参数"},
            {"key": "min_observe_count", "flag": "--min-observe-count", "label": "每个基因最少转录本数", "type": "int", "default": 5, "group": "计算参数"},
            {"key": "random_seed", "flag": "--random-seed", "label": "随机种子", "type": "int", "default": 42, "group": "计算参数"},
            {"key": "eps", "flag": "--eps", "label": "数值 eps", "type": "float", "default": 1e-12, "group": "高级"},
            {"key": "select_cell", "flag": "--select-cell", "label": "只保留这些细胞类型", "type": "list", "group": "高级"},
            {"key": "pair_file", "flag": "--pair-file", "label": "基因对文件", "type": "path", "group": "高级"},
            {"key": "no_reverse", "flag": "--no-reverse", "label": "不自动补反向基因对", "type": "bool", "group": "高级"},
            {"key": "checkpoint_dir", "flag": "--checkpoint-dir", "label": "断点目录", "type": "path", "default": "{workdir}/clscore/checkpoint", "group": "高级", "help": "中断后用同一命令即可续算。"},
            {"key": "checkpoint_every", "flag": "--checkpoint-every", "label": "每 N 次置换写断点", "type": "int", "default": 1, "group": "高级"},
            {"key": "no_resume", "flag": "--no-resume", "label": "忽略已有断点", "type": "bool", "group": "高级"},
            {"key": "clear_checkpoint", "flag": "--clear-checkpoint", "label": "成功后删除断点", "type": "bool", "group": "高级"},
            {"key": "release_dir", "flag": "--release-dir", "label": "rnacola-c 所在目录", "type": "path", "group": "高级"},
            {"key": "clscore_script", "flag": "--clscore-script", "label": "cal_clscore.py 路径", "type": "path", "group": "高级"},
            {"key": "keep_staged_input", "flag": "--keep-staged-input", "label": "保留中间 6 列 CSV", "type": "path", "default": "{workdir}/clscore/staged_input.csv", "group": "高级"},
        ],
    },
    {
        "id": "community",
        "command": "community",
        "title": "community 社区检测",
        "summary": "Stage 2：按 p 值建共定位网络、Leiden 聚类；给出 --gene-loc 时顺带做亚细胞区域富集。",
        "fields": [
            {"key": "clscore", "flag": "--clscore", "label": "clscore 结果 TSV", "type": "path", "required": True, "default": "{workdir}/clscore/pair.result.tsv", "group": "基本"},
            {"key": "outdir", "flag": "--outdir", "label": "输出目录", "type": "path", "required": True, "default": "{workdir}/community", "group": "基本", "help": "完成后 communities.tsv 会自动填入 annotate 选项卡。"},
            {"key": "pval_threshold", "flag": "--pval-threshold", "label": "p 值阈值", "type": "float", "default": 0.05, "group": "社区检测"},
            {"key": "resolution", "flag": "--resolution", "label": "Leiden resolution", "type": "float", "default": 1.0, "group": "社区检测"},
            {"key": "random_seed", "flag": "--random-seed", "label": "随机种子", "type": "int", "default": 42, "group": "社区检测"},
            {"key": "min_community_size", "flag": "--min-community-size", "label": "最小社区基因数", "type": "int", "default": 1, "group": "社区检测"},
            {"key": "gene_loc", "flag": "--gene-loc", "label": "定位 marker 表 CSV", "type": "path", "group": "区域富集（可选）", "help": "留空则只做社区检测；填写后在同一命令里做 Fisher 区域富集并出热图。"},
            {"key": "target_value", "flag": "--target-value", "label": "区域标记值", "type": "float", "default": 1, "group": "区域富集（可选）"},
            {"key": "alternative", "flag": "--alternative", "label": "Fisher 备择假设", "type": "select", "choices": ["greater", "less", "two-sided"], "default": "greater", "group": "区域富集（可选）"},
            {"key": "fdr_method", "flag": "--fdr-method", "label": "多重检验校正", "type": "text", "default": "fdr_bh", "group": "区域富集（可选）"},
            {"key": "cmap", "flag": "--cmap", "label": "热图配色", "type": "text", "default": "Reds", "group": "区域富集（可选）"},
            {"key": "figsize", "flag": "--figsize", "label": "图尺寸 (W H)", "type": "pair", "default": [5.0, 6.0], "group": "区域富集（可选）"},
            {"key": "dpi", "flag": "--dpi", "label": "热图 DPI", "type": "int", "default": 300, "group": "区域富集（可选）"},
        ],
    },
    {
        "id": "annotate",
        "command": "annotate",
        "title": "annotate GO 注释",
        "summary": "Stage 3：从 GTF 读取 gene_name → Ensembl id 映射，提交 DAVID，输出每个社区的 GO 表与柱状图。",
        "fields": [
            {"key": "communities", "flag": "--communities", "label": "communities.tsv", "type": "path", "default": "{workdir}/community/communities.tsv", "group": "基本", "help": "与 --gene-list 二选一。"},
            {"key": "gene_list", "flag": "--gene-list", "label": "基因列表文件", "type": "path", "group": "基本"},
            {"key": "outdir", "flag": "--outdir", "label": "输出目录", "type": "path", "required": True, "default": "{workdir}/annotate", "group": "基本"},
            {"key": "email", "flag": "--email", "label": "DAVID 注册邮箱", "type": "text", "required": True, "group": "基本"},
            {"key": "gtf", "flag": "--gtf", "label": "GTF 注释文件", "type": "path", "default": "/mnt/dfc_data2/project/linyusen/database/02_hg/hg38/gencode.v37.annotation.gtf", "group": "基本", "help": "从 GTF 的 gene 行读取 gene_name → gene_id 映射；支持 .gtf/.gtf.gz/.gff。"},
            {"key": "community", "flag": "--community", "label": "分析的社区", "type": "text", "default": "all", "group": "计算参数", "help": "all 或逗号分隔的社区 id。"},
            {"key": "pval_threshold", "flag": "--pval-threshold", "label": "DAVID p 值阈值", "type": "float", "default": 0.1, "group": "计算参数"},
            {"key": "min_gene_count", "flag": "--min-gene-count", "label": "条目最少基因数", "type": "int", "default": 2, "group": "计算参数"},
            {"key": "top_n", "flag": "--top-n", "label": "图中显示条目数", "type": "int", "default": 10, "group": "计算参数"},
            {"key": "categories", "flag": "--categories", "label": "DAVID 类别", "type": "text", "default": "GOTERM_BP_DIRECT,GOTERM_CC_DIRECT,GOTERM_MF_DIRECT", "group": "高级"},
            {"key": "gene_id_type", "flag": "--gene-id-type", "label": "基因 ID 类型", "type": "text", "default": "ENSEMBL_GENE_ID", "group": "高级"},
            {"key": "timeout", "flag": "--timeout", "label": "SOAP 超时（秒）", "type": "int", "default": 120, "group": "高级"},
            {"key": "color", "flag": "--color", "label": "柱状图颜色", "type": "text", "default": "aquamarine", "group": "高级"},
            {"key": "figsize", "flag": "--figsize", "label": "图尺寸 (W H)", "type": "pair", "default": [7.0, 3.0], "group": "高级"},
        ],
    },
]

STAGE_BY_ID = {stage["id"]: stage for stage in STAGES}

# Fields of the next tab that get filled when a stage finishes.
CLSCORE_FILL_KEYS = [
    "input",
    "points_table",
    "gene_col",
    "x_col",
    "y_col",
    "celltype_col",
    "cell_id_col",
    "celltype_table",
    "celltype_obs_col",
    "cell_id_obs_col",
]

# (source stage, target stage, target keys)
PIPELINE: list[tuple[str, str, list[str]]] = [
    ("check", "clscore", CLSCORE_FILL_KEYS),
    ("clscore", "community", ["clscore"]),
    ("community", "annotate", ["communities"]),
]

AUTO_TARGETS = ["clscore", "community", "annotate"]


# ---------------------------------------------------------------------
# Job model
# ---------------------------------------------------------------------


@dataclass
class Job:
    """One running (or finished) ``rnacola`` sub-process."""

    id: str
    stage: str
    argv: list[str]
    command: list[str]
    log_path: Path
    workdir: Path
    outputs: dict[str, str] = field(default_factory=dict)
    params: dict[str, Any] = field(default_factory=dict)
    status: str = "starting"
    returncode: int | None = None
    error: str = ""
    started_at: float = field(default_factory=time.time)
    finished_at: float | None = None
    process: subprocess.Popen | None = None

    def as_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "stage": self.stage,
            "command": " ".join(self.command),
            "log_path": str(self.log_path),
            "workdir": str(self.workdir),
            "outputs": self.outputs,
            "status": self.status,
            "returncode": self.returncode,
            "error": self.error,
            "started_at": self.started_at,
            "finished_at": self.finished_at,
            "elapsed": (self.finished_at or time.time()) - self.started_at,
        }


class JobRegistry:
    """Thread-safe job store."""

    def __init__(self) -> None:
        self._jobs: dict[str, Job] = {}
        self._lock = threading.Lock()

    def add(self, job: Job) -> None:
        with self._lock:
            self._jobs[job.id] = job

    def get(self, job_id: str) -> Job | None:
        with self._lock:
            return self._jobs.get(job_id)

    def all(self) -> list[Job]:
        with self._lock:
            return list(self._jobs.values())

    def running(self) -> list[Job]:
        return [job for job in self.all() if job.status in ("starting", "running")]


# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------


def _expand(value: Any, workdir: Path) -> Any:
    """Substitute the ``{workdir}`` placeholder inside a default value."""
    if isinstance(value, str) and "{workdir}" in value:
        return value.replace("{workdir}", str(workdir))
    if isinstance(value, list):
        return [_expand(item, workdir) for item in value]
    return value


def stage_defaults(stage: Mapping[str, Any], workdir: Path) -> dict[str, Any]:
    """Default form values of one stage for the given working directory."""
    defaults: dict[str, Any] = {}
    for spec in stage["fields"]:
        if "default" in spec:
            defaults[spec["key"]] = _expand(spec["default"], workdir)
        elif spec["type"] == "bool":
            defaults[spec["key"]] = False
        elif spec["type"] == "list":
            defaults[spec["key"]] = []
        else:
            defaults[spec["key"]] = ""
    return defaults


def build_argv(stage: Mapping[str, Any], params: Mapping[str, Any]) -> list[str]:
    """Turn a form payload into command-line flags for one stage."""
    argv: list[str] = []
    for spec in stage["fields"]:
        key = spec["key"]
        value = params.get(key)
        kind = spec["type"]

        if kind == "bool":
            if bool(value):
                argv.append(spec["flag"])
            continue

        if kind == "pair":
            if isinstance(value, (list, tuple)) and len(value) == 2:
                pair = [str(item).strip() for item in value]
                if all(pair):
                    argv.extend([spec["flag"], *pair])
            continue

        if kind == "list":
            if isinstance(value, str):
                items = [token for token in value.replace(",", " ").split() if token]
            else:
                items = [str(item).strip() for item in (value or []) if str(item).strip()]
            if items:
                argv.extend([spec["flag"], *items])
            continue

        if value is None:
            continue
        text = str(value).strip()
        if not text:
            continue
        argv.extend([spec["flag"], text])

    return argv


def collect_params(stage: Mapping[str, Any], values: Sequence[Any]) -> dict[str, Any]:
    """Map the flat list of component values back to a params dict.

    ``values`` follows the order of ``stage["fields"]``; a ``pair`` field
    consumes two entries.
    """
    params: dict[str, Any] = {}
    index = 0
    for spec in stage["fields"]:
        key = spec["key"]
        kind = spec["type"]

        if kind == "pair":
            first = values[index] if index < len(values) else None
            second = values[index + 1] if index + 1 < len(values) else None
            index += 2
            if str(first or "").strip() and str(second or "").strip():
                params[key] = [first, second]
            else:
                params[key] = None
            continue

        value = values[index] if index < len(values) else None
        index += 1

        if kind == "bool":
            params[key] = bool(value) and "on" in value
        elif kind == "list":
            params[key] = [token for token in str(value or "").replace(",", " ").split() if token]
        else:
            params[key] = value

    return params


def _subprocess_env() -> dict[str, str]:
    """Environment for the child process: make ``-m rnacola`` importable."""
    env = dict(os.environ)
    existing = env.get("PYTHONPATH", "")
    root = str(PACKAGE_ROOT)
    env["PYTHONPATH"] = root + (os.pathsep + existing if existing else "")
    env["PYTHONUNBUFFERED"] = "1"
    env.setdefault("PYTHONWARNINGS", "ignore")
    env.setdefault("MPLBACKEND", "Agg")
    return env


def validate_command(
    stage: Mapping[str, Any], argv: Sequence[str], log_level: str
) -> tuple[list[str], argparse.Namespace]:
    """Validate flags through the real argparse parser.

    Raises:
        ValueError: The flags are rejected by the CLI parser.
    """
    import contextlib
    import io

    from .cli import build_parser

    parser = build_parser()
    full = [stage["command"], *argv, "--log-level", log_level]
    captured = io.StringIO()
    try:
        with contextlib.redirect_stderr(captured):
            parsed = parser.parse_args(full)
    except SystemExit as exc:  # argparse already wrote the reason to stderr
        detail = captured.getvalue().strip().splitlines()
        message = detail[-1] if detail else f"exit {exc.code}"
        raise ValueError(f"invalid parameters for `{stage['command']}`: {message}") from exc
    return full, parsed


def compute_outputs(stage_id: str, parsed: argparse.Namespace) -> dict[str, str]:
    """Paths the next pipeline stage should consume."""
    outputs: dict[str, str] = {}
    if stage_id == "check":
        if getattr(parsed, "json", None):
            outputs["meta_json"] = str(parsed.json)
        if getattr(parsed, "output", None):
            outputs["report"] = str(parsed.output)
    elif stage_id == "clscore":
        outputs["clscore_output"] = str(parsed.output)
    elif stage_id == "community":
        outdir = Path(parsed.outdir)
        outputs["outdir"] = str(outdir)
        outputs["communities"] = str(outdir / "communities.tsv")
        if getattr(parsed, "gene_loc", None):
            outputs["local_enrichment"] = str(outdir / "local_enrichment.tsv")
            outputs["local_heatmap"] = str(outdir / "local_heatmap.png")
    elif stage_id == "annotate":
        outputs["outdir"] = str(parsed.outdir)
        outputs["go_summary"] = str(Path(parsed.outdir) / "go_summary.tsv")
    return outputs


def local_ip_addresses() -> list[str]:
    """Best-effort list of non-loopback IPv4 addresses of this machine."""
    addresses: set[str] = set()

    try:
        for info in socket.getaddrinfo(socket.gethostname(), None, socket.AF_INET):
            addresses.add(info[4][0])
    except OSError:
        pass

    try:
        probe = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
        try:
            probe.connect(("8.8.8.8", 80))
            addresses.add(probe.getsockname()[0])
        finally:
            probe.close()
    except OSError:
        pass

    return sorted(a for a in addresses if not a.startswith("127.") and ":" not in a)


# ---------------------------------------------------------------------
# Application state
# ---------------------------------------------------------------------


class GuiApp:
    """Holds the working directory, the job registry and the pipeline state."""

    def __init__(self, workdir: Path, launch_dir: Path, host: str, port: int) -> None:
        self.workdir = workdir.resolve()
        self.launch_dir = launch_dir.resolve()
        self.host = host
        self.port = port
        self.jobs = JobRegistry()
        self.lock = threading.Lock()
        self.filled: set[str] = set()  # job ids whose pipeline hand-over already ran
        self.workdir.mkdir(parents=True, exist_ok=True)
        (self.workdir / "logs").mkdir(parents=True, exist_ok=True)

    # ---- workdir -----------------------------------------------------

    def resolve_workdir(self, raw: str) -> Path:
        candidate = Path(str(raw).strip() or self.workdir).expanduser()
        if not candidate.is_absolute():
            candidate = self.launch_dir / candidate
        return candidate.resolve()

    def set_workdir(self, raw: str) -> Path:
        """Create (if needed) and switch to a new working directory."""
        candidate = self.resolve_workdir(raw)
        candidate.mkdir(parents=True, exist_ok=True)
        (candidate / "logs").mkdir(parents=True, exist_ok=True)
        with self.lock:
            self.workdir = candidate
        return candidate

    def current_workdir(self) -> Path:
        with self.lock:
            return self.workdir

    # ---- jobs --------------------------------------------------------

    def start_job(
        self, stage_id: str, params: Mapping[str, Any], log_level: str, workdir_raw: str
    ) -> Job:
        stage = STAGE_BY_ID.get(stage_id)
        if stage is None:
            raise ValueError(f"unknown stage: {stage_id!r}")

        if log_level not in LOG_LEVELS:
            log_level = "INFO"

        if workdir_raw:
            self.set_workdir(workdir_raw)

        argv = build_argv(stage, params)
        full_argv, parsed = validate_command(stage, argv, log_level)

        workdir = self.current_workdir()
        job_id = uuid.uuid4().hex[:10]
        log_dir = workdir / "logs"
        log_dir.mkdir(parents=True, exist_ok=True)
        log_path = log_dir / f"{stage_id}_{time.strftime('%Y%m%d-%H%M%S')}_{job_id}.log"

        command = [sys.executable, "-m", "rnacola", *full_argv]
        job = Job(
            id=job_id,
            stage=stage_id,
            argv=list(full_argv),
            command=command,
            log_path=log_path,
            workdir=workdir,
            outputs=compute_outputs(stage_id, parsed),
            params=dict(params),
        )

        header = (
            f"# stage      : {stage_id} ({stage['command']})\n"
            f"# workdir    : {workdir}\n"
            f"# command    : {' '.join(command)}\n"
            f"# started at : {time.strftime('%Y-%m-%d %H:%M:%S')}\n"
            + "=" * 78
            + "\n"
        )
        log_path.write_text(header, encoding="utf-8")

        popen_kwargs: dict[str, Any] = {}
        if platform.system().lower() != "windows":
            popen_kwargs["start_new_session"] = True

        try:
            handle = log_path.open("a", encoding="utf-8", errors="replace")
            try:
                process = subprocess.Popen(
                    command,
                    cwd=str(workdir),
                    env=_subprocess_env(),
                    stdout=handle,
                    stderr=subprocess.STDOUT,
                    stdin=subprocess.DEVNULL,
                    **popen_kwargs,
                )
            finally:
                handle.close()
        except OSError as exc:
            job.status = "failed"
            job.error = f"cannot start process: {exc}"
            job.returncode = -1
            job.finished_at = time.time()
            with job.log_path.open("a", encoding="utf-8", errors="replace") as handle:
                handle.write(f"\n[gui] cannot start process: {exc}\n")
            self.jobs.add(job)
            return job

        job.process = process
        job.status = "running"
        self.jobs.add(job)
        threading.Thread(target=self._wait_job, args=(job,), daemon=True).start()
        return job

    def _wait_job(self, job: Job) -> None:
        assert job.process is not None
        try:
            job.returncode = job.process.wait()
        except Exception as exc:  # noqa: BLE001 - never kill the server thread
            job.error = f"{type(exc).__name__}: {exc}"
            job.returncode = -1

        job.finished_at = time.time()
        if job.status != "stopped":
            job.status = "done" if job.returncode == 0 else "failed"

        with job.log_path.open("a", encoding="utf-8", errors="replace") as handle:
            handle.write(
                "\n"
                + "=" * 78
                + f"\n[gui] finished with exit code {job.returncode} "
                f"in {job.finished_at - job.started_at:.1f}s\n"
            )

    def stop_job(self, job_id: str) -> Job:
        job = self.jobs.get(job_id)
        if job is None:
            raise ValueError(f"unknown job: {job_id}")
        if job.process is None or job.status not in ("starting", "running"):
            return job

        job.status = "stopped"
        try:
            if platform.system().lower() == "windows":
                job.process.terminate()
            else:
                import signal

                os.killpg(os.getpgid(job.process.pid), signal.SIGTERM)
        except (OSError, ProcessLookupError) as exc:
            job.error = f"cannot stop process: {exc}"
        return job

    def stop_all(self) -> None:
        for job in self.jobs.running():
            try:
                self.stop_job(job.id)
            except Exception:  # noqa: BLE001
                pass

    # ---- log / suggestions -------------------------------------------

    def read_log_tail(self, job_id: str) -> str:
        """Last ``MAX_LOG_CHARS`` characters of a job log."""
        job = self.jobs.get(job_id)
        if job is None or not job.log_path.exists():
            return ""
        try:
            size = job.log_path.stat().st_size
            with job.log_path.open("rb") as handle:
                if size > MAX_LOG_CHARS:
                    handle.seek(size - MAX_LOG_CHARS)
                data = handle.read()
        except OSError:
            return ""
        text = data.decode("utf-8", errors="replace")
        if size > MAX_LOG_CHARS:
            text = "…(log truncated, showing the tail)…\n" + text
        return text

    def suggestions_for(self, meta_json: str | None) -> dict[str, Any]:
        """Read a ``check --json`` file and return the clscore suggestions."""
        if not meta_json:
            return {}
        path = Path(meta_json)
        if not path.exists():
            return {}
        try:
            meta = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            return {}
        suggestions = meta.get("suggestions") or {}
        return suggestions if isinstance(suggestions, dict) else {}

    def pipeline_values(self, source_stage: str, job: Job) -> dict[str, dict[str, Any]]:
        """Values to hand over to the next stage(s) once ``job`` finished."""
        outputs = job.outputs or {}
        if source_stage == "check":
            suggestions = self.suggestions_for(outputs.get("meta_json"))
            return {
                "clscore": {
                    "input": job.params.get("input"),
                    "points_table": suggestions.get("points_table"),
                    "gene_col": suggestions.get("gene_col"),
                    "x_col": suggestions.get("x_col"),
                    "y_col": suggestions.get("y_col"),
                    "celltype_col": suggestions.get("celltype_col"),
                    "cell_id_col": suggestions.get("cell_id_col"),
                    "celltype_table": suggestions.get("celltype_table"),
                    "celltype_obs_col": suggestions.get("celltype_obs_col"),
                    "cell_id_obs_col": suggestions.get("cell_id_obs_col"),
                }
            }
        if source_stage == "clscore":
            return {"community": {"clscore": outputs.get("clscore_output")}}
        if source_stage == "community":
            return {"annotate": {"communities": outputs.get("communities")}}
        return {}


# ---------------------------------------------------------------------
# Dash layout
# ---------------------------------------------------------------------

INDEX_STRING = """<!DOCTYPE html>
<html>
    <head>
        {%metas%}
        <title>{%title%}</title>
        {%favicon%}
        {%css%}
        <style>
          :root {
            --bg: #f5f6f8; --panel: #ffffff; --line: #dfe3e8; --text: #1f2933;
            --muted: #6b7785; --accent: #2563eb; --ok: #15803d; --warn: #b45309;
            --err: #b91c1c; --mono: "SFMono-Regular", Consolas, Menlo, monospace;
          }
          * { box-sizing: border-box; }
          body {
            margin: 0; background: var(--bg); color: var(--text);
            font: 14px/1.5 -apple-system, BlinkMacSystemFont, "Segoe UI",
                  "PingFang SC", "Microsoft YaHei", sans-serif;
          }
          .wrap { max-width: 1320px; margin: 0 auto; padding: 0 20px 60px; }
          header {
            background: var(--panel); border-bottom: 1px solid var(--line);
            padding: 12px 20px; margin: 0 -20px 16px;
            display: flex; flex-wrap: wrap; gap: 10px 22px; align-items: center;
          }
          header h1 { font-size: 17px; margin: 0; font-weight: 650; }
          .muted { color: var(--muted); font-size: 12px; }
          .panel {
            background: var(--panel); border: 1px solid var(--line);
            border-radius: 0 8px 8px 8px; padding: 16px; margin-top: -1px;
          }
          .panel-head { display: flex; justify-content: space-between; gap: 16px; flex-wrap: wrap; }
          .group { margin-top: 16px; }
          .group h3 {
            font-size: 12px; text-transform: uppercase; letter-spacing: .06em;
            color: var(--muted); margin: 0 0 8px; border-bottom: 1px dashed var(--line);
            padding-bottom: 4px;
          }
          .grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(300px, 1fr)); gap: 12px 20px; }
          .field label { display: block; font-size: 12px; color: var(--muted); margin-bottom: 3px; }
          .field .req { color: var(--err); margin-left: 2px; }
          .field .hint { font-size: 11px; color: var(--muted); margin-top: 3px; }
          .field .pair { display: flex; gap: 8px; }
          input[type=text], input[type=number] {
            width: 100%; border: 1px solid var(--line); border-radius: 6px;
            padding: 6px 8px; font: inherit; background: #fff; color: inherit;
          }
          button {
            border: 1px solid var(--line); background: #fff; border-radius: 6px;
            padding: 7px 14px; font: inherit; cursor: pointer;
          }
          button:hover { border-color: var(--accent); color: var(--accent); }
          .btn-primary { background: var(--accent); border-color: var(--accent); color: #fff; }
          .btn-danger { border-color: #f0b4b4; color: var(--err); }
          .badge { padding: 2px 9px; border-radius: 999px; font-size: 11px; font-weight: 600; }
          .badge-idle { background: #eef1f4; color: var(--muted); }
          .badge-starting, .badge-running { background: #fdf3e3; color: var(--warn); }
          .badge-done { background: #e7f6ec; color: var(--ok); }
          .badge-failed { background: #fdeaea; color: var(--err); }
          .badge-stopped { background: #eef1f4; color: var(--muted); }
          .logbox {
            margin-top: 12px; background: #10141a; color: #d7e0ea; border-radius: 8px;
            padding: 12px; font-family: var(--mono); font-size: 12px; line-height: 1.45;
            max-height: 380px; overflow: auto; white-space: pre-wrap; word-break: break-all;
          }
          .logmeta { display: flex; gap: 12px; align-items: center; flex-wrap: wrap; margin-top: 12px; }
          .outputs { margin-top: 8px; font-size: 12px; color: var(--muted); word-break: break-all; }
          .msg { font-size: 12px; color: var(--accent); min-height: 18px; }
          .msg.err { color: var(--err); }
          code { background: #f2f4f7; padding: 2px 6px; border-radius: 4px; font-family: var(--mono); }
        </style>
    </head>
    <body>
        {%app_entry%}
        <footer>
            {%config%}
            {%scripts%}
            {%renderer%}
        </footer>
    </body>
</html>
"""


def field_component(stage_id: str, spec: Mapping[str, Any], defaults: Mapping[str, Any]) -> Any:
    """Build the Dash component for one schema field."""
    from dash import dcc, html

    fid = f"f-{stage_id}-{spec['key']}"
    kind = spec["type"]
    default = defaults.get(spec["key"])
    label_children: list[Any] = [spec["label"]]
    if spec.get("required"):
        label_children.append(html.Span("*", className="req"))

    if kind == "bool":
        return html.Div(
            className="field",
            children=[
                dcc.Checklist(
                    id=fid,
                    options=[{"label": spec["label"], "value": "on"}],
                    value=["on"] if default else [],
                ),
                html.Div(spec["help"], className="hint") if spec.get("help") else None,
            ],
        )

    control: Any
    if kind == "select":
        control = dcc.Dropdown(
            id=fid,
            options=[{"label": choice, "value": choice} for choice in spec.get("choices", [])],
            value=default,
            clearable=False,
        )
    elif kind == "pair":
        current = list(default) if isinstance(default, (list, tuple)) else ["", ""]
        control = html.Div(
            className="pair",
            children=[
                dcc.Input(id=fid, type="number", value=current[0], debounce=False),
                dcc.Input(id=f"{fid}__h", type="number", value=current[1], debounce=False),
            ],
        )
    elif kind == "list":
        text = " ".join(default) if isinstance(default, (list, tuple)) else (default or "")
        control = dcc.Input(
            id=fid, type="text", value=text, debounce=False, placeholder="空格或逗号分隔"
        )
    elif kind in ("int", "float"):
        control = dcc.Input(id=fid, type="number", value=default, debounce=False)
    else:
        control = dcc.Input(id=fid, type="text", value=default, debounce=False)

    return html.Div(
        className="field",
        children=[
            html.Label(label_children, htmlFor=fid),
            control,
            html.Div(spec["help"], className="hint") if spec.get("help") else None,
        ],
    )


def build_layout(app_state: GuiApp) -> Any:
    """Build the whole page: header, tabs, polling interval and stores."""
    from dash import dcc, html

    workdir = app_state.current_workdir()

    header = html.Header(
        children=[
            html.H1(["RNAcola GUI ", html.Span(f"v{__version__}", className="muted")]),
            html.Div(
                style={"display": "flex", "gap": "8px", "alignItems": "center", "flex": "1 1 420px"},
                children=[
                    html.Span("工作目录", className="muted"),
                    dcc.Input(
                        id="workdir",
                        type="text",
                        value=str(workdir),
                        debounce=True,
                        style={"flex": "1", "fontFamily": "var(--mono)", "fontSize": "12px"},
                    ),
                    html.Button("应用", id="btn-workdir", n_clicks=0),
                ],
            ),
            html.Div(
                style={"display": "flex", "gap": "8px", "alignItems": "center"},
                children=[
                    html.Span("日志级别", className="muted"),
                    dcc.Dropdown(
                        id="log-level",
                        options=[{"label": item, "value": item} for item in LOG_LEVELS],
                        value="INFO",
                        clearable=False,
                        style={"width": "120px"},
                    ),
                ],
            ),
            dcc.Checklist(
                id="pipeline",
                options=[{"label": "Pipeline：自动把结果填入下一步", "value": "on"}],
                value=["on"],
            ),
            html.Div(id="workdir-msg", className="msg"),
        ]
    )

    tabs = []
    stores: list[Any] = [dcc.Interval(id="tick", interval=1000, n_intervals=0)]

    for stage in STAGES:
        sid = stage["id"]
        defaults = stage_defaults(stage, workdir)
        groups: dict[str, list[Any]] = {}
        for spec in stage["fields"]:
            groups.setdefault(spec.get("group", "其他"), []).append(
                field_component(sid, spec, defaults)
            )

        panel = html.Div(
            className="panel",
            children=[
                html.Div(
                    className="panel-head",
                    children=[
                        html.Div(
                            children=[
                                html.H2(stage["title"], style={"margin": "0", "fontSize": "16px"}),
                                html.Div(stage["summary"], className="muted"),
                                html.Div(
                                    ["等效命令：", html.Code(f"rnacola {stage['command']} …")],
                                    className="muted",
                                    style={"marginTop": "4px"},
                                ),
                            ]
                        ),
                        html.Div(
                            style={"display": "flex", "gap": "8px", "alignItems": "center"},
                            children=[
                                html.Button("Start", id=f"btn-start-{sid}", n_clicks=0, className="btn-primary"),
                                html.Button("Stop", id=f"btn-stop-{sid}", n_clicks=0, className="btn-danger"),
                            ],
                        ),
                    ],
                ),
                html.Div(id=f"msg-{sid}", className="msg"),
                *[
                    html.Div(
                        className="group",
                        children=[html.H3(name), html.Div(className="grid", children=items)],
                    )
                    for name, items in groups.items()
                ],
                html.Div(
                    className="logmeta",
                    children=[
                        html.Span("idle", id=f"status-{sid}", className="badge badge-idle"),
                        html.Span(id=f"cmd-{sid}", className="muted"),
                    ],
                ),
                html.Div(id=f"out-{sid}", className="outputs"),
                html.Pre(id=f"log-{sid}", className="logbox", children="尚未运行。"),
                dcc.Store(id=f"store-{sid}"),
            ],
        )

        tabs.append(dcc.Tab(label=stage["title"], value=sid, children=panel))
        if sid in AUTO_TARGETS:
            stores.append(dcc.Store(id=f"auto-{sid}"))

    return html.Div(
        className="wrap",
        children=[header, dcc.Tabs(id="tabs", value=STAGES[0]["id"], children=tabs), *stores],
    )


# ---------------------------------------------------------------------
# Dash callbacks
# ---------------------------------------------------------------------


def register_callbacks(dash_app: Any, app_state: GuiApp) -> None:
    """Wire up: workdir switch, per-stage start/stop, polling and hand-over."""
    from dash import Input, Output, State, ctx, no_update

    # ---- working directory -------------------------------------------

    path_fields = [
        (stage["id"], spec["key"])
        for stage in STAGES
        for spec in stage["fields"]
        if spec["type"] == "path"
    ]

    def _apply_workdir(_clicks: int, raw: str, *current: Any) -> list[Any]:
        old = app_state.current_workdir()
        try:
            new = app_state.set_workdir(raw or "")
        except OSError as exc:
            return [no_update, f"无法创建目录：{exc}", *[no_update] * len(path_fields)]
        prefix = str(old).rstrip("/\\") + os.sep
        updates: list[Any] = []
        for index, (stage_id, key) in enumerate(path_fields):
            value = current[index]
            stage = STAGE_BY_ID[stage_id]
            spec = next(item for item in stage["fields"] if item["key"] == key)
            if isinstance(value, str) and value.startswith(prefix):
                updates.append(str(new) + value[len(str(old)):])
            elif not str(value or "").strip() and "default" in spec:
                updates.append(_expand(spec["default"], new))
            else:
                updates.append(no_update)

        return [str(new), f"工作目录已切换：{new}", *updates]

    dash_app.callback(
        Output("workdir", "value"),
        Output("workdir-msg", "children"),
        *[Output(f"f-{sid}-{key}", "value") for sid, key in path_fields],
        Input("btn-workdir", "n_clicks"),
        State("workdir", "value"),
        *[State(f"f-{sid}-{key}", "value") for sid, key in path_fields],
        prevent_initial_call=True,
    )(_apply_workdir)

    # ---- per-stage start / stop --------------------------------------

    for stage in STAGES:
        sid = stage["id"]
        state_ids = [State("workdir", "value"), State("log-level", "value")]
        for spec in stage["fields"]:
            state_ids.append(State(f"f-{sid}-{spec['key']}", "value"))
            if spec["type"] == "pair":
                state_ids.append(State(f"f-{sid}-{spec['key']}__h", "value"))

        def _make_control(stage: Mapping[str, Any], sid: str) -> Any:
            def _control(n_start: int, n_stop: int, workdir: str, log_level: str, *values: Any) -> list[Any]:
                try:
                    triggered = ctx.triggered_id

                    if triggered == f"btn-stop-{sid}":
                        job = next(
                            (
                                item
                                for item in app_state.jobs.all()
                                if item.stage == sid and item.status in ("starting", "running")
                            ),
                            None,
                        )
                        if job is None:
                            return [no_update, "没有正在运行的任务。"]
                        app_state.stop_job(job.id)
                        return [{"id": job.id, "status": "stopped"}, f"已请求停止 {job.id}。"]

                    params = collect_params(stage, values)
                    missing = [
                        spec["label"]
                        for spec in stage["fields"]
                        if spec.get("required") and not str(params.get(spec["key"]) or "").strip()
                    ]
                    if missing:
                        return [no_update, "缺少必填参数：" + "、".join(missing)]

                    job = app_state.start_job(sid, params, log_level or "INFO", workdir or "")
                except (ValueError, OSError) as exc:
                    return [no_update, str(exc)]
                except Exception as exc:  # noqa: BLE001 - never 500 the page
                    return [no_update, f"{type(exc).__name__}: {exc}"]

                return [
                    {"id": job.id, "status": job.status},
                    f"已启动 {sid}（job {job.id}），日志：{job.log_path.name}",
                ]

            return _control

        dash_app.callback(
            Output(f"store-{sid}", "data"),
            Output(f"msg-{sid}", "children"),
            Input(f"btn-start-{sid}", "n_clicks"),
            Input(f"btn-stop-{sid}", "n_clicks"),
            *state_ids,
            prevent_initial_call=True,
        )(_make_control(stage, sid))

    # ---- polling + pipeline hand-over --------------------------------

    fill_fields = [(target, key) for _source, target, keys in PIPELINE for key in keys]

    poll_outputs: list[Any] = []
    for stage in STAGES:
        sid = stage["id"]
        poll_outputs += [
            Output(f"log-{sid}", "children"),
            Output(f"status-{sid}", "children"),
            Output(f"status-{sid}", "className"),
            Output(f"out-{sid}", "children"),
            Output(f"cmd-{sid}", "children"),
        ]
    for target in AUTO_TARGETS:
        poll_outputs.append(Output(f"auto-{target}", "data"))
    for target, key in fill_fields:
        # These fields are also written by the workdir callback, so the poll
        # callback must declare them as duplicates.
        poll_outputs.append(Output(f"f-{target}-{key}", "value", allow_duplicate=True))

    poll_states: list[Any] = [State(f"store-{stage['id']}", "data") for stage in STAGES]
    poll_states += [State(f"auto-{target}", "data") for target in AUTO_TARGETS]
    poll_states.append(State("pipeline", "value"))
    poll_states += [State(f"f-{target}-{key}", "value") for target, key in fill_fields]

    def _poll(_tick: int, *args: Any) -> list[Any]:
        try:
            return _poll_inner(args)
        except Exception:  # noqa: BLE001 - never 500 the page
            import traceback

            sys.stderr.write("[gui] poll failed:\n" + traceback.format_exc())
            return [no_update] * len(poll_outputs)

    def _poll_inner(args: tuple[Any, ...]) -> list[Any]:
        n_stage = len(STAGES)
        n_auto = len(AUTO_TARGETS)
        stores = args[:n_stage]
        autos = {target: dict(args[n_stage + i] or {}) for i, target in enumerate(AUTO_TARGETS)}
        pipeline_value = args[n_stage + n_auto]
        pipeline_on = bool(pipeline_value) and "on" in pipeline_value
        current = dict(zip(fill_fields, args[n_stage + n_auto + 1:]))

        results: list[Any] = []
        jobs: dict[str, Job | None] = {}

        for index, stage in enumerate(STAGES):
            sid = stage["id"]
            meta = stores[index] if isinstance(stores[index], dict) else None
            job = app_state.jobs.get(meta["id"]) if meta and meta.get("id") else None
            jobs[sid] = job

            if job is None:
                results += [no_update, no_update, no_update, no_update, no_update]
                continue

            status_text = job.status
            if job.returncode is not None and job.status in ("done", "failed"):
                status_text = f"{job.status} (exit {job.returncode})"

            outputs = job.outputs or {}
            out_text = "输出：" + "  ".join(f"{k}={v}" for k, v in outputs.items()) if outputs else ""
            results += [
                app_state.read_log_tail(job.id),
                status_text,
                f"badge badge-{job.status}",
                out_text,
                job.as_dict()["command"],
            ]

        new_autos = {target: dict(values) for target, values in autos.items()}
        fill_updates: dict[tuple[str, str], Any] = {}

        if pipeline_on:
            for source, target, keys in PIPELINE:
                job = jobs.get(source)
                if job is None or job.status != "done" or job.id in app_state.filled:
                    continue
                app_state.filled.add(job.id)
                handover = app_state.pipeline_values(source, job).get(target, {})
                for key in keys:
                    value = handover.get(key)
                    if value in (None, ""):
                        continue
                    now = current.get((target, key))
                    previous = autos.get(target, {}).get(key)
                    if str(now or "").strip() == "" or (
                        previous is not None and str(now) == str(previous)
                    ):
                        new_autos[target][key] = value
                        fill_updates[(target, key)] = value

        for target in AUTO_TARGETS:
            results.append(new_autos[target] if new_autos[target] != autos.get(target) else no_update)
        for target, key in fill_fields:
            results.append(fill_updates.get((target, key), no_update))

        return results

    dash_app.callback(
        *poll_outputs,
        Input("tick", "n_intervals"),
        *poll_states,
        prevent_initial_call=True,
    )(_poll)


# ---------------------------------------------------------------------
# Bootstrap
# ---------------------------------------------------------------------


def build_dash_app(app_state: GuiApp) -> Any:
    """Create the Dash application bound to ``app_state``."""
    import dash

    dash_app = dash.Dash(__name__, title="RNAcola GUI", update_title=None)
    dash_app.index_string = INDEX_STRING
    dash_app.layout = build_layout(app_state)
    register_callbacks(dash_app, app_state)
    return dash_app


def print_banner(app_state: GuiApp, urls: Sequence[str]) -> None:
    lines = [
        "",
        "  RNAcola GUI (Dash)",
        f"  version      : {__version__}",
        f"  working dir  : {app_state.current_workdir()}",
        f"  listening on : {app_state.host}:{app_state.port}",
        "",
        "  Open one of these URLs in your browser:",
    ]
    lines.extend(f"    {url}" for url in urls)
    lines.extend(["", "  Press Ctrl+C to stop the server.", ""])
    print("\n".join(lines), flush=True)


def cmd_gui(args: argparse.Namespace) -> int:
    """Run ``rnacola gui``: start the Dash server and open the page."""
    try:
        import dash  # noqa: F401
    except ImportError:
        sys.stderr.write(
            "[gui] Dash is not installed. Install it with:\n"
            "      pip install dash\n"
        )
        return 2

    launch_dir = Path.cwd()
    workdir_raw = args.workdir or DEFAULT_WORKDIR_NAME
    workdir = Path(workdir_raw).expanduser()
    if not workdir.is_absolute():
        workdir = launch_dir / workdir

    try:
        app_state = GuiApp(workdir=workdir, launch_dir=launch_dir, host=args.host, port=args.port)
    except OSError as exc:
        sys.stderr.write(f"[gui] cannot create working directory {workdir}: {exc}\n")
        return 2

    dash_app = build_dash_app(app_state)

    display_host = "127.0.0.1" if args.host in ("0.0.0.0", "::", "") else args.host
    urls = [f"http://{display_host}:{args.port}/"]
    urls.extend(f"http://{address}:{args.port}/" for address in local_ip_addresses())

    print_banner(app_state, urls)

    if not args.no_browser:
        try:
            webbrowser.open(urls[0])
        except Exception:  # noqa: BLE001 - a headless machine has no browser
            pass

    try:
        dash_app.run(host=args.host, port=args.port, debug=False)
    except KeyboardInterrupt:
        print("\n[gui] shutting down...", flush=True)
    finally:
        app_state.stop_all()

    return 0


def add_gui_parser(subparsers: Any) -> None:
    """Register the ``gui`` sub-command."""
    gui = subparsers.add_parser(
        "gui",
        help="Start the Dash web GUI (tabs: check / clscore / community / annotate)",
        description=(
            "Start a Dash web server that exposes the existing sub-commands as tabs "
            "(check / clscore / community / annotate). "
            "Each tab renders the same parameters as the CLI; pressing Start runs "
            "`python -m rnacola <command> ...` in a subprocess and streams the log. "
            "When a stage finishes, the parameters of the next stage are filled in "
            "automatically, so a pipeline only needs Start clicks."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Example:\n"
            "  rnacola gui                       # http://0.0.0.0:7464, workdir ./temp\n"
            "  rnacola gui --port 8000 --workdir /data/run1\n"
            "  rnacola gui --no-browser          # remote server, do not open a browser\n"
        ),
    )
    gui.add_argument("--host", default=DEFAULT_HOST, help=f"Bind address (default {DEFAULT_HOST}).")
    gui.add_argument("--port", type=int, default=DEFAULT_PORT, help=f"Port (default {DEFAULT_PORT}).")
    gui.add_argument(
        "--workdir",
        default=None,
        help=(
            "Working directory for all outputs and intermediate files "
            f"(default: ./{DEFAULT_WORKDIR_NAME} created in the launch directory)."
        ),
    )
    gui.add_argument(
        "--no-browser", action="store_true", help="Do not try to open a browser automatically."
    )
    gui.set_defaults(func=cmd_gui)


if __name__ == "__main__":  # pragma: no cover
    sys.exit(
        cmd_gui(
            argparse.Namespace(
                host=DEFAULT_HOST, port=DEFAULT_PORT, workdir=None, no_browser=True
            )
        )
    )
