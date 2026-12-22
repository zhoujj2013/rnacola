"""RNAcola v6: subcellular RNA colocalization analysis.

Public API (usable directly in Jupyter)::

    from rnacola import RNAcola, location_enrichment

    # Low-level helpers are also available on demand
    from rnacola import inspect_any, render_report   # input metadata inspection
    from rnacola import render_suggestions           # suggestions section only
    from rnacola import prepare_stage1_input         # TSV/zarr -> 6-column CSV

v6 keeps the public API of v5 unchanged.  On the command-line side it differs:

* ``rnacola-c`` (the C binary) implements **only** ``clscore``;
* ``community`` now also performs the subcellular-region enrichment that used
  to be a separate ``local-annotate`` step (pass ``--gene-loc``);
* ``go-annotate`` was renamed to ``annotate``.

Import cost
-----------
``RNAcola`` / ``location_enrichment`` live in :mod:`rnacola.rnacola`, which
pulls in anndata / spatialdata / scanpy / dask.  Those are imported **lazily**
(PEP 562 module ``__getattr__``) so that light entry points -- ``rnacola
check``, ``rnacola gui`` -- start instantly and keep working even when the
heavy optional stack is missing.  ``from rnacola import RNAcola`` behaves
exactly as before.
"""

import sys
import types
import warnings

from ._version import __version__


def _install_suds_stub() -> None:
    """Inject a stub module when suds is missing so the package can import.

    ``rnacola.rnacola`` runs ``from suds.client import Client`` at module top
    level. Without ``suds-py3`` installed the whole package fails to import,
    blocking even community detection / region enrichment which do not need
    DAVID. A stub ``Client`` is injected here: it only raises an install hint
    error when DAVID (``run_david_go``) is actually called.
    """
    suds_module = types.ModuleType("suds")
    client_module = types.ModuleType("suds.client")

    class _UnavailableClient:
        """Stub Client that only raises when DAVID is actually called."""

        def __init__(self, *args, **kwargs):
            raise RuntimeError(
                "GO enrichment requires suds-py3; please run: pip install suds-py3"
            )

    client_module.Client = _UnavailableClient
    suds_module.client = client_module

    sys.modules.setdefault("suds", suds_module)
    sys.modules.setdefault("suds.client", client_module)


def _load_core():
    """Import the heavy core module once and cache its public names."""
    try:
        # Importing rnacola.rnacola pulls in spatialdata / scanpy / dask, which
        # print a batch of unrelated deprecation warnings. Mute them only
        # during the import and restore the caller's settings right after.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            from .rnacola import RNAcola, location_enrichment
    except ImportError as exc:
        if getattr(exc, "name", "") == "suds" or "suds" in str(exc):
            _install_suds_stub()
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                from .rnacola import RNAcola, location_enrichment
        else:
            raise

    globals()["RNAcola"] = RNAcola
    globals()["location_enrichment"] = location_enrichment
    return RNAcola, location_enrichment


_CORE_ATTRS = ("RNAcola", "location_enrichment")


def __getattr__(name: str):
    """Lazy attribute access for the heavy core API (PEP 562)."""
    if name in _CORE_ATTRS:
        _load_core()
        return globals()[name]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(set(list(globals()) + list(__all__)))


# Lightweight helpers: no spatialdata dependency, zero-cost import, handy in scripts
from .metadata import inspect_any, render_report, render_suggestions, write_json  # noqa: E402
from .sources import (  # noqa: E402
    convert_spatialdata,
    convert_tabular,
    is_spatialdata,
    prepare_stage1_input,
)

__all__ = [
    "__version__",
    "RNAcola",
    "location_enrichment",
    "inspect_any",
    "render_report",
    "render_suggestions",
    "write_json",
    "is_spatialdata",
    "convert_tabular",
    "convert_spatialdata",
    "prepare_stage1_input",
]
