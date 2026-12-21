"""RNAcola v4: subcellular RNA colocalization analysis.

Public API (usable directly in Jupyter)::

    from rnacola import RNAcola, location_enrichment

    # Low-level helpers are also available on demand
    from rnacola import inspect_any, render_report   # input metadata inspection
    from rnacola import render_suggestions           # suggestions section only
    from rnacola import prepare_stage1_input         # TSV/zarr -> 6-column CSV

v4 only *adds* APIs compared with v3; existing signatures are kept, so old
notebooks need no changes.
"""

import sys
import types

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


try:
    import warnings as _warnings

    # Importing rnacola pulls in spatialdata / scanpy / dask, which print a batch
    # of unrelated deprecation warnings. Mute them only during package import and
    # restore the caller's warnings settings right afterwards, so user code is
    # unaffected.
    with _warnings.catch_warnings():
        _warnings.simplefilter("ignore")
        from .rnacola import RNAcola, location_enrichment
except ImportError as _exc:
    if getattr(_exc, "name", "") == "suds" or "suds" in str(_exc):
        _install_suds_stub()
        with _warnings.catch_warnings():
            _warnings.simplefilter("ignore")
            from .rnacola import RNAcola, location_enrichment
    else:
        raise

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
