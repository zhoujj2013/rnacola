"""Single source of truth for the version number.

Kept separate so lightweight modules like ``rnacola.inspect`` can read the
version without triggering the heavy imports in ``rnacola/__init__.py``.
"""

__version__ = "0.4.0"
