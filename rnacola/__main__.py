#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Entry point for ``python -m rnacola``.

This lets you run it directly even without a console script installed::

    python -m rnacola check --input sample.zarr
"""

import sys

from .cli import main

if __name__ == "__main__":
    sys.exit(main())
