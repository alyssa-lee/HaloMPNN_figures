#!/usr/bin/env python3
"""Registers the Myriad Pro font family with matplotlib and makes it the
default (matching the Myriad Pro used in the Illustrator figure files).

Importing this module is enough: it registers every weight/style found in
``myriad-pro/`` and sets ``font.family`` globally, so all figures pick it up
without further changes.
"""

from __future__ import annotations

import glob
import os

import matplotlib
import matplotlib.font_manager as fm

_FONT_DIR = os.path.join(os.path.dirname(__file__), "..", "myriad-pro")


def _register() -> bool:
    paths = glob.glob(os.path.join(_FONT_DIR, "*.otf")) + glob.glob(
        os.path.join(_FONT_DIR, "*.OTF")
    )
    if not paths:
        return False
    for path in paths:
        fm.fontManager.addfont(path)
    matplotlib.rcParams["font.family"] = "Myriad Pro"
    return True


_register()
