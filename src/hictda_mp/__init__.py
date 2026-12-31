# SPDX-License-Identifier: Apache-2.0
"""HICTDA-MP: multiparameter persistent homology descriptors of Hi-C data."""
from ._meta import TITLE, __version__
from .analysis import Config, Result, analyze
from .core import self_check
from .hicio import HicError, Window, file_info, load_window

__all__ = ["TITLE", "__version__", "Config", "Result", "analyze", "self_check",
           "HicError", "Window", "file_info", "load_window"]
