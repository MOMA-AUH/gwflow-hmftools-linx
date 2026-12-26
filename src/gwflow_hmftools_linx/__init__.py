"""Somatic and germline structural variant interpretation with LINX."""

from .inputs import LinxReference
from .task import linx, linx_germline

__all__ = ["LinxReference", "linx", "linx_germline"]
