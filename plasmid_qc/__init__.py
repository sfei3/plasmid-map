"""Development package wrapper for the local plasmid_qc source tree."""

from __future__ import annotations

from pathlib import Path

_INNER_PACKAGE = Path(__file__).resolve().parent / "plasmid_qc"
__path__.append(str(_INNER_PACKAGE))

__version__ = "0.1.0"
