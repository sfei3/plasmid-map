from __future__ import annotations

import importlib
import platform
import shutil
from typing import Any


def collect_install_diagnostics() -> dict[str, Any]:
    bio_spec = importlib.util.find_spec("Bio")
    biopython_available = bio_spec is not None
    biopython_version = None
    seqio_available = False
    snapgene_available = False
    abi_available = False

    if biopython_available:
        try:
            import Bio
            from Bio import SeqIO

            biopython_version = getattr(Bio, "__version__", "unknown")
            seqio_available = True
            abi_available = _format_available(SeqIO, "abi")
            snapgene_available = _format_available(SeqIO, "snapgene")
        except Exception:
            seqio_available = False

    package_import_status = {}
    for module_name in [
        "plasmid_qc.alignment",
        "plasmid_qc.io",
        "plasmid_qc.library",
        "plasmid_qc.variants",
        "plasmid_qc.consequences",
        "plasmid_qc.unexpected",
    ]:
        try:
            importlib.import_module(module_name)
            package_import_status[module_name] = "ok"
        except Exception as exc:
            package_import_status[module_name] = f"error: {exc}"

    blastn_path = shutil.which("blastn")
    return {
        "python_version": platform.python_version(),
        "python_executable": _python_executable(),
        "biopython": {
            "available": biopython_available,
            "version": biopython_version,
            "seqio_available": seqio_available,
        },
        "ab1_reading_available": abi_available,
        "snapgene_reading_available": snapgene_available,
        "blastn_available": blastn_path is not None,
        "blastn_path": blastn_path,
        "package_import_status": package_import_status,
    }


def format_install_diagnostics(diagnostics: dict[str, Any]) -> str:
    biopython = diagnostics["biopython"]
    lines = [
        f"Python version: {diagnostics['python_version']}",
        f"Python executable: {diagnostics['python_executable']}",
        "Biopython: "
        + (
            f"available ({biopython['version']})"
            if biopython["available"]
            else "not installed; install with: python -m pip install biopython"
        ),
        f"AB1 reading: {'available' if diagnostics['ab1_reading_available'] else 'not available'}",
        f"SnapGene .dna reading: {'available' if diagnostics['snapgene_reading_available'] else 'not available'}",
        "BLAST+ blastn: "
        + (
            f"available at {diagnostics['blastn_path']}"
            if diagnostics["blastn_available"]
            else "not installed (optional)"
        ),
        "Package imports:",
    ]
    for module_name, status in diagnostics["package_import_status"].items():
        lines.append(f"  {module_name}: {status}")
    return "\n".join(lines)


def _format_available(seqio_module: Any, fmt: str) -> bool:
    try:
        return fmt in getattr(seqio_module, "_FormatToIterator", {})
    except Exception:
        return False


def _python_executable() -> str:
    try:
        import sys

        return sys.executable
    except Exception:
        return "unknown"

