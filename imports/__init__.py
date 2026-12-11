"""Compatibility namespace for the single application processing implementation."""
from pathlib import Path

__path__ = [str(Path(__file__).resolve().parents[1] / "LabInterfaceApp" / "imports")]
