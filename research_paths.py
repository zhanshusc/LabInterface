"""Local research locations shared by demos and acquisition examples.

The application and its automated checks do not require research data.
"""
import json
import os
from pathlib import Path

APP_REPO = Path(__file__).resolve().parent


def _expanded(value):
    return Path(os.path.expandvars(str(value))).expanduser().resolve()


def research_directory():
    override = os.environ.get("LABINTERFACE_RESEARCH_DIR")
    if override:
        return _expanded(override)
    settings = APP_REPO / ".labinterface-local.json"
    if settings.is_file():
        return _expanded(json.loads(settings.read_text(encoding="utf-8"))["research_directory"])
    adjacent = APP_REPO.parent.parent / "LabInterfaceResearch"
    if adjacent.is_dir():
        return adjacent
    return Path.home() / "Documents" / "LabInterfaceResearch"


def data_directory():
    override = os.environ.get("LABINTERFACE_DATA_DIR")
    return _expanded(override) if override else research_directory() / "datasets"


def output_directory():
    override = os.environ.get("LABINTERFACE_OUTPUT_DIR")
    return _expanded(override) if override else research_directory() / "outputs"


def require_data_file(path):
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(
            f"Research dataset not found: {path}\n"
            "Set LABINTERFACE_RESEARCH_DIR or LABINTERFACE_DATA_DIR to your local research folder."
        )
    return path


def first_data_file(pattern):
    matches = sorted(data_directory().glob(pattern))
    if not matches:
        raise FileNotFoundError(
            f"No research data matches {pattern!r} under {data_directory()}.\n"
            "Set LABINTERFACE_RESEARCH_DIR or LABINTERFACE_DATA_DIR to your local research folder."
        )
    return matches[0]
