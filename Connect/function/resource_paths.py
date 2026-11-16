"""Resolve shipped files identically in both supported import namespaces."""
from pathlib import Path
import sys


def resource_root() -> Path:
    if getattr(sys, "frozen", False):
        root = getattr(sys, "_MEIPASS", None)
        if not root:
            raise RuntimeError("The frozen runtime did not provide its resource directory.")
        return Path(root).resolve()
    return Path(__file__).resolve().parents[1]


def resource_path(relative_path) -> Path:
    return resource_root() / relative_path


def get_resource_path(relative_path) -> str:
    return str(resource_path(relative_path))
