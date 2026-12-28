"""
Metadata utilities for Biolearn.

Standard encodings for sex / age and lightweight search of library.yaml.
"""

from __future__ import annotations


import math
from typing import Union


def standardize_sex(value: Union[str, int, float, None]) -> Union[int, float]:
    """
    Standardize sex values to the DNA Methylation Array Data Standard.

    Standard: 0 for female, 1 for male, NaN for unknown/missing values.

    Args:
        value: Input sex value in various formats. 2 is read as female, as
            in GEO, NHANES and Framingham.

    Returns:
        0 for female, 1 for male, NaN for unknown/missing
    """
    try:
        # Numbers and numeric text, such as "Sex: 1" in GEO
        return {0: 0, 1: 1, 2: 0}.get(float(value), float("nan"))
    except (TypeError, ValueError):
        labels = {"female": 0, "f": 0, "male": 1, "m": 1}
        return labels.get(str(value).strip().lower(), float("nan"))


def sex_to_numeric(label: str) -> Union[int, float]:
    """Convert sex label to numeric standard format."""
    return standardize_sex(label)


def numeric_to_sex(code: Union[int, float]) -> str:
    """Convert numeric sex code to string representation."""
    if isinstance(code, (int, float)) and math.isnan(code):
        return "unknown"
    elif code == 0:
        return "female"
    elif code == 1:
        return "male"
    else:
        return "unknown"


# ---------------------------------------------------------------------
# 2. Iterator that copes with every library.yaml layout
# ---------------------------------------------------------------------
def _iter_library_items():
    """
    Yield ``(series_id, entry_dict)`` pairs.

    Handles all known *library.yaml* formats, including mappings,
    datasets, and flat item arrays.
    """
    import os
    from importlib import resources
    from pathlib import Path

    import yaml

    lib_path = Path(
        os.getenv("BIOLEARN_LIBRARY_PATH")
        or resources.files("biolearn.data").joinpath("library.yaml")
    )
    lib = yaml.safe_load(lib_path.read_text())

    # layout A: mapping at top level
    if isinstance(lib, dict) and "metadata" in next(iter(lib.values())):
        yield from lib.items()
        return

    # layout B: wrapped mapping
    if isinstance(lib, dict) and "datasets" in lib:
        yield from lib["datasets"].items()
        return

    # layout C: array of items
    if isinstance(lib, dict) and "items" in lib:
        for entry in lib["items"]:
            sid = entry.get("id") or entry.get("series_id")
            if sid:
                yield sid, entry
        return

    raise ValueError("Unrecognised library.yaml layout")
