"""Post-load correction functions for GEO datasets with known issues."""

# Registry maps correction names to functions taking (geo_data, source_path).
# Shifted characteristics rows (e.g. GSE110554, issue #87) are handled by a
# `key:` lookup in library.yaml instead of a correction.
CORRECTIONS = {}


def apply_correction(name, geo_data, source_path):
    """Apply a named correction to GeoData."""
    if name not in CORRECTIONS:
        raise ValueError(f"Unknown correction: {name}")
    return CORRECTIONS[name](geo_data, source_path)
