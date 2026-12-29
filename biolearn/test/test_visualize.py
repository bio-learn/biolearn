import pandas as pd
import pytest

pytest.importorskip("seaborn")  # comes with biolearn[plotting]

from biolearn.data_library import GeoData
from biolearn.visualize import compute_age_group_stats


def create_sexed_geodata():
    samples = [f"s{i}" for i in range(10)]
    metadata = pd.DataFrame(
        {
            "age": [30, 35, 40, 45, 50, 55, 60, 65, 70, 75],
            "sex": [0, 1, 0, 1, 0, 1, 0, 1, 0, 1],
        },
        index=samples,
    )
    dnam = pd.DataFrame(
        {s: [0.5 + 0.01 * i] for i, s in enumerate(samples)},
        index=["cg00000001"],
    )
    return GeoData(metadata, dnam=dnam)


def test_compute_age_group_stats_splits_by_sex():
    geo = create_sexed_geodata()
    stats_df, _ = compute_age_group_stats(
        {"synthetic": geo}, "cg00000001", age_bins=2
    )
    assert (stats_df["male_count"] > 0).all()
    assert (stats_df["female_count"] > 0).all()
