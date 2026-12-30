import numpy as np
import pandas as pd
import pytest

pytest.importorskip("lifelines")  # comes with biolearn[examples]

from biolearn.mortality import (
    calculate_mortality_hazard_ratios,
    calculate_age_adjusted_c_index,
    calculate_log_rank_test,
)


class _FakeData:
    def __init__(self, metadata):
        self.metadata = metadata


def _metadata(n=40, seed=0):
    rng = np.random.default_rng(seed)
    return pd.DataFrame(
        {
            "age": rng.uniform(50, 90, n),
            "dead": rng.integers(0, 2, n),
            "years_until_death": rng.uniform(0.5, 10, n),
        }
    )


def _predictor_results(metadata, seed=1):
    rng = np.random.default_rng(seed)
    return pd.DataFrame(
        {"ClockA": rng.normal(size=len(metadata))}, index=metadata.index
    )


@pytest.mark.parametrize(
    "fn",
    [
        calculate_mortality_hazard_ratios,
        calculate_age_adjusted_c_index,
        calculate_log_rank_test,
    ],
)
def test_handles_missing_years_until_death(fn):
    metadata = _metadata()
    # A subject with known death status but no recorded follow-up time
    # should be dropped, not crash the Cox fit.
    metadata.loc[metadata.index[0], "years_until_death"] = np.nan
    predictor_results = _predictor_results(metadata)

    result = fn(_FakeData(metadata), predictor_results)

    assert len(result) == 1
    assert result["Clock"].iloc[0] == "ClockA"


@pytest.mark.parametrize(
    "fn",
    [
        calculate_mortality_hazard_ratios,
        calculate_age_adjusted_c_index,
        calculate_log_rank_test,
    ],
)
def test_handles_missing_age(fn):
    metadata = _metadata()
    metadata.loc[metadata.index[0], "age"] = np.nan
    predictor_results = _predictor_results(metadata)

    result = fn(_FakeData(metadata), predictor_results)

    assert len(result) == 1
