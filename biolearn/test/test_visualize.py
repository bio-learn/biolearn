import pandas as pd
import pytest

pytest.importorskip("seaborn")  # comes with biolearn[plotting]
from biolearn.data_library import GeoData
from biolearn.visualize import compute_age_group_stats, get_predictions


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


class FakeModelMissingName:
    details = {}

    def predict(self, data):
        raise AssertionError(
            "predict should not run before the name validation"
        )


class FakeModelWithName:
    details = {"name": "TestClock"}
    predicted = False

    def predict(self, data):
        self.predicted = True
        return pd.DataFrame({"Predicted": [1.0, 2.0]}, index=["a", "b"])


def test_get_predictions_raises_value_error_for_missing_name():
    with pytest.raises(ValueError, match="must contain a .name."):
        get_predictions([FakeModelMissingName()], data=None)


def test_get_predictions_renames_column_with_model_name():
    model = FakeModelWithName()
    results = get_predictions([model], data=None)
    assert model.predicted
    assert "TestClock_Predicted" in results[0].columns
