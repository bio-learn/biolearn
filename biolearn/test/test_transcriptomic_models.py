import pandas as pd
import pytest

from biolearn import model
from biolearn.data_library import GeoData
from biolearn.util import get_test_data_file, load_test_data_file

TRANSCRIPTOMIC_MODELS = [
    name
    for name, entry in model.model_definitions.items()
    if entry["model"]["type"] == "LinearTranscriptomicModel"
]


@pytest.mark.parametrize("model_name", TRANSCRIPTOMIC_MODELS)
def test_transcriptomic_models_outside_repo_root(
    model_name, tmp_path, monkeypatch
):
    # Run from another working directory: Pasta and REG used to read their
    # gene list with a path relative to it, so they only worked from the
    # repo root.
    monkeypatch.chdir(tmp_path)

    test_data = GeoData.load_csv(
        get_test_data_file("testset/"), "testset", validate=False
    )
    model_entry = model.model_definitions[model_name]
    test_model = model.LinearTranscriptomicModel.from_definition(model_entry)

    actual = test_model.predict(test_data)

    expected = load_test_data_file(f"expected_model_outputs/{model_name}.csv")
    pd.testing.assert_series_equal(
        actual["Predicted"].sort_index(),
        expected["Predicted"].sort_index(),
        check_names=False,
        rtol=0,
        atol=1e-5,
    )
