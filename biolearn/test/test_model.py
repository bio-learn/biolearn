import pytest
from math import isclose
import pandas as pd
from collections import defaultdict
import numpy as np
from biolearn import model
from biolearn.util import (
    get_test_data_file,
    load_test_data_file,
)
from biolearn.data_library import GeoData
import pickle

TOLERANCES = defaultdict(lambda: 1e-5)
# AltumAge: TF→Torch port can differ ~1e-4 across platforms/versions.
TOLERANCES["AltumAge"] = 2e-4
# MiAge: iterative algorithm can drift ~3e-5 across Python/platform versions.
TOLERANCES["MiAge"] = 5e-5
# Deconvolution models solve a QP whose optimum is flat: different cvxpy
# solvers reach the same objective value (within 5e-9) but can land on
# slightly different cell proportions, up to about 1e-5, depending on
# which solver is installed.
TOLERANCES["DeconvoluteBlood450K"] = 3e-5
TOLERANCES["DeconvoluteBloodEPIC"] = 3e-5
TOLERANCES["TwelveCellDeconvoluteBloodEPIC"] = 3e-5

sample_inputs = load_test_data_file("testset/testset_methylation_part0.csv")


@pytest.mark.parametrize(
    "model_name, model_entry", model.model_definitions.items()
)
def test_models(model_name, model_entry):
    # TODO: Make testing more intelligent for different model types.
    # TODO: Add testing for LinearTranscriptomicModel
    # Skip models that don't have tests
    model_type = model_entry["model"]["type"]
    if model_type in [
        "NotImplemented",
        "LinearTranscriptomicModel",
        "HurdleAPIModel",
    ]:
        pytest.skip(
            f"Model type {model_type} for {model_name} does not have a testing pattern - skipping test"
        )

    test_data = GeoData.load_csv(
        get_test_data_file("testset/"), "testset", validate=False
    )

    # Check if the model class exists
    try:
        model_class = getattr(model, model_entry["model"]["type"])
    except AttributeError:
        pytest.fail(
            f"Model class '{model_entry['model']['type']}' not found in biolearn.model"
        )

    # Instantiate the model
    test_model = model_class.from_definition(model_entry)

    if model_type == "LinearMethylationModel":
        required_cpgs = test_model.methylation_sites()
        missing_cpgs = sorted(set(required_cpgs) - set(test_data.dnam.index))
        if missing_cpgs:
            missing_preview = missing_cpgs[0]
            with pytest.raises(
                ValueError,
                match=rf"Missing required CpG sites.*{missing_preview}",
            ):
                test_model.predict(test_data)
            return

    actual_results = test_model.predict(test_data).sort_index()

    one = test_data.copy()
    one.metadata = one.metadata[:1]
    one.dnam = one.dnam.iloc[:, :1]
    one.protein_olink = one.protein_olink[:1]
    assert len(test_model.predict(one)) == 1, "Must work for one sample"

    # Load the expected results
    expected_results = load_test_data_file(
        f"expected_model_outputs/{model_name}.csv"
    ).sort_index()

    # Assertions and discrepancy checks
    assert len(expected_results) == len(
        actual_results
    ), f"For {model_name}: DataFrames do not have the same length"

    discrepancies = []
    for idx in expected_results.index:
        for col in expected_results.columns:
            expected_val = expected_results.loc[idx, col]
            actual_val = actual_results.loc[idx, col]

            if isinstance(expected_val, float) and not isclose(
                actual_val, expected_val, abs_tol=TOLERANCES[model_name]
            ):
                discrepancies.append((idx, col, expected_val, actual_val))
            elif (
                not isinstance(expected_val, float)
                and expected_val != actual_val
            ):
                print(type(expected_val))
                discrepancies.append((idx, col, expected_val, actual_val))

    assert not discrepancies, "\n".join(
        [
            f"For {model_name}: Discrepancy at index {idx}, column {col}: expected {expected}, but got {actual}"
            for idx, col, expected, actual in discrepancies
        ]
    )


def test_dunedin_pace_normalization():
    test_data = GeoData.load_csv(get_test_data_file("testset/"), "testset")
    sample_inputs = test_data.dnam

    actual = model.dunedin_pace_normalization(sample_inputs)
    data_file_path = get_test_data_file("pace_normalized.pkl")
    with open(data_file_path, "rb") as file:
        expected = pickle.load(file)

    # The reference fixture stores probe IDs in an ``ID_REF`` column with a
    # default RangeIndex, whereas the loader returns CpG-indexed data. Align the
    # fixture's orientation to ``actual`` before comparing; otherwise the axes
    # don't match and the comparison is vacuous. (On older pandas ``stack()``
    # silently dropped the misaligned NaNs, so this test passed without ever
    # comparing values; pandas 3.0 keeps them, surfacing a KeyError instead.)
    if "ID_REF" in expected.columns:
        expected = expected.set_index("ID_REF")
        expected.index.name = actual.index.name
    expected = expected.reindex(index=actual.index, columns=actual.columns)

    # Count mismatches from the boolean mask directly, independent of how
    # ``stack()`` treats NaNs across pandas versions.
    mismatch_mask = np.abs(actual - expected) > 0.000001
    total_mismatches = int(mismatch_mask.to_numpy().sum())
    percentage_mismatched = (total_mismatches / actual.size) * 100

    # Display up to the first 100 mismatching cells, if any.
    if total_mismatches:
        stacked = mismatch_mask.stack()
        for row, col in stacked[stacked].index[:100]:
            print(
                f"Location: ({row}, {col}), "
                f"Actual: {actual.at[row, col]}, Expected: {expected.at[row, col]}"
            )

    print(
        f"Total mismatches: {total_mismatches} ({percentage_mismatched:.2f}%)"
    )

    # Your actual assertion can be here based on your needs, e.g.,
    assert (
        total_mismatches == 0
    ), "Dataframes are not equal within the given tolerance."


def test_deconvolution_proportions_are_not_negative():
    entry = model.model_definitions["DeconvoluteBlood450K"]
    deconvolution = model.DeconvolutionModel.from_definition(entry)
    data = GeoData.load_csv(get_test_data_file("testset/"), "testset")
    proportions = deconvolution.predict(data)
    assert (proportions >= 0).all(axis=None)
    assert np.allclose(proportions.sum(axis=1), 1)


def test_depression_barbu_uses_m_values_without_undocumented_intercept():
    """Barbu weights were fitted on residualised M-values, not beta values."""
    entry = model.model_definitions["DepressionBarbu"]
    barbu = model.LinearMethylationModel.from_definition(entry)
    assert "intercept" not in barbu.coefficients.index

    weights = barbu.coefficients["CoefficientTraining"]
    data = GeoData.load_csv(
        get_test_data_file("testset/"), "testset", validate=False
    )
    betas = data.dnam.loc[weights.index]
    m_values = np.log2(
        betas.clip(1e-6, 1 - 1e-6) / (1 - betas.clip(1e-6, 1 - 1e-6))
    )
    expected = m_values.mul(weights, axis=0).sum(axis=0).sort_index()

    predicted = barbu.predict(data)["Predicted"].sort_index()
    assert np.allclose(predicted, expected, atol=1e-5)

    # The beta-based score is not equivalent to the published M-value score.
    beta_score = betas.mul(weights, axis=0).sum(axis=0).sort_index()
    assert np.corrcoef(beta_score, expected)[0, 1] < 0.8

    # Extreme beta values must not produce inf/nan M-values.
    bounded = model.beta_to_m_values(pd.DataFrame({"a": [0.0, 1.0, 0.5]}))
    assert np.isfinite(bounded.to_numpy()).all()


# Run the test
if __name__ == "__main__":
    pytest.main([__file__])
