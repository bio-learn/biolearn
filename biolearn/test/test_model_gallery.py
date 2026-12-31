import subprocess
import sys
import warnings
import numpy as np
import pandas as pd
import pytest
from biolearn.data_library import GeoData
from biolearn.util import get_data_file, get_test_data_file
from biolearn.model import LinearMethylationModel, model_definitions
from biolearn.model_gallery import ModelGallery


def no_transform(_):
    return _


def test_methylation_model_can_report_sites():
    coefficient_file = get_data_file("Horvath1.csv")
    test_model = LinearMethylationModel(coefficient_file, no_transform)

    some_expected_cpgs = ["cg00945507", "cg04528819", "cg14727952"]
    expected_cpg_count = 353

    result_sites = test_model.methylation_sites()
    assert expected_cpg_count == len(
        result_sites
    ), f"Expected count {expected_cpg_count} but got {len(result_sites)}"
    assert all(
        cpg in result_sites for cpg in some_expected_cpgs
    ), f"Some expected CpGs not found in result"


# Sample Model Data for testing
sample_data = {
    "Horvathv1": {
        "year": 2013,
        "species": "Human",
        "tissue": "Multi-tissue",
        "source": "https://genomebiology.biomedcentral.com/articles/10.1186/gb-2013-14-10-r115",
        "model": {
            "type": "LinearMethylationModel",
            "file": "Horvath1.csv",
            "transform": lambda sum: sum + 0.696,
        },
    },
    "SampleModel2": {
        "year": 2020,
        "species": "Human",
        "tissue": "Brain",
        "source": "https://samplelink.com",
        "model": {
            "type": "LinearMethylationModel",
            "file": "Horvath2.csv",
            "transform": lambda sum: sum + 1.0,
        },
    },
}


def test_init_with_bad_data():
    # This example assumes a bad data structure, adjust accordingly
    bad_data = {"ModelName": "SomeStringInsteadOfDict"}
    with pytest.raises(
        ValueError, match="Expected dictionary for model definition, got"
    ):
        ModelGallery(bad_data)


def test_get_model_by_name():
    gallery = ModelGallery(sample_data)
    model = gallery.get("Horvathv1")
    assert model.details["year"] == 2013


def test_get_nonexistent_model_by_name():
    gallery = ModelGallery(sample_data)
    with pytest.raises(KeyError, match="Model not found:"):
        gallery.get("NonExistentModel")


def test_search_with_no_parameters():
    gallery = ModelGallery(sample_data)
    results = gallery.search()
    assert len(results) == len(sample_data)
    assert "Horvathv1" in results
    assert "SampleModel2" in results


def test_search_by_parameters():
    gallery = ModelGallery(sample_data)
    results = gallery.search(species="Human", tissue="Brain")
    assert len(results) == 1
    assert "SampleModel2" in results


def test_imports_without_optional_dependencies():
    # A plain install has neither torch nor seaborn. Run in a fresh
    # interpreter because this one has already imported them.
    code = """
import sys

class Blocked:
    def find_spec(self, name, path=None, target=None):
        if name in ("torch", "seaborn"):
            raise ModuleNotFoundError(name)

sys.meta_path.insert(0, Blocked())
from biolearn.data_library import DataLibrary
from biolearn.model_gallery import ModelGallery
ModelGallery().get("Horvathv1")
try:
    ModelGallery().get("AltumAge")
except ImportError as e:
    assert "biolearn[altumage]" in str(e)
else:
    raise AssertionError("AltumAge loaded without torch")
"""
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr


def _sample_data():
    data = GeoData.load_csv(get_test_data_file("testset/"), "testset")
    samples = data.dnam.columns[:4]
    return GeoData(data.metadata.loc[samples], dnam=data.dnam[samples])


@pytest.mark.parametrize(
    "name",
    [
        name
        for name, definition in model_definitions.items()
        if definition["model"]["type"]
        not in (
            "HurdleAPIModel",
            "LinearMultipartProteomicModel",
            "LinearTranscriptomicModel",
        )
    ],
)
def test_data_without_the_clocks_cpgs_raises(name):
    data = GeoData(
        pd.DataFrame({"age": [30.0], "sex": [0]}, index=["s1"]),
        dnam=pd.DataFrame({"s1": [0.5]}, index=["not_a_cpg"]),
    )
    with pytest.raises(ValueError, match="CpG"):
        ModelGallery().get(name).predict(data)


@pytest.mark.parametrize(
    "name", ["Horvathv1", "DeconvoluteBlood450K", "DownSyndrome"]
)
def test_cpgs_without_values_raise(name):
    data = _sample_data()
    data.dnam[:] = float("nan")
    with pytest.raises(ValueError, match="have no values"):
        ModelGallery().get(name).predict(data)


def test_repeated_cpgs_raise():
    data = _sample_data()
    clock = ModelGallery().get("Horvathv1")
    repeated = data.dnam.loc[clock.methylation_sites()[:5]]
    data.dnam = pd.concat([data.dnam, repeated])
    with pytest.raises(ValueError, match="more than one row"):
        clock.predict(data)


def test_deconvolution_raises_when_no_site_is_complete():
    data = _sample_data()
    data.dnam.iloc[::2, 0] = float("nan")
    data.dnam.iloc[1::2, 1] = float("nan")
    with pytest.raises(ValueError, match="missing in some sample"):
        ModelGallery().get("DeconvoluteBlood450K").predict(data)


@pytest.mark.parametrize(
    "name", ["Horvathv1", "DunedinPACE", "GrimAgeV2", "DeconvoluteBlood450K"]
)
def test_failed_sample_does_not_change_other_results(name):
    data = _sample_data()
    failed, *good = data.dnam.columns
    clock = ModelGallery().get(name)
    alone = GeoData(data.metadata.loc[good], dnam=data.dnam[good])
    # AgeAccelGrim is relative to a line fitted through every sample
    expected = clock.predict(alone).drop(
        columns="AgeAccelGrim", errors="ignore"
    )
    data.dnam[failed] = float("nan")
    result = clock.predict(data).loc[good, expected.columns]
    pd.testing.assert_frame_equal(result, expected, rtol=0, atol=1e-6)


def test_warns_about_samples_with_too_little_data():
    data = _sample_data()
    clock = ModelGallery().get("Horvathv1")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        clock.predict(data)
    data.dnam.iloc[:, 0] = float("nan")
    with pytest.warns(UserWarning, match="1 of 4 samples .* lowest has 0%"):
        clock.predict(data)


def _sex_data():
    data = GeoData.load_csv(get_test_data_file("testset/"), "testset")
    clock = ModelGallery().get("SexEstimation")
    y = data.dnam.index.isin(
        clock.coefficients.index[clock.coefficients["CHR"] == "Y"]
    )
    return data, clock, y


def test_sex_estimation_raises_without_y_sites():
    data, clock, y = _sex_data()
    data.dnam = data.dnam[~y]
    with pytest.raises(ValueError, match="no values for Y chromosome"):
        clock.predict(data)


def test_sex_estimation_when_y_sites_are_blank_for_women():
    data, clock, y = _sex_data()
    data.dnam.loc[y, data.metadata.index[data.metadata["sex"] == 0]] = None
    expected = data.metadata["sex"].map({0: "Female", 1: "Male"})
    result = clock.predict(data)["predicted_sex"]
    assert (result == expected[result.index]).all()


@pytest.mark.parametrize("blank", ["X", "Y", "all"])
def test_sex_estimation_gives_no_answer_without_enough_data(blank):
    data, clock, _ = _sex_data()
    chromosome = clock.coefficients["CHR"].reindex(data.dnam.index)
    man = data.metadata.index[data.metadata["sex"] == 1][0]
    data.dnam.loc[(chromosome == blank) | (blank == "all"), man] = None
    with pytest.warns(UserWarning, match=f"No sex for 1 of 10 .*{man}"):
        result = clock.predict(data)["predicted_sex"]
    assert result.index[result.isna()].tolist() == [man]


def test_sex_estimation_raises_with_only_x_and_y_sites():
    data, clock, _ = _sex_data()
    chromosome = clock.coefficients["CHR"].reindex(data.dnam.index)
    data.dnam = data.dnam[chromosome.isin(["X", "Y"])]
    with pytest.raises(ValueError, match="other chromosomes"):
        clock.predict(data)


TRANSCRIPTOMIC_MODELS = [
    name
    for name, definition in model_definitions.items()
    if definition["model"]["type"] == "LinearTranscriptomicModel"
]


@pytest.mark.parametrize("name", TRANSCRIPTOMIC_MODELS)
def test_transcriptomic_models_work_with_default_imputation(name):
    # The default imputation fills in CpG sites, which transcriptomic models
    # don't have, so get() without arguments must not add it.
    rna = pd.DataFrame({"s1": [1.0], "s2": [2.0]}, index=["ENSG00000000003"])
    data = GeoData(pd.DataFrame(index=["s1", "s2"]), rna=rna)
    result = ModelGallery().get(name).predict(data)
    assert list(result.index) == ["s1", "s2"]


def _one_clean_sample(model_name="Horvathv1"):
    model = ModelGallery().get(model_name, imputation_method="none")
    sites = sorted(model.methylation_sites())
    values = pd.Series(
        np.linspace(0.1, 0.9, len(sites)), index=sites, dtype=float
    )
    dnam = pd.DataFrame({"s1": values})
    data = GeoData(pd.DataFrame(index=["s1"]), dnam=dnam)
    return model, data


def test_blank_values_are_refused_rather_than_counted_as_zero():
    # pandas sum() skips blanks, so without this check a missing measurement
    # contributes nothing and the clock returns an ordinary looking age that
    # is wrong. On the 450k averages this repo ships, blanking 5% of Horvath
    # v1's sites moved the answer by a median of 5.2 years, up to 25.
    model, data = _one_clean_sample()
    clean = model.predict(data)["Predicted"].iloc[0]
    data.dnam.iloc[:18, 0] = np.nan

    with pytest.raises(ValueError) as caught:
        model.predict(data)

    message = str(caught.value)
    assert "s1 (18 of 353)" in message
    assert "count as zero" in message
    assert np.isfinite(clean)


def test_a_repeated_cpg_is_refused_rather_than_counted_twice():
    model, data = _one_clean_sample()
    repeated = data.dnam.index[0]
    data.dnam = pd.concat([data.dnam, data.dnam.iloc[[0]]])

    with pytest.raises(ValueError) as caught:
        model.predict(data)

    assert repeated in str(caught.value)
    assert "more than one row" in str(caught.value)


def test_clean_data_is_unaffected_by_the_new_checks():
    model, data = _one_clean_sample()

    predicted = model.predict(data)["Predicted"].iloc[0]

    assert np.isfinite(predicted)
