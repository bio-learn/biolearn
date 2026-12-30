import pytest
import pandas as pd
import numpy as np
from biolearn.model_gallery import ModelGallery
from biolearn.data_library import GeoData
from biolearn.util import get_test_data_file


def get_test_data():
    return GeoData.load_csv(
        get_test_data_file("testset/"), "testset", validate=False
    )


def test_grimage_missing_sex_column():
    """Test that missing sex column gives helpful error message."""
    test_data = get_test_data()
    test_data.metadata = test_data.metadata.drop(columns=["sex"])

    gallery = ModelGallery()
    grimage_model = gallery.get("GrimAgeV2")

    with pytest.raises(ValueError) as exc_info:
        grimage_model.predict(test_data)

    error_msg = str(exc_info.value)
    assert "GrimAge requires 'sex' column" in error_msg
    assert "SexEstimation" in error_msg


def test_grimage_missing_age_column():
    """Test that missing age column gives clear error message."""
    test_data = get_test_data()
    test_data.metadata = test_data.metadata.drop(columns=["age"])

    gallery = ModelGallery()
    grimage_model = gallery.get("GrimAgeV2")

    with pytest.raises(ValueError) as exc_info:
        grimage_model.predict(test_data)

    error_msg = str(exc_info.value)
    assert "GrimAge requires 'age' column" in error_msg


def test_grimage_nan_sex_values():
    """Test that NaN sex values give helpful error message."""
    test_data = get_test_data()
    test_data.metadata.loc[test_data.metadata.index[0], "sex"] = np.nan

    gallery = ModelGallery()
    grimage_model = gallery.get("GrimAgeV2")

    with pytest.raises(ValueError) as exc_info:
        grimage_model.predict(test_data)

    error_msg = str(exc_info.value)
    assert "cannot process samples with unknown sex" in error_msg
    assert "SexEstimation" in error_msg


def test_grimage_sample_mismatch():
    """Test that mismatched samples between methylation and metadata give clear error."""
    test_data = get_test_data()
    # Remove one sample from metadata to create mismatch
    test_data.metadata = test_data.metadata.iloc[1:]

    gallery = ModelGallery()
    grimage_model = gallery.get("GrimAgeV2")

    with pytest.raises(ValueError) as exc_info:
        grimage_model.predict(test_data)

    error_msg = str(exc_info.value)
    assert "Methylation data contains samples without metadata" in error_msg
    assert (
        "Ensure all samples in methylation matrix have corresponding metadata"
        in error_msg
    )


def test_grimage_does_not_modify_input_data():
    """Predicting must not add rows to the caller's methylation matrix."""
    test_data = get_test_data()
    original_index = test_data.dnam.index.copy()

    gallery = ModelGallery()
    for name in ["GrimAgeV1", "GrimAgeV2"]:
        gallery.get(name, imputation_method="none").predict(test_data)

    assert test_data.dnam.index.equals(original_index)


@pytest.mark.parametrize(
    "female, male", [("F", "M"), ("female", "male"), (2, 1)]
)
def test_grimage_reads_other_sex_codes(female, male):
    """They used to count as male, which also changed the age of women."""
    data = get_test_data()
    clock = ModelGallery().get("GrimAgeV1")
    expected = clock.predict(data)
    data.metadata["sex"] = data.metadata["sex"].map({0: female, 1: male})
    pd.testing.assert_frame_equal(clock.predict(data), expected)
