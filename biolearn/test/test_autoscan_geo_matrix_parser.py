import pandas as pd
import pytest
import requests
from unittest.mock import patch

from biolearn.data_library import (
    AutoScanGeoMatrixParser,
    DataLibrary,
    NoMatrixDataError,
)
from biolearn.util import get_data_file


def test_can_load_autoscan_library_file():
    library = DataLibrary(
        library_file=get_data_file("geo_autoscan_library.yaml")
    )

    assert len(library.sources) > 1


# TODO: Figure out why this is failing on Github with 403
# def test_series_has_matrix_data():
#     library = DataLibrary(
#         library_file=get_data_file("geo_autoscan_library.yaml")
#     )

#     data = library.get("GSE100386").load()

#     assert len(data.metadata) == len(data.dnam.columns)


def test_series_has_no_matrix_data_error():
    library = DataLibrary(
        library_file=get_data_file("geo_autoscan_library.yaml")
    )

    # geo2r now answers scripted requests with a CAPTCHA page, so stub the
    # metadata call and exercise only the matrix check under test
    stub_metadata = pd.DataFrame({"id": ["GSE121633"]})
    with patch.object(
        AutoScanGeoMatrixParser, "_create_metadata", return_value=stub_metadata
    ):
        with pytest.raises(NoMatrixDataError):
            library.get("GSE121633").load()


def _autoscan_parser():
    return AutoScanGeoMatrixParser(
        {
            "matrix_file": "unused",
            "metadata_keys_parse": {},
            "metadata_query": "unused",
        }
    )


def _html_response(status_code):
    response = requests.Response()
    response.status_code = status_code
    response.url = "https://example.org/geo2r"
    response.headers["Content-Type"] = "text/html; charset=utf-8"
    response._content = b"<!doctype html><html>reCAPTCHA</html>"
    return response


def test_metadata_query_non_json_response_error():
    with patch(
        "biolearn.data_library.requests.get",
        return_value=_html_response(200),
    ):
        with pytest.raises(ValueError, match="did not return JSON"):
            _autoscan_parser()._create_metadata("https://example.org/geo2r")


def test_metadata_query_http_error_status():
    with patch(
        "biolearn.data_library.requests.get",
        return_value=_html_response(503),
    ):
        with pytest.raises(requests.HTTPError):
            _autoscan_parser()._create_metadata("https://example.org/geo2r")


def test_metadata_keys_match_labels_case_insensitively():
    parser = AutoScanGeoMatrixParser(
        {
            "matrix_file": "unused",
            "metadata_keys_parse": {
                "Sex": "string",
                "age": "numeric",
                "ChIP": "numeric",
            },
            "metadata_query": "unused",
        }
    )
    # geo2r returns either a separate tag or a single "label: value" string
    characteristics = {
        "GSM1": [
            {"tag": "Sex", "value": "Female"},
            {"tag": "age", "value": "8"},
            {"tag": "ChIP", "value": "6929806004"},
        ],
        "GSM2": [
            {"value": "sex:Male"},
            {"value": "Age:10"},
            {"value": "chip:6929806013"},
        ],
    }
    samples = [
        {
            "acc": acc,
            "entity": {"sample": {"channels": [{"characteristics": chars}]}},
        }
        for acc, chars in characteristics.items()
    ]

    metadata = parser._convert_to_metadata_df(parser.metadata_keys, samples)

    assert list(metadata.columns) == ["id", "Sex", "age", "ChIP"]
    assert metadata["Sex"].tolist() == ["Female", "Male"]
    assert metadata["age"].tolist() == [8, 10]
    assert metadata["ChIP"].tolist() == [6929806004, 6929806013]
