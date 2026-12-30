import pytest
import os
import pandas as pd
import numpy as np
from io import StringIO
from biolearn.data_library import (
    parse_library_file,
    DataSource,
    DataLibrary,
    GeoData,
    GeoSeriesMatrix,
    rename_to_sample_ids,
)
from biolearn.model import get_data_file
from biolearn.util import get_test_data_file
from biolearn.util import load_test_data_file, get_test_data_file

import pandas as pd


def test_quality_report():
    geo_data_instance = GeoData.load_csv(
        get_test_data_file("testset/"), "testset"
    )
    actual_report = geo_data_instance.quality_report()

    expected_report = load_test_data_file("test_quality_report.csv")

    # Directly compare the actual and expected reports
    pd.testing.assert_frame_equal(
        actual_report.sample_report,
        expected_report,
        check_dtype=True,
        check_like=True,
    )


def test_blank_file_gives_error():
    file_contents = " "
    test_file = StringIO()
    test_file.write(file_contents)
    with pytest.raises(ValueError) as e:
        parse_library_file(test_file)
    assert str(e.value) == "File must be YAML format with 'items' at root"


def test_can_load_single_item_correctly():
    file_contents = """
---
items:
- id: GSE40279
  title: An informative title
  summary: A Useful Summary
  format: Illumina450k
  organism: human
  path: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40279/matrix/GSE40279_series_matrix.txt.gz
  parser:
    type: geo-matrix
    metadata:
      age:
        key: age
        parse: numeric
"""
    test_file = StringIO(file_contents)
    actual = parse_library_file(test_file)

    assert len(actual) == 1
    item = actual[0]
    assert item.id == "GSE40279"
    assert item.title == "An informative title"
    assert item.format == "Illumina450k"
    assert item.organism == "human"
    assert (
        item.path
        == "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40279/matrix/GSE40279_series_matrix.txt.gz"
    )
    assert item.parser.metadata == {"age": {"key": "age", "parse": "numeric"}}


def test_missing_id_gives_error():
    file_contents = """
---
items:
- title: An informative title
  path: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40279/matrix/GSE40279_series_matrix.txt.gz
  parser:
    type: geo-matrix
    metadata:
      age:
        key: age
        parse: numeric
"""
    test_file = StringIO(file_contents)
    with pytest.raises(ValueError) as e:
        parse_library_file(test_file)
    assert str(e.value) == "'id' key is missing in item"


def test_unknown_parser_type_gives_error():
    file_contents = """
---
items:
- id: GSE40279
  path: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40279/matrix/GSE40279_series_matrix.txt.gz
  parser:
    type: unknown-parser
    metadata:
      age:
        key: age
        parse: numeric
"""
    test_file = StringIO(file_contents)
    with pytest.raises(ValueError) as e:
        parse_library_file(test_file)
    assert str(e.value) == "Unknown parser type: unknown-parser"


def test_missing_path_gives_error():
    file_contents = """
---
items:
- id: GSE40279
  parser:
    type: geo-matrix
    metadata:
      age:
        key: age
        parse: numeric
"""
    test_file = StringIO(file_contents)
    with pytest.raises(ValueError) as e:
        parse_library_file(test_file)
    assert str(e.value) == "'path' key is missing in item"


def test_missing_parser_gives_error():
    file_contents = """
---
items:
- id: GSE40279
  path: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40279/matrix/GSE40279_series_matrix.txt.gz
"""
    test_file = StringIO(file_contents)
    with pytest.raises(ValueError) as e:
        parse_library_file(test_file)
    assert str(e.value) == "'parser' key is missing in item"


def test_can_load_library_file():
    library_file = get_data_file("library.yaml")
    with open(library_file, "r") as the_file:
        actual = parse_library_file(the_file)

    assert len(actual) > 1


def test_can_load_dnam():
    data_source_spec = {
        "id": "TestData",
        "path": get_test_data_file("geo_dnam_test_file"),
        "parser": {
            "type": "geo-matrix",
            "metadata": {
                "age": {"key": "age", "parse": "numeric"},
                "sex": {"key": "gender", "parse": "sex"},
                "cancer": {"key": "cancer type (ICD-10)", "parse": "string"},
            },
        },
    }
    source = DataSource(data_source_spec)

    df = source.load()
    # Verify data set is of known size
    dnam = df.dnam
    assert dnam.shape == (37, 5)
    assert df.metadata.shape == (5, 3)
    assert "cancer" in df.metadata.columns.to_list()
    assert np.issubdtype(df.metadata["age"], np.number)
    assert np.issubdtype(df.metadata["sex"], np.number)
    # Check that all sex values are valid (0, 1, or NaN)
    assert (
        df.metadata["sex"].isin([0, 1]).all()
        or df.metadata["sex"].isna().any()
    )
    assert all(
        np.issubdtype(dnam[col].dtype, np.number) for col in dnam.columns
    )


def test_load_dnam_with_matrix_file():
    data_source_spec = {
        "id": "TestMatrixFile",
        "path": get_test_data_file("geo_dnam_test_file"),
        "parser": {
            "type": "geo-matrix",
            "metadata": {
                "age": {"key": "age", "parse": "numeric"},
                "sex": {"key": "gender", "parse": "sex"},
                "cancer": {"key": "cancer type (ICD-10)", "parse": "string"},
            },
            "matrix-file": get_test_data_file("test_supplementary_matrix.txt"),
            "matrix-file-seperator": "space",
            "matrix-file-key-tag": "!Sample_data_key",
            "matrix-file-format": "pvalue",
        },
    }
    source = DataSource(data_source_spec)

    df = source.load()
    dnam = df.dnam
    metadata = df.metadata

    assert dnam.shape == (37, 5)
    assert metadata.shape == (5, 3)
    assert "cancer" in metadata.columns.to_list()
    assert np.issubdtype(metadata["age"], np.number)
    assert np.issubdtype(metadata["sex"], np.number)
    # With new standardization: 0=female, 1=male, NaN=unknown
    # Check that all sex values are valid (0, 1, or NaN)
    assert metadata["sex"].isin([0, 1]).all() or metadata["sex"].isna().any()
    assert all(
        np.issubdtype(dnam[col].dtype, np.number) for col in dnam.columns
    )
    assert dnam.isna().sum().sum() == 8
    assert all(col in metadata.index for col in dnam.columns)


def test_load_sources_append():
    # Initialize DataLibrary
    library = DataLibrary(
        library_file=get_test_data_file("library_files/library.yaml")
    )

    # Check if sources were loaded
    assert len(library.sources) == 2


def test_get_source_by_id():
    # Initialize DataLibrary
    library = DataLibrary(
        library_file=get_test_data_file("library_files/library.yaml")
    )

    # Get source by ID
    source = library.get("GSE40279")
    assert source.id == "GSE40279"
    assert (
        source.title
        == "Genome-wide Methylation Profiles Reveal Quantitative Views of Human Aging Rates"
    )


def test_lookup_sources_by_format():
    # Initialize DataLibrary
    library = DataLibrary(
        library_file=get_test_data_file("library_files/library.yaml")
    )

    matches = library.lookup_sources(organism="human", format="Illumina27k")
    assert len(matches) == 1
    assert matches[0].id == "GSE19711"


def test_lookup_sources_by_organism():
    # Initialize DataLibrary
    library = DataLibrary(
        library_file=get_test_data_file("library_files/library.yaml")
    )

    matches = library.lookup_sources(organism="human")
    assert len(matches) == 2


def test_load_datasource_with_empty_tags(capsys):
    """Test loading DataSource with empty tags list"""
    source_def = {
        "id": "TestData",
        "path": get_test_data_file("geo_dnam_test_file"),
        "parser": {
            "type": "geo-matrix",
            "metadata": {
                "age": {"key": "age", "parse": "numeric"},
                "sex": {"key": "gender", "parse": "sex"},
                "cancer": {"key": "cancer type (ICD-10)", "parse": "string"},
            },
        },
        "tags": [],
    }
    source = DataSource(source_def)
    df = source.load()
    captured = capsys.readouterr()
    assert captured.out == ""


def test_load_datasource_with_work_needed_tag(capsys):
    """Test loading DataSource with work_needed tag shows warning"""
    source_def = {
        "id": "TestData",
        "path": get_test_data_file("geo_dnam_test_file"),
        "parser": {
            "type": "geo-matrix",
            "metadata": {
                "age": {"key": "age", "parse": "numeric"},
                "sex": {"key": "gender", "parse": "sex"},
                "cancer": {"key": "cancer type (ICD-10)", "parse": "string"},
            },
        },
        "tags": ["work_needed"],
    }
    source = DataSource(source_def)
    df = source.load()
    captured = capsys.readouterr()
    expected_warning = "\nWARNING: Dataset TestData is marked as 'work_needed'.\nThis indicates the dataset may have one or more issues:\n- DNA methylation data may not be populated\n- Sex information is missing or not standardized\n- Age values are not numeric or not standardized\nPlease verify and standardize these fields before using in production.\n\n"
    assert captured.out == expected_warning


def test_load_datasource_with_curated_tag(capsys):
    """Test loading DataSource with curated tag"""
    source_def = {
        "id": "TestData",
        "path": get_test_data_file("geo_dnam_test_file"),
        "parser": {
            "type": "geo-matrix",
            "metadata": {
                "age": {"key": "age", "parse": "numeric"},
                "sex": {"key": "gender", "parse": "sex"},
                "cancer": {"key": "cancer type (ICD-10)", "parse": "string"},
            },
        },
        "tags": ["curated"],
    }
    source = DataSource(source_def)
    df = source.load()
    captured = capsys.readouterr()
    assert captured.out == ""


def test_datasource_with_unknown_corrections():
    """Test that unknown corrections raise an error"""
    source_def = {
        "id": "TestData",
        "path": get_test_data_file("geo_dnam_test_file"),
        "parser": {
            "type": "geo-matrix",
            "metadata": {
                "age": {"key": "age", "parse": "numeric"},
                "sex": {"key": "gender", "parse": "sex"},
                "cancer": {"key": "cancer type (ICD-10)", "parse": "string"},
            },
        },
        "corrections": "nonexistent_correction",
    }
    source = DataSource(source_def)
    with pytest.raises(ValueError) as e:
        source.load()
    assert "Unknown correction" in str(e.value)


def test_metadata_key_reads_ragged_characteristics(tmp_path):
    # GSM2 has an extra characteristic, which shifts its later rows down one.
    matrix = tmp_path / "ragged_series_matrix.txt"
    matrix.write_text(
        '!Series_title\t"ragged"\n'
        '!Sample_geo_accession\t"GSM1"\t"GSM2"\n'
        '!Sample_characteristics_ch1\t"gender: F"\t"replicate: 2"\n'
        '!Sample_characteristics_ch1\t"age: 40"\t"gender: M"\n'
        '!Sample_characteristics_ch1\t"tissue: blood"\t"age (yrs): 55"\n'
        '!Sample_characteristics_ch1\t""\t"tissue: saliva"\n'
        "!series_matrix_table_begin\n"
        '"ID_REF"\t"GSM1"\t"GSM2"\n'
        "cg1\t0.1\t0.2\n"
        "!series_matrix_table_end\n"
    )
    source = DataSource(
        {
            "id": "Ragged",
            "path": str(matrix),
            "parser": {
                "type": "geo-matrix",
                "metadata": {
                    "sex": {"key": "gender", "parse": "sex"},
                    "age": {"key": ["age", "age (yrs)"], "parse": "numeric"},
                    "tissue": {"key": "tissue", "parse": "string"},
                },
            },
        }
    )
    meta = source.load().metadata
    assert meta.loc["GSM1"].to_dict() == {
        "sex": 0,
        "age": 40.0,
        "tissue": "blood",
    }
    assert meta.loc["GSM2"].to_dict() == {
        "sex": 1,
        "age": 55.0,
        "tissue": "saliva",
    }


def _load_geo_file(path, metadata=None, **parser):
    parser = {"type": "geo-matrix", "metadata": metadata or {}, **parser}
    source = DataSource({"id": "Geo", "path": str(path), "parser": parser})
    return source.load()


def test_geo_file_with_moved_lines_loads_the_same(tmp_path):
    # GEO adds lines when it updates a file, so line numbers can't be trusted
    path = get_test_data_file("geo_dnam_test_file")
    with open(path) as f:
        lines = f.readlines()
    moved = tmp_path / "moved_series_matrix.txt"
    moved.write_text("".join(lines[:5] + ["!Series_new\tline\n"] + lines[5:]))
    fields = {"age": {"key": "Age", "parse": "numeric"}}

    expected, actual = (_load_geo_file(p, fields) for p in (path, moved))

    assert expected.metadata["age"].tolist() == [32, 24, 65, 25, 32]
    pd.testing.assert_frame_equal(actual.metadata, expected.metadata)
    pd.testing.assert_frame_equal(actual.dnam, expected.dnam)


@pytest.mark.parametrize(
    "field, message",
    [
        ({"key": "smoker"}, "has no 'smoker'"),
        ({"key": "age"}, "more than one 'age'"),
        ({"row": 47}, "needs a key"),
    ],
)
def test_geo_field_that_is_not_clear_gives_error(field, message):
    header = GeoSeriesMatrix(
        [
            "!Sample_geo_accession\tGSM1\tGSM2",
            "!Sample_characteristics_ch1\tage: 40\tage: 50",
            "!Sample_characteristics_ch1\tage: 99\ttissue: blood",
        ]
    )
    with pytest.raises(ValueError, match=message):
        header.values(field)


def test_old_or_wrong_geo_input_gives_error():
    with pytest.raises(ValueError, match="use matrix-file-key-tag"):
        _load_geo_file("unused", **{"matrix-file-key-line": 53})
    with pytest.raises(ValueError, match="not a GEO series matrix"):
        GeoSeriesMatrix(["<html>", "Service unavailable"])


def test_matrix_file_columns_must_match_the_samples():
    header = GeoSeriesMatrix(
        ["!Sample_geo_accession\tGSM1\tGSM2", "!Sample_title\ta\tb"]
    )
    data = pd.DataFrame([[1, 2, 3]], columns=["b", "other", "a"])

    renamed = rename_to_sample_ids(data, header, "!Sample_title")
    assert renamed.to_dict("records") == [{"GSM2": 1, "GSM1": 3}]

    with pytest.raises(ValueError, match="No column"):
        rename_to_sample_ids(data[["other"]], header, "!Sample_title")
    with pytest.raises(ValueError, match="3 different column names"):
        rename_to_sample_ids(data, header)
    header.tags["!Sample_title"] = ["a", "a"]
    with pytest.raises(ValueError, match="1 different column names"):
        rename_to_sample_ids(data, header, "!Sample_title")
