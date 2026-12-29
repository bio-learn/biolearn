import gzip
import pytest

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


def _write_matrix(path, characteristics, table):
    lines = [
        '!Series_geo_accession\t"GSE1"',
        '!Sample_geo_accession\t"GSM1"\t"GSM2"',
        *(
            "\t".join(["!Sample_characteristics_ch1", *(f'"{v}"' for v in r)])
            for r in characteristics
        ),
        "!series_matrix_table_begin",
        '"ID_REF"\t"GSM1"\t"GSM2"',
        *table,
        "!series_matrix_table_end",
    ]
    with gzip.open(path, "wt") as f:
        f.write("\n".join(lines) + "\n")
    return str(path)


def _parse(tmp_path, keys, characteristics, table=('"cg1"\t0.1\t0.2',)):
    matrix_file = _write_matrix(
        tmp_path / "GSE1_series_matrix.txt.gz", characteristics, table
    )
    parser = AutoScanGeoMatrixParser(
        {"matrix_file": matrix_file, "metadata_keys_parse": keys}
    )
    return parser.parse(None)


def test_reads_metadata_and_matrix_from_series_matrix(tmp_path):
    # Labels differ in case and are on different rows for the two samples
    data = _parse(
        tmp_path,
        {"sex": "sex", "age": "numeric", "ChIP": "string"},
        [
            ["Sex: Female", "age (yrs): 10"],
            ["age: 8", "Sex: M"],
            ["chip: 69", "ChIP: 70"],
        ],
    )

    assert list(data.metadata.index) == ["GSM1", "GSM2"]
    assert list(data.metadata.columns) == ["sex", "age", "ChIP"]
    assert data.metadata["sex"].tolist() == [0, 1]
    assert data.metadata["age"].tolist() == [8, 10]
    assert data.metadata["ChIP"].tolist() == ["69", "70"]
    assert data.dnam.loc["cg1"].tolist() == [0.1, 0.2]
    assert list(data.dnam.index) == ["cg1"]


def test_unusable_label_leaves_its_column_empty(tmp_path):
    with pytest.warns(UserWarning) as caught:
        data = _parse(
            tmp_path,
            {"race": "string", "organism part": "string", "age": "numeric"},
            [
                ["organism part: Colon", "organism part: Colon"],
                ["organism part: --", "organism part: Colon"],
                ["age: 8", "age: 10"],
            ],
        )

    messages = [str(w.message) for w in caught]
    assert any("'race' empty" in m for m in messages)
    assert any("'organism part' empty" in m for m in messages)
    assert data.metadata["race"].isna().all()
    assert data.metadata["organism part"].isna().all()
    assert data.metadata["age"].tolist() == [8, 10]


def test_entry_without_metadata_keys_keeps_the_samples(tmp_path):
    data = _parse(tmp_path, {}, [["tissue: blood", "tissue: blood"]])

    assert list(data.metadata.index) == ["GSM1", "GSM2"]
    assert data.metadata.shape == (2, 0)


def test_empty_matrix_raises(tmp_path):
    with pytest.raises(NoMatrixDataError):
        _parse(tmp_path, {}, [["age: 8", "age: 10"]], table=())


def test_series_has_no_matrix_data_error():
    library = DataLibrary(
        library_file=get_data_file("geo_autoscan_library.yaml")
    )

    with pytest.raises(NoMatrixDataError):
        library.get("GSE121633").load()
