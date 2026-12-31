from unittest.mock import patch

import pandas as pd
import pytest

from biolearn.data_library import DataLibrary, DataSource, GeoData


def test_search_returns_df():
    library = DataLibrary()
    df = library.search(sex="female")
    # DataFrame exists & includes key column
    assert df is not None and not df.empty
    assert "series_id" in df.columns
    assert {"has_sex_parser", "has_age_parser"} <= set(df.columns)


def test_search_by_sex_finds_nhanes_and_framingham():
    found = set(DataLibrary().search(sex="female")["series_id"])
    assert {"NHANES_2010", "NHANES_2012", "FHS"} <= found


def test_search_rejects_invalid_sex():
    with pytest.raises(ValueError, match="Invalid sex filter"):
        DataLibrary().search(sex="banana")


def test_age_filters_require_resolve():
    library = DataLibrary()
    with pytest.raises(ValueError, match="resolve=True"):
        library.search(min_age=70)
    with pytest.raises(ValueError, match="resolve=True"):
        library.search(max_age=50)


def test_resolved_search_filters_by_actual_sex_and_age():
    """With resolve=True, sex and age filters match sample-level metadata."""
    metadata_by_id = {
        "NHANES_2010": pd.DataFrame(
            {"sex": [0, 0, 1, 1], "age": [30.0, 75.0, 60.0, 80.0]},
            index=["S1", "S2", "S3", "S4"],
        ),
        "NHANES_2012": pd.DataFrame(
            {"sex": [0, 1], "age": [25.0, 50.0]}, index=["S5", "S6"]
        ),
        "FHS": pd.DataFrame(
            {"sex": [0, 0], "age": [70.0, 72.0]}, index=["S7", "S8"]
        ),
    }

    def fake_load(self):
        meta = metadata_by_id.get(
            self.id,
            pd.DataFrame({"sex": [1], "age": [40.0]}, index=["other"]),
        )
        return GeoData(metadata=meta)

    library = DataLibrary()
    with patch.object(DataSource, "load", fake_load):
        female_elderly = library.search(resolve=True, sex="female", min_age=70)
        assert set(female_elderly["series_id"]) == {"NHANES_2010", "FHS"}
        counts = female_elderly.set_index("series_id")["n_samples_matching"]
        assert counts["NHANES_2010"] == 1
        assert counts["FHS"] == 2

        young = library.search(resolve=True, max_age=30)
        assert set(young["series_id"]) == {"NHANES_2010", "NHANES_2012"}

        male = library.search(resolve=True, sex="male")
        assert "NHANES_2010" in set(male["series_id"])
        assert "NHANES_2012" in set(male["series_id"])
        assert "FHS" not in set(male["series_id"])


def test_resolved_search_skips_unloadable_sources(tmp_path, caplog):
    """A single failing dataset should warn and be skipped, not hide the rest."""
    library_file = tmp_path / "library.yaml"
    library_file.write_text(
        "items:\n"
        "  - id: GOOD\n"
        "    title: Good\n"
        "    path: https://example.org/good\n"
        "    format: clinical\n"
        "    samples: 2\n"
        "    parser: {type: nhanes, year: 2010, metadata: {age: {}, sex: {}}}\n"
        "  - id: BROKEN\n"
        "    title: Broken\n"
        "    path: https://example.org/broken\n"
        "    format: clinical\n"
        "    samples: 2\n"
        "    parser: {type: nhanes, year: 2012, metadata: {age: {}, sex: {}}}\n"
    )
    library = DataLibrary(library_file=str(library_file))
    metadata = pd.DataFrame(
        {"sex": [0, 0, 1], "age": [20.0, 80.0, 30.0]},
        index=["A", "B", "C"],
    )

    def fake_load(self):
        if self.id == "BROKEN":
            raise OSError("source unavailable")
        return GeoData(metadata=metadata)

    with patch.object(DataSource, "load", fake_load):
        with pytest.warns(UserWarning, match="Could not load metadata for 'BROKEN'"):
            result = library.search(resolve=True, sex="female", min_age=70)
    assert list(result["series_id"]) == ["GOOD"]
