import hashlib
import runpy
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from biolearn.data_library import DataSource


def test_generated_csv_uses_lf(tmp_path, monkeypatch):
    dnam = pd.DataFrame({"sample1": [0.25, 0.75]})
    metadata = pd.DataFrame({"age": [50]})

    monkeypatch.setattr(
        DataSource,
        "load",
        lambda self: SimpleNamespace(
            dnam=dnam,
            metadata=metadata,
        ),
    )

    expected_bytes = dnam.to_csv(
        lineterminator="\n"
    ).encode("utf-8")

    expected_hash = hashlib.sha256(
        expected_bytes
    ).hexdigest()

    generator = Path(__file__).with_name("generate.py")

    source = generator.read_text(encoding="utf-8")

    source = source.replace(
        "3ee979ae6d2f1572f72f02e951073af0910b5b1576d46177cbfb76932fda6693",
        expected_hash,
    )

    temporary_generator = tmp_path / "generate.py"
    temporary_generator.write_text(source, encoding="utf-8")

    runpy.run_path(str(temporary_generator))

    output = (
        tmp_path
        / "data"
        / "testset"
        / "testset_methylation_part0.csv"
    )

    assert output.read_bytes() == expected_bytes
    assert b"\r\n" not in output.read_bytes()