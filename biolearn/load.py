import pandas as pd
from biolearn.util import cached_download
from pathlib import Path
import gzip

MG_PER_DL_TO_MMOL_PER_L = 0.05551


def _load_fhs_raw():
    """Load Framingham Heart Study Period 1 data in its native units.

    Loads the public frmgham2.csv, filters to Period 1 rows, and returns the
    columns biolearn uses. Glucose is left in mg/dL (the FHS source unit) so
    callers can apply the canonical conversion themselves.

    Returns
    -------
    pandas.DataFrame
        Indexed by ``id`` (RANDID) with columns: ``age``, ``sex``,
        ``glucose`` (mg/dL), ``is_dead``, ``months_until_death``.
    """
    public_link = "https://raw.githubusercontent.com/singator/bdah/master/data/frmgham2.csv"
    df = pd.read_csv(
        cached_download(public_link),
        index_col=0,
        usecols=[
            "RANDID",
            "PERIOD",
            "AGE",
            "SEX",
            "DEATH",
            "TIMEDTH",
            "GLUCOSE",
        ],
    )
    df = df[df["PERIOD"] == 1].drop("PERIOD", axis=1)
    df["TIMEDTH"] = df["TIMEDTH"] / 30.437  # days to months
    df.index.name = "id"

    df = df.rename(
        {
            "AGE": "age",
            "SEX": "sex",
            "GLUCOSE": "glucose",
            "DEATH": "is_dead",
            "TIMEDTH": "months_until_death",
        },
        axis=1,
    )
    return df


def load_fhs():
    """Loads data from the Framingham Heart Study (Period 1).

    Glucose is converted from the FHS source unit (mg/dL) to biolearn's
    canonical mmol/L.

    Returns
    -------
    pandas.DataFrame
        Each row represents an individual; columns are ``age``, ``sex`` (1
        for male, 2 for female), ``glucose`` (mmol/L), ``is_dead``,
        ``months_until_death``.
    """
    df = _load_fhs_raw()
    # standardize glucose units
    df["glucose"] = df["glucose"].apply(lambda g: g * MG_PER_DL_TO_MMOL_PER_L)
    return df


# ---------------------------------------------------------------------------
# SAS‑XPT helper that can read plain or gzipped files
# ---------------------------------------------------------------------------


def _load_sas(path, columns, name, idx="SEQN") -> pd.DataFrame:
    """Read an XPORT file (optionally gzipped) into a DataFrame and verify schema."""

    def _read(src):
        # When *src* is a file‑like object pandas needs the explicit format
        return pd.read_sas(src, format="xport", index=idx)

    path = Path(path)

    # Detect gzip via first two bytes 0x1f 0x8b
    with path.open("rb") as fh:
        magic = fh.read(2)

    if magic == b"\x1f\x8b":
        with gzip.open(path, "rb") as gz:
            df = _read(gz)
    else:
        df = _read(str(path))

    df.index = df.index.astype(int)

    if columns is not None:
        missing = [c for c in columns if c not in df.columns]
        if missing:
            raise RuntimeError(f"[{name}] missing expected cols: {missing}")
        df = df[columns]

    return df


def load_nhanes(year):
    """Loads data from the National Health and Nutrition Examination Survey

    Parameters
    ----------
    year : number
        A year number for which to load data. Not that NHANES data comes in two year groupings and the year passed in should be the later year.
        Supported inputs are 2010 and 2012

    Returns
    -------
    df: Pandas.Dataframe
        A pandas dataframe where each row represents an individual and each column represents a measurement about that individual.
        Sex keeps the NHANES codes: 1 for male and 2 for female.
    """
    cbc_sub = [
        "LBXRDW",
        "LBXWBCSI",
        "LBXLYPCT",
        "LBXMCVSI",
        "LBDLYMNO",
        "LBXRBCSI",
        "LBXHGB",
        "LBXPLTSI",
        "LBXMCHSI",
        "LBXBAPCT",
    ]
    known_nhanes_year_suffix = {2010: "F", 2012: "G"}
    if not year in known_nhanes_year_suffix:
        raise ValueError(
            f"Unknown year {year}. Can only load for known available years {known_nhanes_year_suffix.keys}"
        )
    suffix = known_nhanes_year_suffix[year]
    cycle = year - 1
    dem = _load_sas(
        cached_download(
            f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{cycle}/DataFiles/DEMO_{suffix}.xpt"
        ),
        ["RIAGENDR", "RIDAGEYR"],
        name="DEMO",
    )
    gluc = _load_sas(
        cached_download(
            f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{cycle}/DataFiles/GLU_{suffix}.xpt"
        ),
        ["LBDGLUSI"],
        name="GLU",
    )
    cbc = _load_sas(
        cached_download(
            f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{cycle}/DataFiles/CBC_{suffix}.xpt"
        ),
        cbc_sub,
        name="CBC",
    )
    hdl = _load_sas(
        cached_download(
            f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{cycle}/DataFiles/HDL_{suffix}.xpt"
        ),
        ["LBDHDDSI"],
        name="HDL",
    )
    bioc = _load_sas(
        cached_download(
            f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{cycle}/DataFiles/BIOPRO_{suffix}.xpt"
        ),
        ["LBDSALSI", "LBDSCRSI", "LBXSAPSI"],
        name="BIOPRO",
    )

    if year == 2010:  # only 2010 cycle exposes CRP here
        crp = _load_sas(
            cached_download(
                f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{cycle}/DataFiles/CRP_{suffix}.xpt"
            ),
            ["LBXCRP"],
            name="CRP",
        )

    mortality_file = cached_download(
        f"https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_{cycle}_{year}_MORT_2019_PUBLIC.dat",
    )
    mort = pd.read_fwf(
        mortality_file,
        index_col=0,
        header=None,
        widths=[14, 1, 1, 3, 1, 1, 1, 4, 8, 8, 3, 3],
    )
    mort.index = mort.index.rename("SEQN")
    dead = mort[mort[1] == 1][[2, 10]].astype(int)
    dead.columns = ["MORTSTAT", "PERMTH_EXM"]
    # clumsy hack since 2012 doesn't have the CRP data. Will remove pending refactor of loading code
    if year == 2010:
        df = pd.concat([dem, gluc, cbc, crp, bioc, hdl, dead], axis=1).dropna()
    else:
        df = pd.concat([dem, gluc, cbc, bioc, hdl, dead], axis=1).dropna()
    df.index.name = "id"
    df = df.rename(
        {
            "RIDAGEYR": "age",
            "RIAGENDR": "sex",
            "LBDGLUSI": "glucose",
            "MORTSTAT": "is_dead",
            "PERMTH_EXM": "months_until_death",
            "LBXWBCSI": "white_blood_cell_count",
            "LBXLYPCT": "lymphocyte_percent",
            "LBXRDW": "red_blood_cell_distribution_width",
            "LBXMCVSI": "mean_cell_volume",
            "LBDLYMNO": "lymphocyte_number",
            "LBXRBCSI": "red_blood_cell_count",
            "LBXHGB": "hemoglobin",
            "LBXPLTSI": "platelet_count",
            "LBXMCHSI": "mean_cell_hemoglobin",
            "LBXBAPCT": "basophil_percent",
            "LBDHDDSI": "hdl_cholesterol",
            "LBXCRP": "c_reactive_protein",
            "LBDSALSI": "albumin",
            "LBDSCRSI": "creatinine",
            "LBXSAPSI": "alkaline_phosphate",
        },
        axis=1,
    )
    df = df.rename({"LB2RDW": "LBXRDW", "LB2WBCSI": "LBXWBCSI"}, axis=1)
    return df
