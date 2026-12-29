import pandas as pd
import numpy as np


def phenotypic_age(df):
    """Calculate phenotypic age from blood biomarkers.

    Based on Levine et al. (2018), Aging 10(4):573-591,
    https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5940111/. The weights are in
    Table S1, gamma and the final step in Supplement 1. The weight of
    alkaline phosphatase is the unrounded 0.00188 from the correction to
    Liu et al. (2018), PLoS Med 16(2):e1002760.

    Units: age in years, albumin in g/L, creatinine in umol/L, glucose in
    mmol/L, C-reactive protein in mg/dL, lymphocytes and red blood cell
    distribution width in %, mean cell volume in fL, alkaline phosphatase in
    U/L and white blood cells in 1000 cells/uL. Rows with a missing value, or
    without C-reactive protein, give NaN.
    """
    coefficients = {
        "age": 0.0804,
        "albumin": -0.0336,
        "creatinine": 0.0095,
        "glucose": 0.1953,
        "c_reactive_protein": 0.0954,
        "lymphocyte_percent": -0.012,
        "mean_cell_volume": 0.0268,
        "red_blood_cell_distribution_width": 0.3306,
        "alkaline_phosphate": 0.00188,
        "white_blood_cell_count": 0.0554,
    }
    gamma = 0.0076927

    values = df[list(coefficients)].copy()
    crp = values["c_reactive_protein"]
    values["c_reactive_protein"] = np.log(crp.where(crp > 0))
    xb = (values * pd.Series(coefficients)).sum(axis=1, skipna=False) - 19.9067

    # The paper first calculates the mortality score
    # M = 1 - exp(-exp(xb) * (exp(120 * gamma) - 1) / gamma) and then
    # 141.50225 + ln(-0.00553 * ln(1 - M)) / 0.090165. This is the same
    # without M, which rounds to 1 for people at high risk.
    log_hazard = np.log(0.00553 * np.expm1(120 * gamma) / gamma) + xb
    return 141.50225 + log_hazard / 0.090165
