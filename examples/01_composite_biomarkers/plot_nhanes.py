"""
"Phenotypic Ages" in NHANES Data
=============================================================

This example loads blood exam data from NHANES 2010, calculates "Phenotypic Ages," and performs survival analyses by phenotypic age. 
"""

#############################################################################
# Loading NHANES 2010 data
# ---------------------------------------
from biolearn.load import load_nhanes 
year = 2010
df = load_nhanes(year)
df["years_until_death"] = df["months_until_death"] / 12

#############################################################################
# Calculate "biological age" based on PhenotypicAge
# ------------------------------------------------------
from biolearn.hematology import phenotypic_age
df["phenotypic_age"]=phenotypic_age(df)

#############################################################################
# Show relation between biological age and chronological age
# ---------------------------------------------------------------
# The line shows the phenotypic age expected at each chronological age.
import seaborn as sn

sn.regplot(
    data=df,
    x="age",
    y="phenotypic_age",
    ci=None,
    scatter_kws={"s": 2},
    line_kws={"color": "black"},
)

############################################################################################################################
# Plot survival curve for people with accelerated aging (older biological age) vs decelerated aging (younger biological age)
# --------------------------------------------------------------------------------------------------------------------------
# People are grouped by age acceleration: the difference between their
# phenotypic age and the phenotypic age expected for their chronological age.
import matplotlib.pyplot as plt
import numpy as np
from lifelines import KaplanMeierFitter

slope, intercept = np.polyfit(df["age"], df["phenotypic_age"], 1)
df["age_acceleration"] = df["phenotypic_age"] - (slope * df["age"] + intercept)
df["biologically_older"] = df["age_acceleration"] > 0
ax = plt.subplot()
groups = df["biologically_older"]
ix = groups == 0
T = df.years_until_death
E = df.is_dead
kmf = KaplanMeierFitter()
kmf.fit(
    T[ix],
    E[ix],
    label=f"Biologically younger (mean age {df.age[ix].mean():.0f})",
)
ax = kmf.plot_survival_function(ax=ax)
kmf.fit(
    T[~ix],
    E[~ix],
    label=f"Biologically older (mean age {df.age[~ix].mean():.0f})",
)
ax = kmf.plot_survival_function()
plt.ylabel("Survival")
plt.xlabel("Years");