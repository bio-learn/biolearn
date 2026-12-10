"""
Down Syndrome Epigenetic Plotting
=============================================================

This example loads a DNA Methylation data from GEO with down syndrome metadata and shows how the sameples can be distiguished with epigenetic data
"""

#############################################################################
# First load up some methylation data from GEO using the data library
# ---------------------------------------------------------------------------
from biolearn.data_library import DataLibrary
test_data = DataLibrary().get("GSE52588").load()

######################################################################################
# Now run the down syndrome model on the data to get a score
# ------------------------------------------------------------------------------------
#
# The DownSyndrome model needs CpG sites that only exist on the EPIC array,
# and GSE52588 is a 450k dataset, so predicting on it raises a missing-sites
# error. The autoscan library has no EPIC dataset with both Down syndrome
# cases and healthy controls yet (see
# https://github.com/bio-learn/biolearn/issues/249), so this example stops
# here until one is added.
