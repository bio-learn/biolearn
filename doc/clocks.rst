Clocks and Other Models
=======================
Biolearn supports a number of clock models that can be easily run from the clock gallery. IP and usage information is provided `here <model-usage.html>`_.

Running a model
---------------

Get a model from the gallery by the name in the table below, then call ``predict`` on a loaded dataset:

.. code-block:: python

   from biolearn.data_library import DataLibrary
   from biolearn.model_gallery import ModelGallery

   data = DataLibrary().get("GSE41169").load()
   gallery = ModelGallery()

   horvath = gallery.get("Horvathv1")
   horvath.predict(data)  # DataFrame with one row per sample

   blood_models = list(gallery.search(tissue="Blood"))  # model names

Most models need every one of their CpG sites. If some are missing from your data, the model fills them in using
the imputation method in its definition. To choose a different one, pass ``imputation_method``:
``"none"``, ``"averaging"`` (the mean of your own samples), ``"sesame_450k"`` or ``"dunedin"`` (reference values).

.. code-block:: python

   dunedin = gallery.get("DunedinPACE", imputation_method="dunedin")

Some models only work on one array type. For example, ``DownSyndrome`` needs CpG sites that are only on the EPIC array.

Model table
-----------

.. csv-table::
   :file: generated/model_table.csv
   :header-rows: 1

