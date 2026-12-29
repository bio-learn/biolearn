Metadata Standard
=================

Sex codes
---------

============ =========== ==========
Label        Numeric     Meaning
------------ ----------- ----------
female       0           biological XX / reported female
male         1           biological XY / reported male
unknown      NaN         missing / indeterminate
============ =========== ==========

Age
---

* ``age`` is stored as **float, years** (e.g. ``42.7``).

Python example
--------------

Every dataset loaded from the data library uses these codes, so you can filter
samples with ordinary pandas:

.. code-block:: python

   from biolearn.data_library import DataLibrary

   data = DataLibrary().get("GSE41169").load()
   meta = data.metadata

   # Men aged 50 or older
   older_men = meta[(meta["sex"] == 1) & (meta["age"] >= 50)]
   print(f"{len(older_men)} of {len(meta)} samples are men aged 50+")
