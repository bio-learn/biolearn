import yaml
from importlib import resources

def test_sex_values_are_strings():
    lib = yaml.safe_load(resources.files("biolearn.data").joinpath("library.yaml").read_text())
    items = lib.get("datasets", lib.get("items", lib))
    if isinstance(items, list):                       # array layout
        items = {e["id"]: e for e in items}
    valid = {"female", "male", "unknown"}
    for entry in items.values():
        sex = entry.get("metadata", {}).get("sex", entry.get("sex"))
        if sex is None:
            continue
        assert isinstance(sex, str) and sex.lower() in valid


def test_geo_fields_are_read_by_label():
    lib = yaml.safe_load(resources.files("biolearn.data").joinpath("library.yaml").read_text(encoding="utf-8"))
    for entry in lib["items"]:
        fields = entry["parser"].get("metadata", {})
        assert not any("row" in f for f in fields.values()), "Line numbers change when GEO updates a file. Use key"
        assert fields.get("sex", {}).get("parse", "sex") == "sex", f"{entry['id']} must use the standard sex codes"
