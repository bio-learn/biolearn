from biolearn.util import is_url


def test_windows_path():
    assert not is_url("C:/data/file.csv")


def test_windows_backslash_path():
    assert not is_url(r"C:\data\file.csv")


def test_windows_other_drive():
    assert not is_url("D:/research/data.csv")


def test_relative_path():
    assert not is_url("data/file.csv")


def test_linux_path():
    assert not is_url("/home/user/data.csv")


def test_https_url():
    assert is_url("https://example.com/data.csv")


def test_http_url():
    assert is_url("http://example.com/data.csv")


def test_ftp_url():
    assert is_url("ftp://example.com/data.csv")


def test_windows_drive_relative_path():
    assert not is_url("C:data.csv")


def test_windows_network_path():
    assert not is_url(r"\\server\shared\data.csv")


def test_empty_string():
    assert not is_url("")
