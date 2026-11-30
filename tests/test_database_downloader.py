from pathlib import Path

import pytest

from dbcan.configs.database_config import DBDownloaderConfig
from dbcan.utils.database import DBDownloader, DatabaseDownloadError


class _FakeSession:
    def close(self):
        pass


def test_download_file_raises_when_any_file_fails(monkeypatch, tmp_path):
    monkeypatch.setattr(DBDownloader, "databases", property(lambda self: {"CAZy.dmnd": "https://example/db"}))
    monkeypatch.setattr(DBDownloader, "_prepare_session", lambda self: _FakeSession())

    def fail_download(self, session, url, output_path):
        raise RuntimeError("network down")

    monkeypatch.setattr(DBDownloader, "_download_single_file", fail_download)

    downloader = DBDownloader(DBDownloaderConfig(db_dir=str(tmp_path)))

    with pytest.raises(DatabaseDownloadError) as exc_info:
        downloader.download_file()

    assert "CAZy.dmnd" in exc_info.value.failures
    assert "network down" in exc_info.value.failures["CAZy.dmnd"]


def test_no_overwrite_skips_existing_file(monkeypatch, tmp_path):
    existing = tmp_path / "CAZy.dmnd"
    existing.write_text("already present")

    monkeypatch.setattr(DBDownloader, "databases", property(lambda self: {"CAZy.dmnd": "https://example/db"}))
    monkeypatch.setattr(DBDownloader, "_prepare_session", lambda self: _FakeSession())

    def unexpected_download(self, session, url, output_path):
        raise AssertionError("download should be skipped")

    monkeypatch.setattr(DBDownloader, "_download_single_file", unexpected_download)

    downloader = DBDownloader(DBDownloaderConfig(db_dir=str(tmp_path), no_overwrite=True))
    downloader.download_file()

    assert existing.read_text() == "already present"


def test_extract_tar_file_rejects_invalid_archive(tmp_path):
    tar_path = tmp_path / "dbCAN-PUL.tar.gz"
    tar_path.write_text("not a tar archive")

    downloader = DBDownloader(DBDownloaderConfig(db_dir=str(tmp_path)))

    with pytest.raises(ValueError, match="not a valid tar archive"):
        downloader._extract_tar_file(tar_path, Path(tmp_path))


class _FakeResponse:
    def __init__(self, body: bytes):
        self.status_code = 200
        self.headers = {"content-length": str(len(body))}
        self._body = body

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def iter_content(self, chunk_size):
        yield self._body


class _BodySession(_FakeSession):
    def __init__(self, body: bytes):
        self.body = body

    def get(self, url, **kwargs):
        return _FakeResponse(self.body)


def test_error_page_saved_as_hmm_is_rejected_and_good_copy_kept(tmp_path):
    good = tmp_path / "dbCAN-sub.hmm"
    good.write_bytes(b"HMMER3/f [3.3.2 | Nov 2020]\nNAME x\n//\n")
    page = b'<?xml version="1.0" encoding="UTF-8"?>\n<Error><Code>NoSuchKey</Code></Error>\n'
    downloader = DBDownloader(DBDownloaderConfig(db_dir=str(tmp_path)))

    with pytest.raises(ValueError, match="not an HMMER3 profile file.*HTML/XML page"):
        downloader._download_single_file(_BodySession(page), "https://example/dbCAN-sub.hmm", good)

    assert good.read_bytes().startswith(b"HMMER3")
    assert not (tmp_path / "dbCAN-sub.hmm.part").exists()


def test_valid_hmm_download_is_installed(tmp_path):
    target = tmp_path / "dbCAN.hmm"
    body = b"HMMER3/f [3.3.2 | Nov 2020]\nNAME x\n//\n"
    DBDownloader(DBDownloaderConfig(db_dir=str(tmp_path)))._download_single_file(_BodySession(body), "u", target)
    assert target.read_bytes() == body
