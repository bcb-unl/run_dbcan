"""A database file that is not an HMMER3 profile file gives a message naming the file and the cause."""
from pathlib import Path
from types import SimpleNamespace

import pytest

from dbcan.annotation.pyhmmer_search import PyHMMERProcessor
from dbcan.utils.hmm_file_check import hmm_header_problem


@pytest.mark.parametrize(
    "content, expected",
    [
        (b"", "empty"),
        (b'<?xml version="1.0"?>\n<Error><Code>NoSuchKey</Code></Error>\n', "HTML/XML page"),
        (b"<html><body>Not Found</body></html>\n", "HTML/XML page"),
        (b"\x1f\x8b\x08\x00rest", "gzip-compressed"),
        (b"version https://git-lfs.github.com/spec/v1\n", "Git LFS pointer"),
        (b"NAME AA1\nLENG 10\n", "does not start with an HMMER3 header"),
    ],
)
def test_hmm_header_problem_names_the_cause(tmp_path, content, expected):
    path = tmp_path / "dbCAN-sub.hmm"
    path.write_bytes(content)
    assert expected in hmm_header_problem(path)


def test_hmm_header_problem_accepts_hmmer3(tmp_path):
    path = tmp_path / "x.hmm"
    path.write_bytes(b"HMMER3/f [3.3.2 | Nov 2020]\nNAME x\n")
    assert hmm_header_problem(path) is None


def _processor_for(hmm_file: Path) -> PyHMMERProcessor:
    proc = PyHMMERProcessor.__new__(PyHMMERProcessor)
    proc.config = SimpleNamespace(db_dir=str(hmm_file.parent), hmm_file=hmm_file.name)
    proc._hmm_profile_count = None
    return proc


def test_count_profiles_reports_error_page_instead_of_bare_hmmer_error(tmp_path):
    hmm = tmp_path / "dbCAN-sub.hmm"
    hmm.write_bytes(b'<?xml version="1.0" encoding="UTF-8"?>\n<Error><Code>NoSuchKey</Code></Error>\n')
    with pytest.raises(ValueError) as exc_info:
        _processor_for(hmm)._count_hmm_profiles()
    msg = str(exc_info.value)
    assert str(hmm) in msg and "HTML/XML page" in msg and "run_dbcan database" in msg
    assert "NoSuchKey" in msg


def test_count_profiles_reports_truncated_file(tmp_path):
    hmm = tmp_path / "dbCAN.hmm"
    # first 200 bytes of dbCAN-sub.hmm: a download cut off inside the first profile
    hmm.write_bytes(
        b"HMMER3/f [3.3.2 | Nov 2020]\nNAME AA1_e0.hmm|AA1:2024\nLENG  476\nALPH  amino\nRF    no\nMM    no\n"
        b"CONS  yes\nCS    no\nMAP   yes\nDATE  Thu Oct 16 12:18:16 2025\nNSEQ  7\nEFFN  0.495605\n"
        b"CKSUM 2258841093\nSTATS L"
    )
    with pytest.raises(ValueError, match="may be truncated"):
        _processor_for(hmm)._count_hmm_profiles()
