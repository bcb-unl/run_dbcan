"""A database file that is not an HMMER3 profile file gives a message naming the file and the cause."""
from pathlib import Path
from types import SimpleNamespace

import pytest

from dbcan.annotation.pyhmmer_search import PyHMMERProcessor
from dbcan.utils.hmm_file_check import hmm_header_problem, pressed_files_older_than, pressed_files_problem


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


def _write_pressed(hmm: Path, sizes=(10, 0, 10, 10)):
    for suffix, size in zip((".h3m", ".h3i", ".h3f", ".h3p"), sizes):
        Path(str(hmm) + suffix).write_bytes(b"x" * size)


def test_incomplete_hmmpress_files_are_reported_before_hmmer(tmp_path):
    # e.g. dbCAN-sub.hmm.h3i of 0 bytes left by a failed hmmpress: HMMER reads the pressed files and
    # fails with "format not recognized by HMMER" although dbCAN-sub.hmm itself is fine
    hmm = tmp_path / "dbCAN-sub.hmm"
    hmm.write_bytes(b"HMMER3/f [3.3.2 | Nov 2020]\n")
    _write_pressed(hmm)
    with pytest.raises(ValueError) as exc_info:
        _processor_for(hmm)._count_hmm_profiles()
    msg = str(exc_info.value)
    assert "incomplete set of hmmpress files" in msg and "empty: dbCAN-sub.hmm.h3i" in msg
    assert "dbCAN-sub.hmm.h3m dbCAN-sub.hmm.h3i dbCAN-sub.hmm.h3f dbCAN-sub.hmm.h3p" in msg


def test_missing_hmmpress_file_is_reported(tmp_path):
    hmm = tmp_path / "dbCAN.hmm"
    hmm.write_bytes(b"HMMER3/f\n")
    Path(str(hmm) + ".h3m").write_bytes(b"x")
    assert "missing: dbCAN.hmm.h3i, dbCAN.hmm.h3f, dbCAN.hmm.h3p" in pressed_files_problem(hmm)


def test_no_or_complete_hmmpress_files_are_fine(tmp_path):
    hmm = tmp_path / "dbCAN.hmm"
    hmm.write_bytes(b"HMMER3/f\n")
    assert pressed_files_problem(hmm) is None
    _write_pressed(hmm, sizes=(1, 1, 1, 1))
    assert pressed_files_problem(hmm) is None


def test_pressed_files_older_than_text_are_detected(tmp_path):
    import os

    hmm = tmp_path / "dbCAN.hmm"
    hmm.write_bytes(b"HMMER3/f\n")
    _write_pressed(hmm, sizes=(1, 1, 1, 1))
    assert not pressed_files_older_than(hmm)
    os.utime(hmm, (hmm.stat().st_atime, hmm.stat().st_mtime + 100))  # the text file replaced later (new version)
    assert pressed_files_older_than(hmm)
