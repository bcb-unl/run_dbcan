"""Recognise database files that are not HMMER3 profile files and explain why.

A failed or wrong download (``wget``/``curl`` without ``--fail`` saves the server's 404 page, an S3
``NoSuchKey`` XML document or an HTML page under the requested name) gives pyhmmer's bare
``format not recognized by HMMER``. These helpers turn that into a message that names the file,
shows what it starts with and says how to get a good copy.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

HMMER_MAGIC = b"HMMER"
_PEEK_BYTES = 120


def _first_bytes(path: Path) -> bytes:
    with path.open("rb") as fh:
        return fh.read(_PEEK_BYTES)


def hmm_header_problem(path: Path) -> Optional[str]:
    """Return why ``path`` is not an HMMER3 text profile file, or ``None`` when it starts like one."""
    path = Path(path)
    if not path.exists():
        return "the file does not exist"
    size = path.stat().st_size
    if size == 0:
        return "the file is empty (0 bytes)"
    head = _first_bytes(path)
    if head.startswith(HMMER_MAGIC):
        return None
    shown = head.split(b"\n", 1)[0][:80].decode("utf-8", errors="replace")
    if head.startswith(b"\x1f\x8b"):
        kind = "it is gzip-compressed; decompress it first (gunzip)"
    elif head.lstrip().startswith(b"<"):
        kind = ("it is an HTML/XML page, typically the server's error page (e.g. S3 'NoSuchKey' or a 404 page) "
                "saved by a failed download")
    elif head.startswith(b"version https://git-lfs"):
        kind = "it is a Git LFS pointer, not the real file"
    else:
        kind = "it does not start with an HMMER3 header"
    return f"{kind}; size {size:,} bytes; first line: {shown!r}"


def bad_hmm_file_message(path: Path, problem: str) -> str:
    """User-facing message for an HMM database file that cannot be read."""
    path = Path(path)
    return (
        f"{path} is not a valid HMMER3 profile file: {problem}. "
        f"Download the database again with 'run_dbcan database --db_dir {path.parent}' "
        "(add --aws_s3 to use the S3 release); a valid file starts with 'HMMER3'. "
        "Files fetched by hand must use the server file names (the dbCAN-sub file is dbCAN_sub.hmm on the "
        f"server and is saved locally as dbCAN-sub.hmm)."
    )
