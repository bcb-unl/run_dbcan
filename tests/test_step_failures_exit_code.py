"""Failed pipeline steps must make the command exit with a non-zero status.

Before, these failures were only logged and the commands exited with 0, so workflow
managers treated empty or stale outputs as a successful run.
"""
import pytest
from click.testing import CliRunner

import dbcan.constants.process_dbcan_sub_constants as PS
import dbcan.constants.process_utils_constants as PU
from dbcan.annotation import pyhmmer_search
from dbcan.configs.base_config import OverviewGeneratorConfig
from dbcan.configs.pyhmmer_config import DBCANSUBConfig
from dbcan.IO.OverviewGenerator import OverviewGenerator
from dbcan.main import cli
from dbcan.process import process_utils
from dbcan.process.process_dbcan_sub import DBCANSUBProcessor


@pytest.fixture
def runner():
    return CliRunner()


def test_cazyme_annotation_fails_on_fasta_without_sequences(runner, tmp_path):
    fasta = tmp_path / "no_records.faa"
    fasta.write_text("this is not a FASTA record\n")
    db = tmp_path / "db"
    db.mkdir()
    result = runner.invoke(cli, [
        "CAZyme_annotation", "--mode", "protein", "--input_raw_data", str(fasta),
        "--output_dir", str(tmp_path / "out"), "--db_dir", str(db), "--methods", "hmm",
    ])
    assert result.exit_code != 0
    assert "Input processing failed" in str(result.exception)


def test_cazyme_annotation_fails_when_gene_prediction_fails(runner, tmp_path):
    # pyrodigal needs >= 20 kb to train in prok mode
    fna = tmp_path / "short.fna"
    fna.write_text(">c1\n" + "ATGAAACGCATTAGCACCACCATTACCACCACCATCACCATTACCACAGGTAACGGTGCGGGCTGA" * 10 + "\n")
    db = tmp_path / "db"
    db.mkdir()
    result = runner.invoke(cli, [
        "CAZyme_annotation", "--mode", "prok", "--input_raw_data", str(fna),
        "--output_dir", str(tmp_path / "out"), "--db_dir", str(db), "--methods", "hmm",
    ])
    assert result.exit_code != 0
    assert "Input processing failed" in str(result.exception)


def test_gff_process_requires_existing_gff_before_running_searches(runner, tmp_path):
    db = tmp_path / "db"
    db.mkdir()
    result = runner.invoke(cli, ["gff_process", "--output_dir", str(tmp_path), "--db_dir", str(db)])
    assert result.exit_code == 2  # click.UsageError
    assert "GFF file not found" in result.output


@pytest.mark.parametrize("command", ["easy_CGC", "easy_substrate"])
def test_easy_commands_require_gff_for_protein_input(runner, tmp_path, command):
    faa = tmp_path / "p.faa"
    faa.write_text(">p1\nMKV\n")
    result = runner.invoke(cli, [
        command, "--mode", "protein", "--input_raw_data", str(faa),
        "--output_dir", str(tmp_path / "out"), "--db_dir", str(tmp_path),
    ])
    assert result.exit_code == 2
    assert "--input_gff" in result.output


def test_cgc_finder_fails_without_cgc_gff(runner, tmp_path):
    result = runner.invoke(cli, ["cgc_finder", "--output_dir", str(tmp_path)])
    assert result.exit_code != 0
    assert "CGC identification failed" in str(result.exception)


def test_overview_generation_error_is_raised(tmp_path, monkeypatch):
    (tmp_path / "dbCAN_hmm_results.tsv").write_text(
        "HMM Name\tHMM Length\tTarget Name\tTarget Length\ti-Evalue\tHMM From\tHMM To\t"
        "Target From\tTarget To\tCoverage\tHMM File Name\n"
        "GH5.hmm\t300\tp1\t400\t1e-50\t1\t290\t10\t300\t0.96\tdbCAN\n"
    )
    gen = OverviewGenerator(OverviewGeneratorConfig(output_dir=str(tmp_path)))

    def boom(*a, **k):
        raise ValueError("boom")

    monkeypatch.setattr(gen, "aggregate_data", boom)
    with pytest.raises(ValueError, match="boom"):
        gen.run()


# ---------------------------------------------------------------------------
# Errors after the HMM search must not look like "no hits"
# ---------------------------------------------------------------------------
_HIT = ["GH5.hmm", 300, "p1", 400, 1e-50, 1, 290, 10, 300, 0.96, "dbCAN"]


def _raw_hits(tmp_path, rows=(_HIT,)):
    raw = tmp_path / "dbCAN_hmm_results.tsv.raw.tsv"
    raw.write_text("".join("\t".join(map(str, row)) + "\n" for row in rows))
    return raw


def _out_of_memory(*args, **kwargs):
    raise MemoryError()  # no message, like most real ones


def test_overlap_failure_is_raised_and_keeps_the_raw_hits(tmp_path, monkeypatch):
    raw, out = _raw_hits(tmp_path), tmp_path / "dbCAN_hmm_results.tsv"
    out.write_text("result of an earlier run\n")
    monkeypatch.setattr(process_utils, "filter_overlaps", _out_of_memory)
    with pytest.raises(RuntimeError, match="MemoryError"):
        process_utils.process_results(None, out, temp_hits_file=raw)
    assert raw.read_text().startswith("GH5.hmm")
    assert out.read_text().splitlines() == ["\t".join(PU.HMMER_COLUMN_NAMES)]


def test_first_error_is_reported_when_the_empty_table_cannot_be_written(tmp_path, monkeypatch):
    def disk_full(*args, **kwargs):
        raise OSError("No space left on device")

    raw = _raw_hits(tmp_path)
    monkeypatch.setattr(process_utils, "filter_overlaps", _out_of_memory)
    monkeypatch.setattr(process_utils, "_write_public_results", disk_full)
    with pytest.raises(RuntimeError, match="MemoryError"):
        process_utils.process_results(None, tmp_path / "out.tsv", temp_hits_file=raw)
    assert raw.exists()


@pytest.mark.parametrize("rows", [(_HIT,), ()])
def test_raw_hits_are_removed_after_success(tmp_path, rows):
    raw, out = _raw_hits(tmp_path, rows), tmp_path / "dbCAN_hmm_results.tsv"
    process_utils.process_results(None, out, temp_hits_file=raw)
    assert not raw.exists()
    assert len(out.read_text().splitlines()) == 1 + len(rows)


def test_dbcan_sub_processing_error_is_raised(tmp_path, monkeypatch):
    raw = tmp_path / PS.DBCAN_SUB_HMM_RAW_FILE
    process_utils.process_results([["GH5_e1.hmm|GH5:3"] + _HIT[1:]], raw)
    processor = DBCANSUBProcessor(DBCANSUBConfig(db_dir=str(tmp_path), output_dir=str(tmp_path)))
    monkeypatch.setattr(processor, "get_substrates", _out_of_memory)
    with pytest.raises(RuntimeError, match="MemoryError"):
        processor.process_dbcan_sub()
    assert len(raw.read_text().splitlines()) == 2
    assert len((tmp_path / PS.DBCAN_SUB_HMM_RESULT_FILE).read_text().splitlines()) == 1


@pytest.mark.parametrize("method, processor", [
    ("hmm", "PyHMMERDBCANProcessor"),
    ("dbCANsub", "PyHMMERDBCANSUBProcessor"),
])
def test_cazyme_annotation_fails_when_overlap_filtering_fails(runner, tmp_path, monkeypatch, method, processor):
    """The search itself is replaced by its raw hits; everything after it is the real pipeline."""
    def search(self):
        raw = _raw_hits(tmp_path)
        pyhmmer_search.process_results(None, str(self.output_file), temp_hits_file=raw)

    monkeypatch.setattr(getattr(pyhmmer_search, processor), "hmmsearch", search)
    monkeypatch.setattr(process_utils, "filter_overlaps", _out_of_memory)
    fasta = tmp_path / "p.faa"
    fasta.write_text(">p1\n" + "MKV" * 30 + "\n")
    db = tmp_path / "db"
    db.mkdir()
    result = runner.invoke(cli, [
        "CAZyme_annotation", "--mode", "protein", "--input_raw_data", str(fasta),
        "--output_dir", str(tmp_path / "out"), "--db_dir", str(db), "--methods", method,
    ])
    assert result.exit_code != 0
    assert "MemoryError" in str(result.exception)
    assert "dbCAN_hmm_results.tsv.raw.tsv" in str(result.exception)  # where the hits are
    assert (tmp_path / "dbCAN_hmm_results.tsv.raw.tsv").exists()
