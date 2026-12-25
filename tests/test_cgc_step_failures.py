"""Errors in the CGC and substrate steps must not look like "no CGC" or "no homologous PUL".

Before, a signature table that could not be read, a failed DIAMOND search against dbCAN-PUL or a
missing input was logged, an empty (or incomplete) table was written and the command exited with 0.
Runs that really have no hits or no CGCs must still succeed.
"""
import os
import stat
from types import SimpleNamespace

import pandas as pd
import pytest
from click.testing import CliRunner

import dbcan.constants.base_constants as B
import dbcan.constants.process_utils_constants as PU
from dbcan import core
from dbcan.annotation.cgc_substrate_prediction import cgc_substrate_prediction
from dbcan.configs.base_config import GFFConfig
from dbcan.configs.cgc_substrate_config import CGCSubstrateConfig
from dbcan.configs.cgcfinder_config import CGCFinderConfig
from dbcan.IO import gff as gff_module
from dbcan.IO.gff import get_gff_processor
from dbcan.main import cli
from dbcan.process import process_utils
from dbcan.process.process_utils import process_cgc_null_pfam_annotation, process_cgc_sig_results

OVERVIEW_HEADER = "Gene ID\tEC#\tdbCAN_hmm\tdbCAN_sub\tDIAMOND\t#ofTools\tRecommend Results\n"
CAZYME_ROW = "g1\t-\tGH5(1-200)\t-\tGH5\t2\tGH5\n"
GFF = "".join(f"c1\tp\tCDS\t{i * 1000 + 1}\t{i * 1000 + 600}\t.\t+\t0\tID=g{i};\n" for i in range(1, 4))
CGC_HEADER = "CGC#\tGene Type\tContig ID\tProtein ID\tGene Start\tGene Stop\tGene Strand\tGene Annotation\n"
CGC_ROWS = ("CGC1\tCAZyme\tc1\tg1\t1001\t1600\t+\tCAZyme|GH5\n"
            "CGC1\tTC\tc1\tg2\t2001\t2600\t+\tTC|1.A.1.1.1\n")
NO_HITS = pd.DataFrame(columns=PU.HMMER_COLUMN_NAMES)
SEARCHES = ["run_dbCAN_tcdb_diamond", "run_dbCAN_diamond_tf", "run_dbCAN_hmmer_tf", "run_dbCAN_hmmer_stp",
            "run_dbCAN_sulfatlas_diamond", "run_dbCAN_peptidase_diamond"]


# --------------------------------------------------------------------------- gff_process
@pytest.fixture
def gff_step(tmp_path, monkeypatch):
    """Output folder after CAZyme_annotation; the signature searches are replaced by their tables."""
    for name in SEARCHES:
        monkeypatch.setattr(core, name, lambda config: None)
    (tmp_path / "uniInput.faa").write_text("".join(f">g{i}\nMKV\n" for i in range(1, 4)))
    (tmp_path / "in.gff").write_text(GFF)
    (tmp_path / B.OVERVIEW_FILE).write_text(OVERVIEW_HEADER + CAZYME_ROW)
    for name in (B.TCDB_DIAMOND_OUTPUT, B.TF_DIAMOND_OUTPUT, B.SULFATLAS_DIAMOND_OUTPUT,
                 B.PEPTIDASE_DIAMOND_OUTPUT, B.STP_HMM_RESULT_FILE):
        columns = PU.HMMER_COLUMN_NAMES if name == B.STP_HMM_RESULT_FILE else PU.CGC_SIG_RESULT_COLUMN
        pd.DataFrame(columns=columns).to_csv(tmp_path / name, sep="\t", index=False)

    (tmp_path / "db").write_text("")

    def run(input_gff="in.gff", prokaryotic=True, fungi=False, threads=1, **gff_options):
        cfg = SimpleNamespace(output_dir=str(tmp_path), db_dir=str(tmp_path), hmm_file="db", prokaryotic=prokaryotic,
                              fungi=fungi, threads=threads)
        core.run_dbCAN_CGCFinder_preprocess(cfg, cfg, cfg, cfg, cfg, cfg, GFFConfig(
            output_dir=str(tmp_path), input_gff=str(tmp_path / input_gff), gff_type="prodigal",
            **gff_options))
    return SimpleNamespace(dir=tmp_path, run=run)


def _old_results(folder):
    (folder / B.GFF_CGC_SIG_FILE).write_text("old\n")
    (folder / B.CGC_GFF_FILE).write_text("old\n")


def test_gff_process_without_signature_hits_succeeds(gff_step):
    gff_step.run()
    lines = (gff_step.dir / B.CGC_GFF_FILE).read_text().splitlines()
    assert [l.rsplit("=", 1)[1] for l in lines] == ["CAZyme|GH5", "null", "null"]


def test_gff_process_without_cazymes_succeeds(gff_step):
    (gff_step.dir / B.OVERVIEW_FILE).write_text(OVERVIEW_HEADER)
    gff_step.run()
    assert (gff_step.dir / B.CGC_GFF_FILE).read_text().count("CGC_annotation=null") == 3


@pytest.mark.parametrize("name,content", [
    (B.STP_HMM_RESULT_FILE, 'HMM Name\tx\n"unclosed\t1\n'),
    (B.TCDB_DIAMOND_OUTPUT, "a\tb\n1\t2\n"),
])
def test_unreadable_signature_table_fails_and_leaves_no_old_result(gff_step, name, content):
    _old_results(gff_step.dir)
    (gff_step.dir / name).write_text(content)
    with pytest.raises(RuntimeError, match=name.replace(".", r"\.")):
        gff_step.run()
    assert not (gff_step.dir / B.GFF_CGC_SIG_FILE).exists()
    assert not (gff_step.dir / B.CGC_GFF_FILE).exists()


def test_failed_search_leaves_no_old_result(gff_step, monkeypatch):
    _old_results(gff_step.dir)

    def fail(config):
        raise RuntimeError("search failed")
    monkeypatch.setattr(core, "run_dbCAN_hmmer_stp", fail)
    with pytest.raises(RuntimeError, match="search failed"):
        gff_step.run()
    assert not (gff_step.dir / B.GFF_CGC_SIG_FILE).exists()
    assert not (gff_step.dir / B.CGC_GFF_FILE).exists()


def test_error_while_writing_signature_table_fails(tmp_path, monkeypatch):
    def full(*args, **kwargs):
        raise OSError(28, "No space left on device")
    monkeypatch.setattr(pd.DataFrame, "to_csv", full)
    cfg = SimpleNamespace(output_dir=str(tmp_path))
    with pytest.raises(RuntimeError, match="No space left"):
        process_cgc_sig_results(cfg, None, None, cfg, cfg, cfg)


def test_missing_overview_fails_before_the_searches(gff_step, monkeypatch):
    (gff_step.dir / B.OVERVIEW_FILE).unlink()
    monkeypatch.setattr(core, "run_dbCAN_tcdb_diamond", lambda config: pytest.fail("search started"))
    with pytest.raises(core.DbcanStepError, match="run CAZyme_annotation first"):
        gff_step.run()


@pytest.mark.parametrize("table", [B.OVERVIEW_FILE, B.GFF_CGC_SIG_FILE])
def test_annotation_table_that_cannot_be_read_fails_gff_processing(gff_step, monkeypatch, table):
    """No genes without annotation (= no CGC) in cgc.gff when a table cannot be read."""
    real = gff_module.read_tsv

    def read(path, *args, **kwargs):
        if os.path.basename(str(path)) == table:
            raise MemoryError()
        return real(path, *args, **kwargs)
    monkeypatch.setattr(gff_module, "read_tsv", read)
    with pytest.raises(core.DbcanStepError, match="cgc.gff was not written"):
        gff_step.run()
    assert not (gff_step.dir / B.CGC_GFF_FILE).exists()


def test_error_while_writing_genes_fails_and_removes_partial_gff(gff_step, monkeypatch):
    real = gff_module.GFFProcessor.write_gff

    class Full:
        def __init__(self, fh):
            self.fh = fh

        def write(self, line):
            if "protein_id=g2" in line:
                raise OSError(28, "No space left on device")
            self.fh.write(line)
    monkeypatch.setattr(gff_module.GFFProcessor, "write_gff",
                        lambda self, rec, feat, pid, ann, out: real(self, rec, feat, pid, ann, Full(out)))
    with pytest.raises(core.DbcanStepError):
        gff_step.run()
    assert not (gff_step.dir / B.CGC_GFF_FILE).exists()


def test_input_gff_that_is_the_output_file_is_refused_and_kept(gff_step):
    path = gff_step.dir / B.CGC_GFF_FILE
    path.write_text(GFF)
    with pytest.raises(core.DbcanStepError, match="is the file gff_process writes"):
        gff_step.run(B.CGC_GFF_FILE)
    assert path.read_text() == GFF


@pytest.mark.parametrize("problem", ["database", "gff", "threads"])
def test_step_that_cannot_start_keeps_old_results(gff_step, problem):
    _old_results(gff_step.dir)
    options = {}
    if problem == "database":
        (gff_step.dir / "db").unlink()
    elif problem == "threads":
        options["threads"] = -3
    else:
        (gff_step.dir / "in.gff").write_text(GFF.replace("ID=g", "ID=other"))
    with pytest.raises(core.DbcanStepError):
        gff_step.run(**options)
    assert (gff_step.dir / B.GFF_CGC_SIG_FILE).read_text() == "old\n"
    assert (gff_step.dir / B.CGC_GFF_FILE).read_text() == "old\n"


@pytest.mark.parametrize("prokaryotic,fungi,n_tf", [(True, False, 1), (False, True, 1), (True, True, 2)])
def test_gff_process_runs_every_search_and_uses_the_tf_tables(gff_step, monkeypatch, prokaryotic, fungi, n_tf):
    started = []
    for name in SEARCHES:
        monkeypatch.setattr(core, name, lambda config, name=name: started.append(name))
    hit = dict(zip(PU.CGC_SIG_RESULT_COLUMN, ["TF_x", 90, "g2", 90, 1e-50, 1, 90, 1, 90, 0.9, "TF"]))
    pd.DataFrame([hit]).to_csv(gff_step.dir / B.TF_DIAMOND_OUTPUT, sep="\t", index=False)
    row = dict(zip(PU.HMMER_COLUMN_NAMES, ["TF_y", 90, "g3", 90, 1e-50, 1, 90, 1, 90, 0.9, "TF"]))
    pd.DataFrame([row]).to_csv(gff_step.dir / B.TF_HMM_RESULT_FILE, sep="\t", index=False)
    gff_step.run(prokaryotic=prokaryotic, fungi=fungi)
    skipped = set()
    if not prokaryotic:
        skipped.add("run_dbCAN_diamond_tf")
    if not fungi:
        skipped.add("run_dbCAN_hmmer_tf")
    assert sorted(started) == sorted(set(SEARCHES) - skipped)
    assert (gff_step.dir / B.CGC_GFF_FILE).read_text().count("CGC_annotation=TF|") == n_tf


def test_overview_of_another_run_fails_before_the_searches(gff_step, monkeypatch):
    # an interrupted CAZyme_annotation leaves the new uniInput.faa with the old overview.tsv
    (gff_step.dir / B.OVERVIEW_FILE).write_text(OVERVIEW_HEADER + CAZYME_ROW.replace("g1", "old1"))
    monkeypatch.setattr(core, "run_dbCAN_tcdb_diamond", lambda config: pytest.fail("search started"))
    with pytest.raises(core.DbcanStepError, match="not from the same run"):
        gff_step.run()


def _many_genes(folder, n=20):
    """n proteins, all CAZymes; returns the GFF lines."""
    (folder / "uniInput.faa").write_text("".join(f">g{i}\nMKV\n" for i in range(n)))
    (folder / B.OVERVIEW_FILE).write_text(OVERVIEW_HEADER + "".join(CAZYME_ROW.replace("g1", f"g{i}") for i in range(n)))
    return [f"c1\tp\tCDS\t{i * 1000 + 1}\t{i * 1000 + 600}\t.\t+\t0\tID=g{i};\n" for i in range(n)]


def test_cazymes_without_gene_in_the_gff(gff_step, caplog):
    lines = _many_genes(gff_step.dir)
    # a user GFF may lack genes (isoforms, plasmids): warning
    (gff_step.dir / "in.gff").write_text("".join(lines[:8]))
    gff_step.run()
    assert "12 of the 20 CAZymes" in caplog.text
    # the pyrodigal GFF has all of them: it is truncated
    (gff_step.dir / "uniInput.gff").write_text("".join(lines[:8]))
    with pytest.raises(core.DbcanStepError, match="12 of the 20 CAZymes"):
        gff_step.run("uniInput.gff")
    assert not (gff_step.dir / B.CGC_GFF_FILE).exists()
    (gff_step.dir / "uniInput.gff").write_text("".join(lines))
    gff_step.run("uniInput.gff")


def test_no_cazyme_in_the_gff_fails(gff_step):
    with open(gff_step.dir / "uniInput.faa", "a") as fh:
        fh.write(">plasmid1\nMKV\n")
    (gff_step.dir / B.OVERVIEW_FILE).write_text(OVERVIEW_HEADER + CAZYME_ROW.replace("g1", "plasmid1"))
    with pytest.raises(core.DbcanStepError, match="1 of the 1 CAZymes"):
        gff_step.run()
    gff_step.run(gff_min_match=0.0)


def test_overview_with_one_method_gives_a_warning(gff_step, caplog):
    (gff_step.dir / B.OVERVIEW_FILE).write_text(OVERVIEW_HEADER + "g1\t-\tGH5(1-200)\t-\t-\t1\t-\n")
    gff_step.run()
    assert "needs at least two methods" in caplog.text


def test_truncated_overview_fails(gff_step):
    (gff_step.dir / B.OVERVIEW_FILE).write_text(OVERVIEW_HEADER + "g1\t-\tGH5(1-200)\t-\tGH5\t2")
    with pytest.raises(core.DbcanStepError):
        gff_step.run()


@pytest.mark.parametrize("name", [B.OVERVIEW_FILE, B.GFF_CGC_SIG_FILE])
def test_load_cgc_type_needs_both_tables(gff_step, name):
    gff_step.run()
    proc = get_gff_processor(GFFConfig(output_dir=str(gff_step.dir), input_gff=str(gff_step.dir / "in.gff"),
                                       gff_type="prodigal"))
    assert proc.load_cgc_type() == {"g1": {"CGC_annotation": "CAZyme|GH5"}}
    (gff_step.dir / name).unlink()
    with pytest.raises(FileNotFoundError):
        proc.load_cgc_type()


def test_overview_without_required_columns_fails(gff_step):
    (gff_step.dir / B.OVERVIEW_FILE).write_text("Gene ID\tother\ng1\tx\n")
    with pytest.raises(core.DbcanStepError):
        gff_step.run()
    assert not (gff_step.dir / B.CGC_GFF_FILE).exists()


def test_jgi_without_protein_fasta_fails(tmp_path):
    (tmp_path / "in.gff").write_text("c1\tJGI\tgene\t1\t900\t.\t+\t.\tID=gene_1;proteinId=7\n")
    (tmp_path / B.OVERVIEW_FILE).write_text(OVERVIEW_HEADER)
    pd.DataFrame(columns=PU.CGC_SIG_RESULT_COLUMN + ["Type"]).to_csv(tmp_path / B.GFF_CGC_SIG_FILE, sep="\t", index=False)
    cfg = GFFConfig(output_dir=str(tmp_path), input_gff=str(tmp_path / "in.gff"), gff_type="JGI")
    assert get_gff_processor(cfg).process_gff() is False


def test_failed_cgc_finder_leaves_no_old_result(tmp_path):
    for name in ("cgc_standard_out.tsv", "cgc_standard_out_summary.tsv"):
        (tmp_path / name).write_text("old\n")
    result = CliRunner().invoke(cli, ["cgc_finder", "--output_dir", str(tmp_path)])
    assert result.exit_code == 1
    assert list(tmp_path.iterdir()) == []


def test_cgc_finder_write_error_leaves_no_partial_table(tmp_path, monkeypatch):
    (tmp_path / "cgc.gff").write_text("".join(
        f"c1\t.\tCDS\t{1000 * i + 1}\t{1000 * i + 900}\t.\t+\t.\tprotein_id=g{i};CGC_annotation={a}\n"
        for i, a in enumerate(["CAZyme|GH5", "TC|1.A.1.1.1"])))

    def partial(self, path, *args, **kwargs):
        with open(path, "w") as fh:
            fh.write("CGC#\nCGC1")
        raise OSError(28, "No space left on device")
    monkeypatch.setattr(pd.DataFrame, "to_csv", partial)
    with pytest.raises(OSError):
        core.run_dbCAN_CGCFinder(CGCFinderConfig(output_dir=str(tmp_path)))
    assert [p.name for p in tmp_path.iterdir()] == ["cgc.gff"]


@pytest.mark.parametrize("content", ["", GFF])
def test_cgc_finder_fails_on_gff_without_annotation(tmp_path, content):
    (tmp_path / "cgc.gff").write_text(content)
    with pytest.raises(core.DbcanStepError):
        core.run_dbCAN_CGCFinder(CGCFinderConfig(output_dir=str(tmp_path)))


def test_killed_while_writing_leaves_no_cut_table_under_the_final_name(gff_step, monkeypatch):
    """SIGKILL/SIGTERM run no cleanup: at any time during the write the final name must not exist."""
    seen = []
    real = gff_module.GFFProcessor.write_gff

    def write(self, *args):
        seen.append((gff_step.dir / B.CGC_GFF_FILE).exists())
        return real(self, *args)
    monkeypatch.setattr(gff_module.GFFProcessor, "write_gff", write)
    gff_step.run()
    assert seen == [False] * 3
    assert (gff_step.dir / B.CGC_GFF_FILE).exists()
    assert not list(gff_step.dir.glob("*.partial"))


@pytest.mark.parametrize("command", ["easy_CGC", "easy_substrate"])
def test_easy_commands_remove_old_cgc_tables_after_step_1(tmp_path, monkeypatch, command):
    from dbcan import main
    old = ["cgc_standard_out.tsv", "cgc_standard_out_summary.tsv", "substrate_prediction.tsv", "PUL_blast.out"]
    for name in old:
        (tmp_path / name).write_text("old\n")

    def step(ctx, cmd, kwargs):
        if cmd is main.gff_process_cmd:
            assert not any((tmp_path / name).exists() for name in old)
            raise RuntimeError("step 2 failed")
        assert all((tmp_path / name).exists() for name in old)
    monkeypatch.setattr(main, "_invoke_subset", step)
    (tmp_path / "g.fna").write_text(">c\nACGT\n")
    result = CliRunner().invoke(cli, [command, "--mode", "prok", "--input_raw_data", str(tmp_path / "g.fna"),
                                      "--output_dir", str(tmp_path), "--db_dir", str(tmp_path)])
    assert result.exit_code == 1 and "step 2 failed" in result.output


# --------------------------------------------------------------------------- Pfam_null_cgc
def test_pfam_step_fails_before_the_search_without_cgc_results(tmp_path):
    (tmp_path / "uniInput.faa").write_text(">g1\nMKV\n")
    result = CliRunner().invoke(cli, ["Pfam_null_cgc", "--output_dir", str(tmp_path), "--db_dir", str(tmp_path)])
    assert result.exit_code == 1
    assert "cgc_standard_out.tsv, cgc.gff" in str(result.exception)


def test_failed_pfam_search_leaves_no_old_result(tmp_path, monkeypatch):
    out, db = tmp_path / "out", tmp_path / "db"
    out.mkdir(), db.mkdir()
    (out / "uniInput.faa").write_text(">g1\nMKV\n")
    (out / "cgc_standard_out.tsv").write_text(CGC_HEADER)
    (out / "cgc.gff").write_text("c1\t.\tCDS\t1\t9\t.\t+\t.\tprotein_id=g1;CGC_annotation=null\n")
    old = [out / "Pfam_hmm_results.tsv", out / "cgc_standard_out.pfam_annotated.tsv", out / "cgc.pfam_annotated.gff"]
    for path in old:
        path.write_text("old\n")
    args = ["Pfam_null_cgc", "--output_dir", str(out), "--db_dir", str(db)]
    result = CliRunner().invoke(cli, args)
    assert result.exit_code == 1 and "Pfam-A.hmm" in str(result.exception)
    assert all(path.exists() for path in old)  # it did not start
    (db / "Pfam-A.hmm").write_text("not an HMM file\n")
    result = CliRunner().invoke(cli, args)
    assert result.exit_code == 1
    assert not any(path.exists() for path in old)


def test_unreadable_pfam_table_fails(tmp_path):
    (tmp_path / B.PFAM_HMM_RESULT_FILE).write_text("a\tb\n1\t2\n")
    with pytest.raises(RuntimeError, match="Pfam"):
        process_cgc_null_pfam_annotation(SimpleNamespace(output_dir=str(tmp_path)))
    with pytest.raises(FileNotFoundError, match="cgc_standard_out"):
        process_utils.annotate_cgc_null_with_pfam_and_gff(
            tmp_path / "cgc_standard_out.tsv", tmp_path / B.PFAM_HMM_RESULT_FILE, tmp_path / "cgc.gff",
            tmp_path / "o.tsv", tmp_path / "o.gff")
    for name in ("cgc_standard_out.tsv", "cgc.gff"):
        (tmp_path / name).write_text("")
    with pytest.raises(ValueError, match="missing required columns"):
        process_utils.annotate_cgc_null_with_pfam_and_gff(
            tmp_path / "cgc_standard_out.tsv", tmp_path / B.PFAM_HMM_RESULT_FILE, tmp_path / "cgc.gff",
            tmp_path / "o.tsv", tmp_path / "o.gff")


# --------------------------------------------------------------------------- substrate_prediction
@pytest.fixture
def substrate_step(tmp_path, monkeypatch):
    out, db, bin_dir = tmp_path / "out", tmp_path / "db", tmp_path / "bin"
    for d in (out, db, bin_dir):
        d.mkdir()
    (out / "cgc_standard_out.tsv").write_text(CGC_HEADER + CGC_ROWS)
    (out / "uniInput.faa").write_text(">g1\nMKV\n>g2\nMKV\n")
    (out / "overview.tsv").write_text(OVERVIEW_HEADER)
    NO_HITS.to_csv(out / "dbCANsub_hmm_results.tsv", sep="\t", index=False)
    (db / "PUL.dmnd").write_text("")
    pd.DataFrame({"ID": ["PUL0001"], "substrate_final": ["xylan"]}).to_excel(db / "dbCAN-PUL.xlsx", index=False)

    def diamond(script):
        exe = bin_dir / "diamond"
        exe.write_text("#!/bin/sh\n" + script)
        exe.chmod(exe.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    diamond("while [ $# -gt 0 ]; do [ \"$1\" = --out ] && : > \"$2\"; shift; done\n")
    return SimpleNamespace(out=out, db=db, diamond=diamond,
                           run=lambda: cgc_substrate_prediction(CGCSubstrateConfig(output_dir=str(out), db_dir=str(db))))


def test_search_without_pul_hits_succeeds(substrate_step):
    substrate_step.run()
    assert len((substrate_step.out / "substrate_prediction.tsv").read_text().splitlines()) == 1


def test_failed_pul_search_fails_and_leaves_no_old_result(substrate_step):
    for name in ("substrate_prediction.tsv", "PUL_blast.out"):
        (substrate_step.out / name).write_text("old\n")
    substrate_step.diamond("echo 'Error: database is truncated' >&2\nexit 1\n")
    with pytest.raises(RuntimeError, match="database is truncated"):
        substrate_step.run()
    assert not (substrate_step.out / "substrate_prediction.tsv").exists()
    assert not (substrate_step.out / "PUL_blast.out").exists()
    result = CliRunner().invoke(cli, ["substrate_prediction", "--output_dir", str(substrate_step.out),
                                      "--db_dir", str(substrate_step.db)])
    assert result.exit_code == 1


def test_genome_without_cgc_succeeds_without_running_diamond(substrate_step):
    # DIAMOND exits with 1 on an empty query file
    (substrate_step.out / "cgc_standard_out.tsv").write_text(CGC_HEADER)
    substrate_step.diamond("exit 1\n")
    substrate_step.run()
    assert len((substrate_step.out / "substrate_prediction.tsv").read_text().splitlines()) == 1


@pytest.mark.parametrize("fasta,n", [(">other\nMKV\n", 2), (">g1\nMKV\n", 1)])
def test_annotated_cgc_genes_missing_from_the_fasta_fail(substrate_step, fasta, n):
    (substrate_step.out / "uniInput.faa").write_text(fasta)
    with pytest.raises(RuntimeError, match=rf"^{n} of the 2 annotated genes"):
        substrate_step.run()


def test_few_cgc_genes_with_a_changed_id_do_not_stop_the_prediction(substrate_step, caplog):
    # ';' and '"' in protein IDs are not kept by cgc.gff / cgc_standard_out.tsv
    n = 12
    (substrate_step.out / "cgc_standard_out.tsv").write_text(CGC_HEADER + "".join(
        f"CGC1\tCAZyme\tc1\tg{i}\t{i}001\t{i}600\t+\tCAZyme|GH5\n" for i in range(n)))
    (substrate_step.out / "uniInput.faa").write_text(
        "".join(f">g{i}{';x' if i == 3 else ''}\nMKV\n" for i in range(n)))
    substrate_step.run()
    assert "1 of the 12 annotated genes" in caplog.text
    assert (substrate_step.out / "CGC.faa").read_text().count(">") == n - 1


@pytest.mark.parametrize("name", ["cgc_standard_out.tsv", "dbCANsub_hmm_results.tsv"])
def test_empty_input_table_without_header_fails(substrate_step, name):
    (substrate_step.out / name).write_text("")
    with pytest.raises(ValueError, match="is empty"):
        substrate_step.run()
    assert not (substrate_step.out / "substrate_prediction.tsv").exists()


def test_cgc_gene_without_protein_is_accepted(substrate_step):
    with open(substrate_step.out / "cgc_standard_out.tsv", "a") as fh:
        fh.write("CGC1\tOther\tc1\tNA\t3001\t3600\t+\tOther|tRNA\nCGC1\tnull\tc1\tunknown\t4001\t4600\t+\tnull\n")
    substrate_step.run()


@pytest.mark.parametrize("broken", ["xlsx", "dbsub"])
def test_failure_after_an_empty_pul_search_leaves_no_empty_table(substrate_step, broken):
    if broken == "xlsx":
        (substrate_step.db / "dbCAN-PUL.xlsx").write_text("not an xlsx file")
    else:
        with open(substrate_step.out / "dbCANsub_hmm_results.tsv", "a") as fh:
            fh.write("GH5_e1\tcut\n")
    with pytest.raises(ValueError):
        substrate_step.run()
    assert not (substrate_step.out / "substrate_prediction.tsv").exists()


@pytest.mark.parametrize("folder,name", [("out", "cgc_standard_out.tsv"), ("out", "uniInput.faa"),
                                         ("db", "PUL.dmnd"), ("db", "dbCAN-PUL.xlsx")])
def test_missing_substrate_input_fails(substrate_step, folder, name):
    old = substrate_step.out / "substrate_prediction.tsv"
    old.write_text("old\n")
    (getattr(substrate_step, folder) / name).unlink()
    with pytest.raises(FileNotFoundError, match=name.replace(".", r"\.")):
        substrate_step.run()
    # kept when the step could not start, except when the CGCs it belongs to are gone
    assert old.exists() is (name != "cgc_standard_out.tsv")
