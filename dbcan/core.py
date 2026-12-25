import os
import shutil
from contextlib import contextmanager

import dbcan.constants.base_constants as B


def run_dbCAN_database(config):
    from dbcan.utils.database import DBDownloader
    downloader = DBDownloader(config)
    downloader.download_file()

class DbcanStepError(RuntimeError):
    """A pipeline step failed; raised so that the command exits with a non-zero status."""


def run_dbCAN_input_process(config):
    from dbcan.IO.fasta import get_processor
    processor = get_processor(config)
    result = processor.process_input()
    failed = result is None or (isinstance(result, tuple) and any(r is None for r in result))
    if failed:
        raise DbcanStepError(
            f"Input processing failed for {getattr(config, 'input_raw_data', '?')} "
            f"(mode={getattr(config, 'mode', '?')}); see the log above for details."
        )
    return result

def run_dbCAN_cazy_diamond(config):
    from dbcan.annotation.diamond import CAZYDiamondProcessor
    processor = CAZYDiamondProcessor(config)
    processor.run()
    #processor.format_results()

def run_dbCAN_hmmer(config):
    from dbcan.annotation.pyhmmer_search import PyHMMERDBCANProcessor
    processor = PyHMMERDBCANProcessor(config)
    processor.run()

def _ensure_empty_diamond_file(config):
    """Ensure empty diamond results file exists even if not run."""
    import logging
    from pathlib import Path
    import pandas as pd
    import dbcan.constants.diamond_constants as D
    
    output_path = Path(config.output_dir) / config.output_file
    if not output_path.exists():
        out_cols = getattr(config, "column_names", None) or D.CAZY_COLUMN_NAMES
        if out_cols:
            try:
                empty_df = pd.DataFrame(columns=out_cols)
                output_path.parent.mkdir(parents=True, exist_ok=True)
                empty_df.to_csv(output_path, sep='\t', index=False)
                logging.info(f"Created empty diamond results file (not in methods) -> {output_path.name}")
            except Exception as e:
                logging.error(f"Failed to create empty diamond file: {e}", exc_info=True)

def _ensure_empty_dbcan_hmm_file(config):
    """Ensure empty dbCAN HMM results file exists even if not run."""
    import logging
    from pathlib import Path
    import pandas as pd
    import dbcan.constants.process_utils_constants as P
    
    output_path = Path(config.output_dir) / config.output_file
    if not output_path.exists():
        out_cols = P.HMMER_COLUMN_NAMES
        if out_cols:
            try:
                empty_df = pd.DataFrame(columns=out_cols)
                output_path.parent.mkdir(parents=True, exist_ok=True)
                empty_df.to_csv(output_path, sep='\t', index=False)
                logging.info(f"Created empty dbCAN HMM results file (not in methods) -> {output_path.name}")
            except Exception as e:
                logging.error(f"Failed to create empty dbCAN HMM file: {e}", exc_info=True)

def _ensure_empty_dbcansub_file(config):
    """Ensure empty dbCAN-sub results file and raw file exist even if not run."""
    import logging
    from pathlib import Path
    import pandas as pd
    import dbcan.constants.process_dbcan_sub_constants as P
    import dbcan.constants.process_utils_constants as P_UTILS
    
    # Create empty final results file
    output_path = Path(config.output_dir) / P.DBCAN_SUB_HMM_RESULT_FILE
    if not output_path.exists():
        out_cols = getattr(P, "DBCAN_SUB_COLUMN_NAMES", None)
        if out_cols:
            try:
                empty_df = pd.DataFrame(columns=out_cols)
                output_path.parent.mkdir(parents=True, exist_ok=True)
                empty_df.to_csv(output_path, sep='\t', index=False)
                logging.info(f"Created empty dbCAN-sub results file (not in methods) -> {output_path.name}")
            except Exception as e:
                logging.error(f"Failed to create empty dbCAN-sub results file: {e}", exc_info=True)
    
    # Create empty raw file (dbCANsub_hmm_raw.tsv.raw.tsv)
    raw_output_path = Path(config.output_dir) / P.DBCAN_SUB_HMM_RAW_FILE
    if not raw_output_path.exists():
        raw_cols = P_UTILS.HMMER_COLUMN_NAMES
        if raw_cols:
            try:
                empty_df = pd.DataFrame(columns=raw_cols)
                raw_output_path.parent.mkdir(parents=True, exist_ok=True)
                empty_df.to_csv(raw_output_path, sep='\t', index=False)
                logging.info(f"Created empty dbCAN-sub raw file (not in methods) -> {raw_output_path.name}")
            except Exception as e:
                logging.error(f"Failed to create empty dbCAN-sub raw file: {e}", exc_info=True)

def run_dbCAN_dbcansub_hmmer(config):
    from dbcan.annotation.pyhmmer_search import PyHMMERDBCANSUBProcessor
    processor = PyHMMERDBCANSUBProcessor(config)
    processor.run()


def run_dbCAN_CAZyme_overview(config):
    from dbcan.IO.OverviewGenerator import OverviewGenerator
    generator = OverviewGenerator(config)
    generator.run()


def _remove_stale_results(paths):
    """Delete result files that the methods selected now will rewrite: if a method fails, the
    file of an earlier run must not be merged into overview.tsv as if it were this run's."""
    import logging
    from pathlib import Path
    for p in paths:
        p = Path(p)
        if p.is_file():
            p.unlink()
            logging.debug(f"Removed {p} of an earlier run before re-running its method")


def _remove_unselected_results(paths):
    """Delete result files of methods not selected now, so that the empty placeholder written
    next replaces them: substrate prediction and dbcan_utils read these files directly, and
    must not take an earlier run's hits (made with other --methods) as this run's."""
    import logging
    from pathlib import Path
    for p in paths:
        p = Path(p)
        if not p.is_file():
            continue
        with open(p, errors="replace") as fh:
            fh.readline()
            had_rows = any(line.strip() for line in fh)
        p.unlink()
        if had_rows:   # a header-only table is already the placeholder of an unselected method
            logging.info(f"Replacing {p.name} with an empty table: it is from an earlier run with other --methods")


def run_dbCAN_CAZyme_annotation(diamondconfig, dbcanconfig, dbcansubconfig, overviewconfig, methods):
    import logging
    from pathlib import Path
    import dbcan.constants.process_dbcan_sub_constants as PS
    failures = []
    # overview.tsv merges only the methods run now, not result files left by an earlier run.
    if getattr(overviewconfig, 'methods', None) is None:
        overviewconfig.methods = tuple(methods)
    stale = []
    if 'diamond' in methods:
        stale.append(Path(diamondconfig.output_dir) / diamondconfig.output_file)
    if 'hmm' in methods:
        stale.append(Path(dbcanconfig.output_dir) / dbcanconfig.output_file)
    if 'dbCANsub' in methods:
        stale += [Path(dbcansubconfig.output_dir) / PS.DBCAN_SUB_HMM_RESULT_FILE,
                  Path(dbcansubconfig.output_dir) / PS.DBCAN_SUB_HMM_RAW_FILE]
    _remove_stale_results(stale)
    unselected = []
    if 'diamond' not in methods:
        unselected.append(Path(diamondconfig.output_dir) / diamondconfig.output_file)
    if 'hmm' not in methods:
        unselected.append(Path(dbcanconfig.output_dir) / dbcanconfig.output_file)
    if 'dbCANsub' not in methods:
        unselected += [Path(dbcansubconfig.output_dir) / PS.DBCAN_SUB_HMM_RESULT_FILE,
                       Path(dbcansubconfig.output_dir) / PS.DBCAN_SUB_HMM_RAW_FILE]
    _remove_unselected_results(unselected)
    if 'diamond' in methods:
        logging.info("DIAMOND CAZy...")
        try:
            run_dbCAN_cazy_diamond(diamondconfig)
            logging.info("DIAMOND CAZy done")
        except Exception as e:
            logging.error(f"DIAMOND CAZy failed: {e}")
            # Even if diamond fails, try to create empty result file
            _ensure_empty_diamond_file(diamondconfig)
            failures.append(f"DIAMOND CAZy: {e}")
    else:
        # Even if diamond is not in methods, create empty result file to avoid warnings
        _ensure_empty_diamond_file(diamondconfig)

    if 'hmm' in methods:
        logging.info("pyhmmer vs dbCAN-HMM...")
        try:
            run_dbCAN_hmmer(dbcanconfig)
            logging.info("HMMER dbCAN done")
        except Exception as e:
            logging.error(f"HMMER dbCAN failed: {e}")
            # Even if hmm fails, try to create empty result file
            _ensure_empty_dbcan_hmm_file(dbcanconfig)
            failures.append(f"HMMER dbCAN: {e}")
    else:
        # Even if hmm is not in methods, create empty result file to avoid warnings
        _ensure_empty_dbcan_hmm_file(dbcanconfig)

    if 'dbCANsub' in methods:
        logging.info("pyhmmer vs dbCAN-sub-HMM...")
        try:
            run_dbCAN_dbcansub_hmmer(dbcansubconfig)
            logging.info("dbCAN-sub HMM done")
        except Exception as e:
            logging.error(f"dbCAN-sub HMM failed: {e}", exc_info=True)
            # Even if HMM search fails, we should still try to create empty result file
            # This is handled inside PyHMMERDBCANSUBProcessor.run()
            # But we also need to ensure raw file exists
            _ensure_empty_dbcansub_file(dbcansubconfig)
            failures.append(f"dbCAN-sub HMM: {e}")
    else:
        # Even if dbCANsub is not in methods, create empty result file to avoid warnings
        _ensure_empty_dbcansub_file(dbcansubconfig)

    logging.info("generate overview of CAZymes...")
    try:
        run_dbCAN_CAZyme_overview(overviewconfig)
        logging.info("CAZyme overview generated")
    except Exception as e:
        logging.error(f"CAZyme overview failed: {e}")
        failures.append(f"CAZyme overview: {e}")
    if failures:
        raise RuntimeError(
            "CAZyme annotation completed with failed step(s): " + "; ".join(failures)
        )
#    else:
#        logging.warning("No CAZyme results to generate overview.")


def run_dbCAN_tcdb_diamond(config):
    from dbcan.annotation.diamond import TCDBDiamondProcessor
    processor = TCDBDiamondProcessor(config)
    processor.run()
    #processor.format_results()

def run_dbCAN_sulfatlas_diamond(config):
    from dbcan.annotation.diamond import SulfatlasDiamondProcessor
    processor = SulfatlasDiamondProcessor(config)
    processor.run()
    #processor.format_results()

def run_dbCAN_peptidase_diamond(config):
    from dbcan.annotation.diamond import PeptidaseDiamondProcessor
    processor = PeptidaseDiamondProcessor(config)
    processor.run()
    #processor.format_results()

def run_dbCAN_diamond_tf(config):
    from dbcan.annotation.diamond import TFDiamondProcessor
    processor = TFDiamondProcessor(config)
    processor.run()
    #processor.format_results()

def run_dbCAN_hmmer_tf(config):
    from dbcan.annotation.pyhmmer_search import PyHMMERTFProcessor
    processor = PyHMMERTFProcessor(config)
    processor.run()

def run_dbCAN_hmmer_stp(config):
    from dbcan.annotation.pyhmmer_search import PyHMMERSTPProcessor
    processor = PyHMMERSTPProcessor(config)
    processor.run()

def _remove_outputs(output_dir, names):
    for name in names:
        for path in (os.path.join(output_dir, name), os.path.join(output_dir, name + B.PARTIAL_SUFFIX)):
            if os.path.isfile(path):
                os.remove(path)


def remove_old_cgc_results(output_dir):
    """easy_CGC / easy_substrate, after step 1: the CGC and substrate tables of an earlier run in the same
    folder belong to other CAZymes now. (gff_process replaces cgc.gff itself.)"""
    _remove_outputs(output_dir, [*_CGC_TABLES, B.CGC_SUB_PREDICTION_FILE, B.PUL_DIAMOND_FILE])


_CGC_TABLES = (B.CGC_RESULT_FILE, B.CGC_RESULT_FILE.replace(".tsv", "_summary.tsv"))


@contextmanager
def _new_outputs(output_dir, names):
    """Run a step that writes the result tables ``names``: a failed step leaves none of them.

    Neither the tables of an earlier run in the same folder nor partly written ones may be taken for
    the result by the next step. Check the options, databases and input files before entering: a step
    that cannot start should not cost the user the results of the earlier run.
    """
    _remove_outputs(output_dir, names)
    try:
        yield
    except BaseException:
        _remove_outputs(output_dir, names)
        raise


def _check_databases(*configs):
    """Raise DbcanStepError when a search cannot start: database file or DIAMOND missing, --threads < 0."""
    if any((getattr(config, 'threads', None) or 0) < 0 for config in configs):
        raise DbcanStepError("--threads must not be negative.")
    missing = []
    for config in configs:
        name = getattr(config, 'db_file', None) or getattr(config, 'hmm_file', None)
        if name and not os.path.isfile(os.path.join(config.db_dir, name)):
            missing.append(os.path.join(config.db_dir, name))
    if missing:
        raise DbcanStepError(f"Database file(s) not found: {', '.join(missing)}")
    if any(getattr(config, 'db_file', None) for config in configs) and shutil.which("diamond") is None:
        raise DbcanStepError("The program 'diamond' is not on PATH.")


def check_gff_protein_match(gffconfig, protein_fasta=None, clean_ids=False):
    """Match the genes of gffconfig.input_gff to the proteins of ``protein_fasta`` (default
    <output_dir>/uniInput.faa), write <output_dir>/gff_resolution.tsv and raise GffResolutionError
    (a DbcanStepError) when fewer than gffconfig.gff_min_match of the protein-coding genes match.

    Takes seconds, so it runs before the signature searches (and, in easy_* protein mode, before
    step 1). For the pyrodigal GFF of prok/meta mode, whose IDs always match, only the first genes are
    looked up: this finds a uniInput.gff left by an earlier run with other sequences.
    Returns the ResolutionResult, or None when skipped.
    """
    import logging
    from pathlib import Path
    import dbcan.constants.gff_constants as G
    from dbcan.constants.base_constants import INPUT_PRODIGAL_GFF_NAME
    from dbcan.IO.gff_resolver import (
        check_gff_resolution, check_pyrodigal_gff, normalize_gff_type, read_fasta_ids
    )

    out_dir = Path(gffconfig.output_dir)
    gff_type = normalize_gff_type(gffconfig.gff_type)
    gff_path = Path(gffconfig.input_gff)
    auto_gff = out_dir / INPUT_PRODIGAL_GFF_NAME
    fasta = Path(protein_fasta) if protein_fasta else out_dir / G.GFF_INPUT_PROTEIN_FILE
    if not fasta.is_file():
        logging.warning(f"[gff_process] {fasta} not found: gene/protein match check skipped.")
        return None
    if not gff_path.is_file():
        raise DbcanStepError(f"GFF file not found: {gff_path}")
    if gff_type == G.GFF_FORMAT_PRODIGAL and gff_path.resolve() == auto_gff.resolve():
        check_pyrodigal_gff(gff_path, fasta, min_match=getattr(gffconfig, "gff_min_match", G.GFF_MIN_MATCH_DEFAULT))
        return None
    ids = read_fasta_ids(fasta, clean=clean_ids)
    out_dir.mkdir(parents=True, exist_ok=True)
    return check_gff_resolution(
        gff_path, gff_type, ids,
        min_match=getattr(gffconfig, "gff_min_match", G.GFF_MIN_MATCH_DEFAULT),
        out_tsv=out_dir / G.GFF_RESOLUTION_FILE,
    )


def _check_overview_matches_fasta(out_dir):
    """Raise DbcanStepError when overview.tsv is not from the proteins of uniInput.faa.

    CAZyme_annotation writes uniInput.faa first and overview.tsv last: when it is interrupted in a used
    folder, the overview of the earlier run stays, and no CAZyme would be found in the GFF.
    """
    import dbcan.constants.gff_constants as G
    from dbcan.IO.gff_resolver import read_fasta_ids
    from dbcan.IO.table import read_tsv

    fasta = os.path.join(out_dir, G.GFF_INPUT_PROTEIN_FILE)
    overview = os.path.join(out_dir, B.OVERVIEW_FILE)
    if not os.path.isfile(fasta):
        raise DbcanStepError(f"{fasta} not found: run CAZyme_annotation first.")
    try:
        ids = set(read_tsv(overview, usecols=[G.GFF_GENE_ID_COL])[G.GFF_GENE_ID_COL].dropna())
    except ValueError as e:  # empty file, or no such column
        raise DbcanStepError(f"{overview} cannot be read: {e}") from e
    lost = ids.difference(read_fasta_ids(fasta, clean=False)) if ids else ids
    if len(lost) > (1 - G.GFF_MIN_MATCH_DEFAULT) * len(ids):
        raise DbcanStepError(f"{len(lost)} of the {len(ids)} proteins in {overview} are not in {fasta}: the files are "
                             "not from the same run. Run CAZyme_annotation again.")


def _check_cazymes_in_cgc_gff(gffconfig):
    """Raise DbcanStepError when no CAZyme got into cgc.gff, although overview.tsv has some; warn when
    some are missing. The pyrodigal GFF has a gene for every protein, so there most of them must be found.
    ``--gff_min_match 0`` turns the error off."""
    import logging
    import pandas as pd
    import dbcan.constants.gff_constants as G
    from dbcan.IO.gff_resolver import normalize_gff_type
    from dbcan.IO.table import read_tsv

    out_dir = gffconfig.output_dir
    df = read_tsv(os.path.join(out_dir, B.OVERVIEW_FILE))
    tools = pd.to_numeric(df[G.GFF_TOOLS_COUNT_COL], errors='coerce')
    cazymes = set(df.loc[tools >= G.GFF_MIN_TOOL_COUNT, G.GFF_GENE_ID_COL])
    if len(df) and not cazymes:
        logging.warning(f"[gff_process] No protein in {B.OVERVIEW_FILE} is supported by {G.GFF_MIN_TOOL_COUNT} or more "
                        "tools, so no gene counts as a CAZyme and there will be no CGC. With --methods, "
                        "CAZyme_annotation needs at least two methods for CGCs.")
    lost = set(cazymes)
    with open(os.path.join(out_dir, B.CGC_GFF_FILE), encoding="utf-8") as fh:
        for line in fh:
            attributes = line.rstrip("\n").rpartition("\t")[2]
            lost.discard(attributes.partition(f";{G.GFF_CGC_ANNOTATION_COL}=")[0].partition("=")[2])
    if not lost:
        return
    found = len(cazymes) - len(lost)
    message = (f"{len(lost)} of the {len(cazymes)} CAZymes in {B.OVERVIEW_FILE} have no gene in {B.CGC_GFF_FILE} "
               f"(e.g. {', '.join(sorted(lost)[:3])})")
    min_match = getattr(gffconfig, "gff_min_match", G.GFF_MIN_MATCH_DEFAULT)
    auto_gff = os.path.join(out_dir, B.INPUT_PRODIGAL_GFF_NAME)
    own_gff = normalize_gff_type(gffconfig.gff_type) == G.GFF_FORMAT_PRODIGAL and os.path.exists(auto_gff) \
        and os.path.samefile(auto_gff, gffconfig.input_gff)
    if min_match > 0 and (found == 0 or (own_gff and found < min_match * len(cazymes))):
        raise DbcanStepError(f"{message}. {gffconfig.input_gff} may be truncated, or contig or protein names "
                             "contain characters with a meaning in GFF (; , = %).")
    logging.warning(f"[gff_process] {message}: they cannot be part of a CGC. Expected for other isoforms of a gene; "
                    f"otherwise check that {gffconfig.input_gff} is complete.")


def run_dbCAN_CGCFinder_preprocess(tcdbconfig, tfdiamondconfig, tfconfig, stpconfig, sulfatlasconfig, peptidaseconfig, cgcgffconfig):
    from dbcan.IO.gff import get_gff_processor
    from dbcan.process.process_utils import process_cgc_sig_results

    out_dir = cgcgffconfig.output_dir
    outputs = [B.GFF_CGC_SIG_FILE, B.CGC_GFF_FILE]
    use_tf_diamond = getattr(tfdiamondconfig, 'prokaryotic', True)
    use_tf_hmm = getattr(tfconfig, 'fungi', False)

    # Checks that take seconds; the searches below can take an hour. The first one finds a GFF whose
    # genes do not match the protein IDs (wrong --gff_type, wrong file).
    cgc_gff = os.path.join(out_dir, B.CGC_GFF_FILE)
    if os.path.exists(cgc_gff) and os.path.exists(cgcgffconfig.input_gff) \
            and os.path.samefile(cgc_gff, cgcgffconfig.input_gff):
        raise DbcanStepError(f"--input_gff {cgcgffconfig.input_gff} is the file gff_process writes. "
                             "Pass the gene annotation it was made from, or a copy under another name.")
    check_gff_protein_match(cgcgffconfig)
    if not os.path.isfile(os.path.join(out_dir, B.OVERVIEW_FILE)):
        _remove_outputs(out_dir, outputs)
        raise DbcanStepError(f"{B.OVERVIEW_FILE} not found in {out_dir}: run CAZyme_annotation first. "
                             "CGCs need the CAZymes in it.")
    _check_overview_matches_fasta(out_dir)
    _check_databases(tcdbconfig, *([tfdiamondconfig] if use_tf_diamond else []), *([tfconfig] if use_tf_hmm else []),
                     stpconfig, sulfatlasconfig, peptidaseconfig)

    with _new_outputs(out_dir, outputs):
        run_dbCAN_tcdb_diamond(tcdbconfig)
        if use_tf_diamond:
            run_dbCAN_diamond_tf(tfdiamondconfig)
        if use_tf_hmm:
            run_dbCAN_hmmer_tf(tfconfig)
        run_dbCAN_hmmer_stp(stpconfig)
        run_dbCAN_sulfatlas_diamond(sulfatlasconfig)
        run_dbCAN_peptidase_diamond(peptidaseconfig)
        process_cgc_sig_results(
            tcdbconfig,
            tfdiamondconfig if use_tf_diamond else None,
            tfconfig if use_tf_hmm else None,
            stpconfig,
            sulfatlasconfig,
            peptidaseconfig
        )
        if not get_gff_processor(cgcgffconfig).process_gff():
            raise DbcanStepError(
                f"GFF processing failed for {getattr(cgcgffconfig, 'input_gff', '?')} "
                f"(gff_type={getattr(cgcgffconfig, 'gff_type', '?')}); cgc.gff was not written. See the log above."
            )
        _check_cazymes_in_cgc_gff(cgcgffconfig)

def run_dbCAN_CGCFinder(config):
    from dbcan.annotation.CGCFinder import CGCFinder
    cgc_finder = CGCFinder(config)
    with _new_outputs(config.output_dir, _CGC_TABLES):
        if not cgc_finder.run():
            raise DbcanStepError("CGC identification failed; see the log above for details.")

def run_dbCAN_Pfam_null_cgc(config):
    from dbcan.process.process_utils import (
        process_cgc_null_pfam_annotation,
        extract_null_fasta_from_cgc,
        annotate_cgc_null_with_pfam_and_gff,
        extract_null_fasta_from_gff
    )
    from dbcan.annotation.pyhmmer_search import PyHMMERPfamProcessor

    out_dir = config.output_dir
    paths = {name: os.path.join(out_dir, name) for name in ('cgc_standard_out.tsv', 'cgc.gff', 'uniInput.faa')}
    # a table without CGCs has a header: an empty file is the rest of a failed step or copy
    missing = [name for name, path in paths.items() if not os.path.isfile(path) or os.path.getsize(path) == 0]
    outputs = [B.PFAM_HMM_RESULT_FILE, 'cgc_standard_out.pfam_annotated.tsv', 'cgc.pfam_annotated.gff']
    if missing:
        _remove_outputs(out_dir, outputs)
        raise DbcanStepError(f"Pfam_null_cgc needs {', '.join(missing)} in {out_dir}: run cgc_finder first.")
    _check_databases(config)

    with _new_outputs(out_dir, outputs):
        # choose the source of null genes
        if getattr(config, 'null_from_gff', False):
            extract_null_fasta_from_gff(
                os.path.join(out_dir, 'cgc.gff'),
                os.path.join(out_dir, 'uniInput.faa'),
                os.path.join(out_dir, 'null_proteins.faa')
            )
        else:
            extract_null_fasta_from_cgc(
                os.path.join(out_dir, 'cgc_standard_out.tsv'),
                os.path.join(out_dir, 'uniInput.faa'),
                os.path.join(out_dir, 'null_proteins.faa')
            )

        pfam_processor = PyHMMERPfamProcessor(config)
        pfam_processor.run()
        process_cgc_null_pfam_annotation(config)
        annotate_cgc_null_with_pfam_and_gff(
            os.path.join(out_dir, 'cgc_standard_out.tsv'),
            os.path.join(out_dir, 'Pfam_hmm_results.tsv'),
            os.path.join(out_dir, 'cgc.gff'),
            os.path.join(out_dir, 'cgc_standard_out.pfam_annotated.tsv'),
            os.path.join(out_dir, 'cgc.pfam_annotated.gff')
        )

def run_dbCAN_CGCFinder_substrate(config):
    from dbcan.annotation.cgc_substrate_prediction import cgc_substrate_prediction
    cgc_substrate_prediction(config)



def run_dbcan_syn_plot(config):
    from dbcan.plot.syntenic_plot import SyntenicPlot
    written, failed = SyntenicPlot(config).syntenic_plot_allpairs()
    if failed:
        raise DbcanStepError(f"{failed} synteny plot(s) failed ({written} written); see the log above for details.")


def run_dbCAN_cgc_circle(config):
    from dbcan.plot.cgc_viz import PlotInputError
    from dbcan.plot.plot_cgc_circle import CGCCircosPlot
    try:
        return CGCCircosPlot(config).plot()
    except PlotInputError as e:
        raise DbcanStepError(f"CGC plot failed: {e}") from e

def run_dbcan_expression(config):
    from dbcan.expression.pipeline import run_expression_pipeline
    run_expression_pipeline(config)


def run_dbCAN_topology_annotation(config):
    """
    Run SignalP 6 and/or a user-installed DeepTMHMM on the CAZymes of overview.tsv and add their columns.

    Each tool runs when requested on its own (--run_signalp, --run_deeptmhmm). If a requested tool cannot
    run or fails, DbcanStepError is raised so that the command exits with a non-zero status (the columns
    of a tool that did succeed are still written to overview.tsv).
    """
    import logging
    if not (getattr(config, 'run_signalp', False) or getattr(config, 'run_deeptmhmm', False)):
        logging.info("No topology annotation requested; skipping.")
        return
    try:
        from dbcan.annotation.signalp_tmhmm import SignalPTMHMMProcessor
        processor = SignalPTMHMMProcessor(config)
        results = processor.run()
    except Exception as e:
        raise DbcanStepError(f"Topology annotation (SignalP/DeepTMHMM) failed: {e}") from e
    for key in ('signalp_out', 'deeptmhmm_out'):
        if key in results:
            logging.info(f"{key}: {results[key]}")
