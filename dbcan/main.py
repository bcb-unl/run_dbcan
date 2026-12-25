import rich_click as click
from dbcan.parameter import (
    create_config, general_options, input_options, deprecated_input_options, database_options, output_dir_option, methods_option, threads_option, diamond_options, diamond_tc_options,diamond_tf_options,
    pyhmmer_dbcan_options, dbcansub_options ,pyhmmer_tf, pyhmmer_stp, cgc_gff_option, cgc_options, cgc_sub_options, syn_plot_options,
    cgc_circle_plot_options, cgc_substrate_base_options, cgc_substrate_homology_params_options, cgc_substrate_dbcan_sub_param_options, pyhmmer_pfam,
    topology_annotation_options   # <--- added
    , diamond_sulfatase_options, diamond_peptidase_options
    , database_download_options, logging_options, expression_options
)
from pathlib import Path
import logging
import warnings
from typing import Optional

# Suppress numpy UserWarnings about subnormal values
warnings.filterwarnings("ignore", message=".*smallest subnormal.*", category=UserWarning)


def setup_logging(log_level: str, log_file: Optional[str] = None, verbose: bool = False):
    """Configure logging based on command line options"""
    level = logging.DEBUG if verbose else getattr(logging, log_level.upper(), logging.WARNING)
    
    handlers = [logging.StreamHandler()]
    if log_file:
        handlers.append(logging.FileHandler(log_file, mode='w'))
    
    logging.basicConfig(
        level=level,
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        handlers=handlers,
        force=True  # Override any existing configuration
    )

def _resolve_tf_route(kwargs):
    """TF annotation: prokaryotes -> TF DIAMOND, fungi (--fungi) -> TF HMM.

    --prokaryotic defaults to "not --fungi"; an explicit --prokaryotic/--no-prokaryotic wins.
    """
    fungi = bool(kwargs.get('fungi'))
    if kwargs.get('prokaryotic') is None:
        kwargs['prokaryotic'] = not fungi
    if not kwargs['prokaryotic'] and not fungi:
        logging.warning("--no-prokaryotic without --fungi: no TF annotation will be produced.")
    logging.info(
        "[gff_process] TF annotation: %s",
        " + ".join(n for n, on in (("TF DIAMOND (prokaryotic)", kwargs['prokaryotic']), ("TF HMM (fungi)", fungi)) if on)
        or "none",
    )


def _gff_type_choices() -> str:
    from dbcan.constants.base_constants import GFF_FORMAT_CHOICES
    return ", ".join(GFF_FORMAT_CHOICES)


def _require_gff_for_protein_mode(kwargs):
    """easy_* commands: protein input has no pyrodigal GFF, so --input_gff and --gff_type are
    needed for steps 2-3 (no silent prodigal default: the GFF comes from another tool)."""
    mode = str(kwargs.get('mode') or '').lower()
    if mode == 'protein' and not kwargs.get('input_gff'):
        raise click.UsageError(
            "--input_gff and --gff_type are required when --mode=protein "
            f"(--gff_type choices: {_gff_type_choices()})"
        )
    if kwargs.get('input_gff') and not kwargs.get('gff_type'):
        raise click.UsageError(
            f"--gff_type is required with --input_gff (--mode {mode or '?'}). "
            f"Choose one of: {_gff_type_choices()}"
        )


def _precheck_protein_gff(kwargs):
    """easy_* with --mode protein --input_gff: match the GFF genes to the input proteins before
    step 1, so that a wrong --gff_type or GFF fails in seconds, not after the searches."""
    if str(kwargs.get('mode') or '').lower() != 'protein' or not kwargs.get('input_gff'):
        return
    from dbcan.configs.base_config import GFFConfig
    from dbcan.core import check_gff_protein_match
    from dbcan.IO.gff_resolver import GffResolutionError

    if not Path(kwargs['input_gff']).is_file():
        raise click.UsageError(f"GFF file not found: {kwargs['input_gff']}")
    if not Path(kwargs['input_raw_data']).is_file():
        raise click.UsageError(f"Input file not found: {kwargs['input_raw_data']}")
    cfg = create_config(GFFConfig, **kwargs)
    try:
        check_gff_protein_match(cfg, protein_fasta=kwargs['input_raw_data'], clean_ids=True)
    except GffResolutionError as e:
        raise click.ClickException(f"GFF check failed before step 1.\n{e}")


def _precheck_topology(kwargs):
    """--run_deeptmhmm / --run_signalp: fail before the CAZyme searches when the tool cannot run."""
    import shutil
    import dbcan.constants.signalp_tmhmm_constants as T
    if kwargs.get('run_deeptmhmm'):
        d = kwargs.get('deeptmhmm_dir')
        if not d:
            raise click.UsageError("--run_deeptmhmm needs --deeptmhmm_dir (the directory that contains DeepTMHMM "
                                   f"{T.DEEPTMHMM_PREDICT_SCRIPT}).")
        script = Path(d).expanduser() / T.DEEPTMHMM_PREDICT_SCRIPT
        if not script.is_file():
            raise click.UsageError(f"--deeptmhmm_dir {d}: {T.DEEPTMHMM_PREDICT_SCRIPT} not found ({script}).")
    if kwargs.get('run_signalp') and shutil.which(T.SIGNALP_EXECUTABLE) is None:
        raise click.UsageError(f"--run_signalp: '{T.SIGNALP_EXECUTABLE}' is not on PATH. Install SignalP 6 "
                               "(DTU academic licence) or drop --run_signalp.")


def _invoke_subset(ctx, cmd, all_kwargs):
    """
    Invoke a click command with a subset of parameters from all_kwargs.
    This allows reusing commands with only the relevant parameters.
    """
    # Hidden parameters are deprecated compatibility shims; never forward to them.
    names = {p.name for p in cmd.params if not getattr(p, "hidden", False)}
    sub_kwargs = {k: v for k, v in all_kwargs.items() if k in names}
    return ctx.invoke(cmd, **sub_kwargs)

@click.group()
@logging_options
@click.pass_context
def cli(ctx, log_level, log_file, verbose):
    """use dbCAN tools to annotate and analyze CAZymes and CGCs."""
    setup_logging(log_level, log_file, verbose)
    ctx.ensure_object(dict)
    ctx.obj['log_level'] = log_level
    ctx.obj['log_file'] = log_file
    ctx.obj['verbose'] = verbose

@cli.command('version')
@click.pass_context
def version_cmd(ctx):
    """show version information."""
    from dbcan._version import __version__
    click.echo(f"dbCAN version: {__version__}")

@cli.command('database')
@logging_options
@database_download_options
@click.pass_context
def database_cmd(ctx, log_level, log_file, verbose, **kwargs):
    """download dbCAN databases."""
    setup_logging(log_level, log_file, verbose)
    from dbcan.configs.database_config import DBDownloaderConfig
    from dbcan.core import run_dbCAN_database
    config = create_config(DBDownloaderConfig, **kwargs)
    run_dbCAN_database(config)

@cli.command('CAZyme_annotation')
@logging_options
@general_options
@database_options
@methods_option
@threads_option
@diamond_options
@pyhmmer_dbcan_options
@dbcansub_options
@topology_annotation_options
@click.pass_context
def cazyme_annotation_cmd(ctx, log_level, log_file, verbose, **kwargs):
    """annotate CAZyme using run_dbcan with prokaryotic, metagenomics, and protein sequences."""
    setup_logging(log_level, log_file, verbose)
    _precheck_topology(kwargs)
    from dbcan.configs.signalp_tmhmm_config import SignalPTMHMMConfig
    from dbcan.configs.diamond_config import DiamondCAZyConfig
    from dbcan.configs.pyhmmer_config import PyHMMERDBCANConfig
    from dbcan.configs.pyhmmer_config import DBCANSUBConfig
    from dbcan.configs.base_config import OverviewGeneratorConfig
    from dbcan.configs.base_config import GeneralConfig
    from dbcan.core import run_dbCAN_input_process, run_dbCAN_CAZyme_annotation, run_dbCAN_topology_annotation

    # Step 1: Input processing
    config = create_config(GeneralConfig, **kwargs)
    run_dbCAN_input_process(config)

    # Step 2: CAZyme annotation
    diamond_config = create_config(DiamondCAZyConfig, **kwargs)
    pyhmmer_config = create_config(PyHMMERDBCANConfig, namespace="dbcan", **kwargs)
    dbcansubconfig = create_config(DBCANSUBConfig, namespace="dbsub", **kwargs)
    overviewconfig = create_config(OverviewGeneratorConfig, **kwargs)
    methods_option = kwargs.get('methods')
    run_dbCAN_CAZyme_annotation(diamond_config, pyhmmer_config, dbcansubconfig, overviewconfig, methods_option)

    # Step 3: Topology annotation (as supplement to CAZyme annotation)
    if kwargs.get('run_signalp', False) or kwargs.get('run_deeptmhmm', False):
        signalp_config = create_config(SignalPTMHMMConfig, **kwargs)
        run_dbCAN_topology_annotation(signalp_config)

@cli.command('gff_process')
@logging_options
@database_options
@output_dir_option
@threads_option
@pyhmmer_stp
@pyhmmer_tf
@diamond_tf_options
@diamond_tc_options
@diamond_sulfatase_options
@diamond_peptidase_options
@cgc_gff_option
@click.pass_context
def gff_process_cmd(ctx, log_level, log_file, verbose, **kwargs):
    """
    Generate GFF for CGC identification.
    need --input_gff when --input_raw_data is protein sequence.
    if --input_gff is not provided, will set default <output_dir>/uniInput.gff.

    """
    setup_logging(log_level, log_file, verbose)
    from dbcan.configs.diamond_config import DiamondTFConfig, DiamondTCConfig, DiamondSulfataseConfig, DiamondPeptidaseConfig
    from dbcan.configs.pyhmmer_config import PyHMMERTFConfig, PyHMMERSTPConfig
    from dbcan.configs.base_config import GFFConfig
    from dbcan.core import run_dbCAN_CGCFinder_preprocess

    auto_gff = Path(kwargs['output_dir']).joinpath('uniInput.gff')
    if not kwargs.get('input_gff'):
        kwargs['input_gff'] = str(auto_gff)
        if not kwargs.get('gff_type'):
            kwargs['gff_type'] = 'prodigal'
        logging.info(f"[gff_process] Auto-set input_gff={kwargs['input_gff']} gff_type={kwargs['gff_type']}")
    elif not kwargs.get('gff_type'):
        if Path(kwargs['input_gff']).resolve() == auto_gff.resolve():
            kwargs['gff_type'] = 'prodigal'  # the pyrodigal GFF of prok/meta mode
            logging.info("[gff_process] Defaulting gff_type=prodigal for uniInput.gff")
        else:
            raise click.UsageError(
                f"--gff_type is required with --input_gff. Choose one of: {_gff_type_choices()}"
            )

    # Fail before the TC/TF/STP/sulfatase/peptidase searches if there is no GFF to annotate.
    # gff_process has no --mode option, so a missing <output_dir>/uniInput.gff usually means
    # protein input without --input_gff.
    if not Path(kwargs['input_gff']).is_file():
        raise click.UsageError(
            f"GFF file not found: {kwargs['input_gff']}. For protein input (--mode protein) pass "
            "--input_gff and --gff_type; for prok/meta input run CAZyme_annotation first."
        )

    _resolve_tf_route(kwargs)

    diamond_tc_config = create_config(DiamondTCConfig, namespace="tc", **kwargs)
    diamond_tf_config = create_config(DiamondTFConfig, namespace="tf_diamond", **kwargs)
    pyhmmer_tf_config = create_config(PyHMMERTFConfig, namespace="tf", **kwargs)
    pyhmmer_stp_config = create_config(PyHMMERSTPConfig, namespace="stp", **kwargs)
    diamond_sulfatlas_config = create_config(DiamondSulfataseConfig, namespace="sulfatase", **kwargs)
    diamond_peptidase_config = create_config(DiamondPeptidaseConfig, namespace="peptidase", **kwargs)

    gff_config = create_config(GFFConfig, **kwargs)
    from dbcan.IO.gff_resolver import GffResolutionError
    try:
        run_dbCAN_CGCFinder_preprocess(
            diamond_tc_config,
            diamond_tf_config,
            pyhmmer_tf_config,
            pyhmmer_stp_config,
            diamond_sulfatlas_config,
            diamond_peptidase_config,
            gff_config
        )
    except GffResolutionError as e:
        # a wrong --gff_type / GFF: a clean message and exit 1, no traceback
        raise click.ClickException(f"GFF check failed before the signature searches.\n{e}")

@cli.command('cgc_finder')
@logging_options
@output_dir_option
@cgc_options
@click.pass_context
def cgc_finder_cmd(ctx, log_level, log_file, verbose, **kwargs):
    """identify CAZyme Gene Clusters(CGCs)"""
    setup_logging(log_level, log_file, verbose)
    from dbcan.configs.cgcfinder_config import CGCFinderConfig
    from dbcan.core import run_dbCAN_CGCFinder
    config = create_config(CGCFinderConfig, **kwargs)
    run_dbCAN_CGCFinder(config)


@cli.command('Pfam_null_cgc')
@logging_options
@threads_option
@database_options
@output_dir_option
@pyhmmer_pfam
@click.pass_context
def pfam_null_cgc_cmd(ctx, log_level, log_file, verbose, **kwargs):
    """identify CAZyme Gene Clusters(CGCs)"""
    setup_logging(log_level, log_file, verbose)
    from dbcan.configs.pyhmmer_config import PyHMMERPfamConfig
    from dbcan.core import run_dbCAN_Pfam_null_cgc
    config = create_config(PyHMMERPfamConfig, namespace="pfam", **kwargs)
    run_dbCAN_Pfam_null_cgc(config)


@cli.command('substrate_prediction')
@logging_options
@cgc_substrate_base_options
@cgc_substrate_homology_params_options
@cgc_substrate_dbcan_sub_param_options
@deprecated_input_options
@click.pass_context
def substrate_prediction_cmd(ctx, log_level, log_file, verbose, **kwargs):
    """predict substrate specificities of CAZyme Gene Clusters(CGCs)."""
    setup_logging(log_level, log_file, verbose)
    from dbcan.configs.cgc_substrate_config import CGCSubstrateConfig, SynPlotConfig
    from dbcan.core import run_dbCAN_CGCFinder_substrate, run_dbcan_syn_plot
    # Accepted for compatibility with older command lines; substrate_prediction only reads --output_dir.
    kwargs.pop("input_raw_data", None)
    kwargs.pop("mode", None)
    from dbcan.annotation.cgc_substrate_prediction import parse_extra_pairs
    try:
        parse_extra_pairs(kwargs.get("extra_pair_type"), kwargs.get("extra_pair_type_num"))
    except ValueError as e:
        raise click.BadParameter(str(e), param_hint="'-ept' / '-eptn'")
    cgcsubconfig = create_config(CGCSubstrateConfig, **kwargs)
    run_dbCAN_CGCFinder_substrate(cgcsubconfig)
    synplotconfig = create_config(SynPlotConfig, **kwargs)
    run_dbcan_syn_plot(synplotconfig)



@cli.command('cgc_circle_plot')
@logging_options
@cgc_circle_plot_options
@click.pass_context
def cgc_circle_plot_cmd(ctx, log_level, log_file, verbose, **kwargs):
    """generate circular plots for CAZyme Gene Clusters(CGCs)."""
    setup_logging(log_level, log_file, verbose)
    from dbcan.configs.base_config import CGCPlotConfig
    from dbcan.core import run_dbCAN_cgc_circle
    config = create_config(CGCPlotConfig, **kwargs)
    run_dbCAN_cgc_circle(config)


def _imply_fungi_from_taxon_profile(ctx, merged):
    """Fold the fungi CAZyme profile and the fungi TF-HMM step under one switch.

    ``--dbcan-taxon-profile fungi`` selects the shipped fungi CAZyme cutoff/overlap
    policy for step 1 (CAZyme annotation). Here we also turn on the fungi TF-HMM
    search (step 2, gff_process) so a single flag activates the whole fungi mode,
    mirroring an antiSMASH-style ``--taxon fungi``. An explicit ``--fungi`` or
    ``--no-fungi`` on the command line always wins over this implication.
    """
    if merged.get("taxon_profile_dbcan") != "fungi":
        return
    try:
        from click.core import ParameterSource
        explicit = ctx.get_parameter_source("fungi") is not ParameterSource.DEFAULT
    except Exception:
        explicit = False
    if not explicit:
        merged["fungi"] = True


@cli.command('easy_CGC')
@logging_options
@general_options
@database_options
@methods_option
@threads_option
@diamond_options
@pyhmmer_dbcan_options
@dbcansub_options
@pyhmmer_stp
@pyhmmer_tf
@diamond_tf_options
@diamond_tc_options
@cgc_gff_option
@cgc_options
@click.pass_context
def easy_cgc_cmd(ctx, log_level, log_file, verbose, **kwargs):
    """Perform complete CGC analysis: CAZyme annotation, GFF processing, and CGC identification in one step."""
    setup_logging(log_level, log_file, verbose)
    _require_gff_for_protein_mode(kwargs)
    _precheck_protein_gff(kwargs)
    merged = {
        **kwargs,
        "log_level": log_level,
        "log_file": log_file,
        "verbose": verbose,
    }
    _imply_fungi_from_taxon_profile(ctx, merged)
    from dbcan.core import remove_old_cgc_results
    try:
        # step 1: CAZyme annotation
        click.echo("step 1/3  CAZyme annotation...")
        _invoke_subset(ctx, cazyme_annotation_cmd, merged)
        remove_old_cgc_results(merged['output_dir'])
        # step 2: GFF processing
        click.echo("step 2/3  GFF processing...")
        _invoke_subset(ctx, gff_process_cmd, merged)
        # step 3: CGC identification
        click.echo("step 3/3  CGC identification...")
        _invoke_subset(ctx, cgc_finder_cmd, merged)
        click.echo("CGC analysis completed.")
    except click.ClickException:
        raise
    except Exception as e:
        import traceback
        click.echo(f"error: {str(e)}")
        click.echo(traceback.format_exc())
        ctx.exit(1)


@cli.command('easy_substrate')
@logging_options
@input_options
@cgc_sub_options
@methods_option
@threads_option
@diamond_options
@pyhmmer_dbcan_options
@dbcansub_options
@pyhmmer_stp
@pyhmmer_tf
@diamond_tf_options
@diamond_tc_options
@cgc_gff_option
@cgc_options
@click.pass_context
def easy_substrate_cmd(ctx, log_level, log_file, verbose, **kwargs):
    """Perform complete CGC analysis: CAZyme annotation, GFF processing, CGC identification, and substrate prediction in one step."""
    setup_logging(log_level, log_file, verbose)
    _require_gff_for_protein_mode(kwargs)
    _precheck_protein_gff(kwargs)
    merged = {
        **kwargs,
        "log_level": log_level,
        "log_file": log_file,
        "verbose": verbose,
    }
    _imply_fungi_from_taxon_profile(ctx, merged)
    from dbcan.core import remove_old_cgc_results
    try:
        # step 1: CAZyme annotation
        click.echo("step 1/4  CAZyme annotation...")
        _invoke_subset(ctx, cazyme_annotation_cmd, merged)
        remove_old_cgc_results(merged['output_dir'])

        # step 2: GFF processing
        click.echo("step 2/4  GFF processing...")
        _invoke_subset(ctx, gff_process_cmd, merged)

        # step 3: CGC identification
        click.echo("step 3/4  CGC identification...")
        _invoke_subset(ctx, cgc_finder_cmd, merged)

        # step 4: Substrate prediction
        click.echo("step 4/4  Substrate prediction...")
        _invoke_subset(ctx, substrate_prediction_cmd, merged)


    except click.ClickException:
        raise
    except Exception as e:
        import traceback
        click.echo(f"error: {str(e)}")
        click.echo(traceback.format_exc())
        ctx.exit(1)

    click.echo("CGC substrate analysis completed.")


@cli.command('expression')
@logging_options
@expression_options
@click.pass_context
def expression_cmd(ctx, log_level, log_file, verbose, **kwargs):
    """Quantify expression from BAM/FASTQ, run DESeq2, and optionally plot CGC expression."""
    setup_logging(log_level, log_file, verbose)
    from dbcan.configs.expression_config import ExpressionConfig
    from dbcan.core import run_dbcan_expression

    input_dir = kwargs.get('input_dir') or kwargs.get('i')
    if not kwargs.get('output_dir'):
        kwargs['output_dir'] = f"{input_dir}.expression"
    config = create_config(ExpressionConfig, **kwargs)
    if not kwargs.get('gff'):
        from dbcan.expression.gff_resolve import resolve_expression_gff
        try:
            auto_gff = resolve_expression_gff(config)
            config.gff = auto_gff
            click.echo(f"Auto-selected GFF: {auto_gff}")
        except FileNotFoundError:
            pass
    if not config.reference_fasta and not config.skip_alignment:
        ss_path = config.samplesheet
        from dbcan.expression.samplesheet import load_samplesheet
        sheet = load_samplesheet(ss_path)
        needs_ref = any(s.has_fastq and not s.has_bam for s in sheet)
        if needs_ref:
            raise click.UsageError("--reference-fasta is required when samplesheet has FASTQ without BAM")
    try:
        run_dbcan_expression(config)
        click.echo(f"Expression analysis completed: {config.output_dir}")
    except Exception as e:
        import traceback
        click.echo(f"error: {str(e)}")
        click.echo(traceback.format_exc())
        ctx.exit(1)


if __name__ == "__main__":
    cli()
