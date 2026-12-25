from pathlib import Path

# root path of the package
TEST_ROOT = Path(__file__).parent

# common input files
INPUT_PROTEIN_NAME = "uniInput.faa"
INPUT_PRODIGAL_GFF_NAME = "uniInput.gff"
NULL_PROTEIN_FILE = "null_proteins.faa"

# common output files (shared across modules)
OVERVIEW_FILE = "overview.tsv"
CGC_GFF_FILE = "cgc.gff"
CGC_RESULT_FILE = "cgc_standard_out.tsv"


# module specific output files
DBCAN_HMM_RESULT_FILE = "dbCAN_hmm_results.tsv"
DBCAN_SUB_HMM_RAW_FILE = "dbCANsub_hmm_raw.tsv"
DBCAN_SUB_HMM_RESULT_FILE = "dbCANsub_hmm_results.tsv"
TF_HMM_RESULT_FILE = "TF_hmm_results.tsv"
STP_HMM_RESULT_FILE = "STP_hmm_results.tsv"
PFAM_HMM_RESULT_FILE = "Pfam_hmm_results.tsv"
CAZY_DIAMOND_OUTPUT = "diamond.out"
TCDB_DIAMOND_OUTPUT = "diamond.out.tc"
SULFATLAS_DIAMOND_OUTPUT = "diamond.out.sulfatase"
PEPTIDASE_DIAMOND_OUTPUT = "diamond.out.peptidase"
TF_DIAMOND_OUTPUT = "diamond.out.tf"



#substrate output
CGC_SUB_PREDICTION_FILE = "substrate_prediction.tsv"
PUL_DIAMOND_FILE = "PUL_blast.out"
CGC_FAA_FILE = "CGC.faa"
PUL_DIAMOND_DB = "PUL.dmnd"
PUL_EXCEL_FILE = "dbCAN-PUL.xlsx"
CAZYME_FAA_FILE = "CAZyme.faa"
PUL_FAA_FILE = "PUL.faa"


# gene annotation related constants
CONTIG_ID_COLUMN = "Contig ID"
PROTEIN_ID_COLUMN = "Protein_ID"
CGC_ANNOTATION_COLUMN = "CGC_annotation"
START_COLUMN = "start"
END_COLUMN = "end"
STRAND_COLUMN = "strand"
ATTRIBUTES_COLUMN = "attributes"
GFF_COLUMNS = ["Contig ID", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]




# general CGC fields
CGC_ID_FIELD = "CGC#"
CGC_PROTEIN_ID_FIELD = "Protein ID"
GENE_TYPE_FIELD = "Gene Type"
GENE_START_FIELD = "Gene Start"
GENE_STOP_FIELD = "Gene Stop"
GENE_STRAND_FIELD = "Gene Strand"
GENE_ANNOTATION_FIELD = "Gene Annotation"

#plot for CGCs
# The ONE gene-type palette used by every dbCAN figure (circle/overview, CGC map, coverage,
# synteny). Do not copy these values elsewhere: import this dict.
CGC_FEATURE_LEGEND = ['CAZyme', 'TC', 'TF', 'STP', 'Peptidase', 'Sulfatase']
CGC_FEATURE_COLORS = {
    "CAZyme": "#E67E22",      # orange
    "TC": "#2ECC71",          # green
    "TF": "#9B59B6",          # purple
    "STP": "#F1C40F",         # golden yellow
    "Peptidase": "#16A085",   # greenish
    "Sulfatase": "#010E1B",   # dark blue
    "Other": "#95A5A6"      # light gray
}
GENE_LABEL_COLOR = list(CGC_FEATURE_COLORS.values())
GENE_LABELS = list(CGC_FEATURE_COLORS.keys())

# Gene Type priority for a gene with several signature roles (lower = wins). Used by
# CGCFinder for the "Gene Type" column and by the plots to pick the single fill colour.
CGC_GENE_TYPE_PRIORITY = {'CAZyme': 0, 'TC': 1, 'TF': 2, 'STP': 3, 'Sulfatase': 4, 'Peptidase': 5}
# Spellings of the signature types found in cgc.gff / cgc_standard_out.tsv and in the
# dbCAN-PUL reference gffs (SULFATLAS, PEPTIDASE), mapped to the palette keys.
CGC_QUERY_TC_LEVELS = 3   # TC IDs in CGC.faa / PUL_blast.out query IDs: 1.A.1.1.3 -> 1.A.1
CGC_OTHER_GENE_TYPE = "Other"   # genes without a signature role (null, tRNA, ...)
CGC_GENE_TYPE_ALIASES = {
    "cazyme": "CAZyme", "tc": "TC", "tf": "TF", "stp": "STP",
    "sulfatase": "Sulfatase", "sulfatlas": "Sulfatase",
    "peptidase": "Peptidase",
}

# common label for different feature types
CAZYME = "CAZyme"
TC = "TC"
TF = "TF"
STP = "STP"
PUL = "PUL"
NULL = "null"
PEPTIDASE = "Peptidase"
SULFATASE = "Sulfatase"

# A whole CAZy family/subfamily token in a '|' separated CAZy DIAMOND header, e.g. GH13 or GH13_6.
# Anchored at both ends so that GenBank accessions such as AAK49401.1 or CEA12345.1 do not match.
CAZY_FAMILY_TOKEN_PATTERN = r"^(?:GH|GT|PL|CE|AA|CBM)\d+(?:_\d+)?$"

# Input processing
# --mode protein: stop symbols removed at the end / replaced inside protein sequences
PROTEIN_STOP_CHARS = "*."
PROTEIN_UNKNOWN_AA = "X"
# --mode prok/meta: warn when pyrodigal proteins look like a eukaryotic genome split at introns
# (median protein length below EUK_WARN_MEDIAN_AA and more than EUK_WARN_SHORT_FRACTION of the
# proteins shorter than EUK_WARN_SHORT_AA; complete genes only, at least EUK_WARN_MIN_GENES).
EUK_WARN_MIN_GENES = 200
EUK_WARN_MEDIAN_AA = 150
EUK_WARN_SHORT_AA = 100
EUK_WARN_SHORT_FRACTION = 0.30



# Input/Output file names

GFF_CGC_SIG_FILE = "total_cgc_info.tsv"
GFF_TEMP_SUFFIX = ".temp"
# A result table is written under this extra suffix and renamed when complete, so that a killed run
# does not leave a cut table under the final name
PARTIAL_SUFFIX = ".partial"

# Column names and indices
GFF_PROTEIN_ID_COL = "protein_id"
GFF_CAZYME_COL = "CAZyme"
GFF_GENE_ID_COL = "Gene ID"
GFF_TOOLS_COUNT_COL = "#ofTools"
GFF_RECOMMEND_RESULTS_COL = "Recommend Results"
GFF_CGC_ANNOTATION_COL = 'CGC_annotation'
GFF_FUNCTION_ANNOTATION_COL = "function_annotation"
GFF_TYPE_COL = "type"
GFF_CGC_SIG_COLUMNS = [0, 2, 11]
GFF_MIN_TOOL_COUNT = 2

# Annotation prefixes and defaults
GFF_CAZYME_PREFIX = 'CAZyme|'
GFF_OTHER_PREFIX = "Other|"
GFF_NULL_ANNOTATION = 'null'
GFF_UNKNOWN_ANNOTATION = "unknown"
GFF_NA_PROTEIN_ID = "NA"

# GFF feature types
GFF_GENE_FEATURE = "gene"
GFF_MRNA_FEATURE = "mRNA"
GFF_CDS_FEATURE = "CDS"

# GFF format types
GFF_FORMAT_NCBI_EUK = "NCBI_euk"
GFF_FORMAT_NCBI_PROK = "NCBI_prok"
GFF_FORMAT_JGI = "JGI"
GFF_FORMAT_PRODIGAL = "prodigal"
# Eukaryotic annotation pipelines (gene -> transcript -> CDS), read by dbcan.IO.gff_resolver
GFF_FORMAT_FUNANNOTATE = "funannotate"
GFF_FORMAT_BRAKER = "BRAKER"
GFF_FORMAT_GFF3 = "GFF3"
GFF_FORMAT_GTF = "GTF"
GFF_LEGACY_FORMATS = (GFF_FORMAT_PRODIGAL, GFF_FORMAT_NCBI_PROK, GFF_FORMAT_NCBI_EUK, GFF_FORMAT_JGI)
GFF_RESOLVER_FORMATS = (GFF_FORMAT_FUNANNOTATE, GFF_FORMAT_BRAKER, GFF_FORMAT_GFF3, GFF_FORMAT_GTF)
GFF_FORMAT_CHOICES = GFF_LEGACY_FORMATS + GFF_RESOLVER_FORMATS

# gene -> protein resolution report (gff_process / easy_* with --input_gff)
GFF_RESOLUTION_FILE = "gff_resolution.tsv"
GFF_MIN_MATCH_DEFAULT = 0.9

# GFF attribute names
GFF_PROTEIN_ID_ATTR_NCBI = "protein_id"
GFF_NAME_ATTR = "Name"
GFF_ID_ATTR_PRODIGAL = "ID"
GFF_JGI_PROTEIN_ID_ATTR = "proteinId"

################################################################################################




__all__ = [name for name in globals() if name.isupper()]
