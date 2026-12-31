from fastapi import FastAPI, UploadFile, File, BackgroundTasks, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, FileResponse, HTMLResponse
from pydantic import BaseModel
from concurrent.futures import ThreadPoolExecutor
import subprocess, os, sys, uuid, json, threading, time, shutil, re, queue
from typing import Dict, List, Optional

# Ensure backend/ directory is on sys.path so local modules (license, updater, etc.) can be imported
sys.path.insert(0, os.path.dirname(__file__))

try:
    import psutil
    HAS_PSUTIL = True
except ImportError:
    HAS_PSUTIL = False
from pathlib import Path
import hashlib as _hashlib

# ── Integrity check: hash license.py at startup ───────────────────────────────
_BACKEND_DIR = Path(__file__).parent
_LICENSE_FILE = _BACKEND_DIR / "license.py"
_LICENSE_HASH_AT_STARTUP: str = ""

def _compute_file_hash(path: Path) -> str:
    try:
        return _hashlib.sha256(path.read_bytes()).hexdigest()
    except Exception:
        return ""

if _LICENSE_FILE.exists():
    _LICENSE_HASH_AT_STARTUP = _compute_file_hash(_LICENSE_FILE)

def _integrity_ok() -> bool:
    """Return False if license.py was modified after the server started."""
    if not _LICENSE_HASH_AT_STARTUP:
        return True  # Can't check → allow (first boot)
    current = _compute_file_hash(_LICENSE_FILE)
    return current == _LICENSE_HASH_AT_STARTUP

app = FastAPI(title="16S/12S Analysis API")
app.add_middleware(
    CORSMiddleware,
    allow_origins=[
        "http://localhost:3000",
        "http://localhost:5173",
        "http://localhost:4173",
        "http://127.0.0.1:3000",
        "http://127.0.0.1:5173",
    ],
    allow_origin_regex=r"http://localhost:\d+",   # allow any localhost port
    allow_credentials=True, allow_methods=["*"], allow_headers=["*"],
)

# LAN server mode (v2.57): login + /server/* endpoints. Off unless backend/server/server.json turns it on;
# then every request except the console page / login / launcher pre-checks needs a session.
import server_routes as _srv                       # noqa: E402
import server_auth as _srv_auth                    # noqa: E402
app.middleware("http")(_srv.auth_middleware)
app.include_router(_srv.bind(sys.modules[__name__]))

BASE_DIR      = Path(__file__).parent
UPLOAD_DIR    = BASE_DIR / "uploads"
RESULTS_DIR   = BASE_DIR / "results"
R_SCRIPTS_DIR = BASE_DIR / "r_scripts"
JOBS_FILE     = BASE_DIR / "jobs_history.json"   # ← persistent storage
UPLOAD_DIR.mkdir(exist_ok=True)
RESULTS_DIR.mkdir(exist_ok=True)


def job_in(job_id: str) -> Path:
    """Where this job's uploaded files are. Normally uploads/<id>, but a job whose
    files were moved to a backup drive carries 'input_dir' and lives there — see
    job_archive.py. Every reader of a FINISHED job goes through this, which is
    what lets an archived job still build a report."""
    return Path((jobs.get(job_id) or {}).get("input_dir") or str(UPLOAD_DIR / job_id))


def job_out(job_id: str) -> Path:
    """Where this job's results are: results/<id>, or the backup drive."""
    return Path((jobs.get(job_id) or {}).get("output_dir") or str(RESULTS_DIR / job_id))

# ── Job store + thread pool ───────────────────────────────────────────────────
jobs: dict = {}
jobs_lock = threading.Lock()
# log_queues for async SSE streaming (used by qiime2_pipeline)
log_queues: dict = {}
# The queue (job_gate.JobGate) decides who runs and when: "Jobs at once" slots (default 1),
# a pause between jobs (default 3 min), an order the Queue page can change, and jobs that
# must run alone (a shotgun run with the HUMAnN function profile). The
# executor only provides the threads that wait their turn; its size is not a limit.
QUEUE_CFG = BASE_DIR / "queue_config.json"


def _load_queue_cfg() -> dict:
    cfg = {"max_workers": int(os.getenv("MAX_WORKERS", "1")), "pause_minutes": 3.0}
    try:
        saved = json.loads(QUEUE_CFG.read_text())
        cfg.update({k: saved[k] for k in cfg if k in saved})
    except Exception:
        pass
    cfg["max_workers"] = max(1, min(int(cfg["max_workers"]), 16))
    cfg["pause_minutes"] = max(0.0, min(float(cfg["pause_minutes"]), 120.0))
    return cfg


def _save_queue_cfg(cfg: dict) -> None:
    try:
        QUEUE_CFG.write_text(json.dumps(cfg, indent=1))
    except Exception as e:
        print(f"[queue] could not save {QUEUE_CFG}: {e}")


_QCFG = _load_queue_cfg()
MAX_WORKERS = _QCFG["max_workers"]
QUEUE_THREADS = 64
executor    = ThreadPoolExecutor(max_workers=QUEUE_THREADS)
from job_gate import JobGate
GATE = JobGate(slots=MAX_WORKERS, pause=60 * _QCFG["pause_minutes"])

# ── psutil Process cache (keeps objects alive between polls so cpu_percent works) ──
_proc_cache: dict[int, "psutil.Process"] = {}  # pid → Process

# Warm up system-wide cpu_percent baseline so the first real reading is accurate
if HAS_PSUTIL:
    try:
        import psutil as _ps_init
        _ps_init.cpu_percent(interval=None)
    except Exception:
        pass

# ── Persist helpers ───────────────────────────────────────────────────────────
def load_jobs():
    """Load job history from disk on startup."""
    global jobs
    if JOBS_FILE.exists():
        try:
            with open(JOBS_FILE, "r") as f:
                loaded = json.load(f)
            # A job that was running when the server stopped is lost; one still waiting in
            # the queue goes back in line (_requeue_waiting, at startup).
            for j in loaded.values():
                if j.get("status") == "running":
                    j["status"]     = "error"
                    j["error"]      = "Server restarted while job was running"
                    j["step_label"] = "Interrupted (server restart)"
                elif j.get("status") == "queued":
                    j["step_label"] = "Back in the queue after a server restart"
            jobs = loaded
            print(f"[history] Loaded {len(jobs)} jobs from disk.")
        except Exception as e:
            print(f"[history] Could not load jobs: {e}")

def save_jobs():
    """Persist current jobs dict to disk."""
    try:
        snapshot = {}
        for jid, j in jobs.items():
            snapshot[jid] = {k: v for k, v in j.items() if k != "log_lines"}
        # temp file + rename: a save cut off half-way (crash, restart after an update) never leaves a
        # truncated history that would load as empty and then be saved over
        tmp = str(JOBS_FILE) + ".tmp"
        with open(tmp, "w") as f:
            json.dump(snapshot, f, indent=2)
        os.replace(tmp, JOBS_FILE)
    except Exception as e:
        print(f"[history] Save failed: {e}")

# Load on startup
load_jobs()

# ── Params schema ─────────────────────────────────────────────────────────────
class MetaRow(BaseModel):
    sampleId:    str = ""
    group:       str = ""
    description: str = ""
    model_config = {"extra": "allow"}   # accept custom columns

class RunParams(BaseModel):
    job_name:      str   = ""
    # --- Marker / pipeline type ---
    # 16S, 12S   → dada2_pipeline.R
    # ITS1, ITS2 → its_pipeline.R
    # COX1       → cox1_pipeline.R
    # 18S-nema   → dada2_pipeline.R with nema_db
    # PacBio     → pacbio_pipeline.R
    # ONT-16S    → emu_pipeline.py  (Oxford Nanopore, Emu)
    marker:        str   = "16S"
    # --- 16S / 12S / nema params ---
    # 12S runs cover both vertebrate mitochondrial markers: CytB rides on the 12S
    # entitlement (license.py is integrity-checked and lists 12S, not CytB).
    mito_gene:          str   = "12S"     # "12S" or "CYTB" — picks the reference
    # BLAST naming (blast_taxonomy.py) for 12S / CytB fish eDNA
    tax_method:         str   = "dada2"   # dada2 | blast | both (blast names, DADA2 kept beside)
    blast_limit:        str   = "fish"    # fish (txid7898) | vertebrates (txid7742) | all
    blast_ncbi:         bool  = True      # check every ASV against NCBI nt (remote BLAST)
    blast_id:           str   = "98.5,95,90,85,80"   # % identity: species,genus,family,order,class
    # ITS Illumina naming: UNITE (fungi) or NCBI GenBank nt by BLASTn + LCA (ncbi_lca.py), for ITS of
    # other organisms (coral ITS2 eDNA, DiBattista et al. 2025)
    its_tax:            str   = "unite"   # unite | ncbi_lca
    lca_identity:       float = 90.0      # % identity a hit needs
    lca_coverage:       float = 100.0     # % of the ASV the hit must cover
    lca_hits:           int   = 10        # top NCBI hits the LCA looks at
    its_min_len:        int   = 50        # ITS Illumina: filterAndTrim minLen
    merge_overlap:      int   = 12        # ITS Illumina: mergePairs minOverlap (maxMismatch 0)
    truncLen_F:    int   = 240
    truncLen_R:    int   = 200
    maxEE_F:       float = 2.0
    maxEE_R:       float = 2.0
    trimLeft_F:    int   = 0
    trimLeft_R:    int   = 0
    nbases:        float = 1e8
    pool:          str   = "FALSE"
    chimeraMethod: str   = "consensus"
    taxDatabase:   str   = "SILVA"      # replaced by the label of the file that runs
    dbPath:        str   = ""
    minBoot:       int   = 50
    topN:          int   = 30
    metadata:      list[MetaRow] = []
    # --- ITS params ---
    its_region:    str   = "ITS1"   # ITS1 or ITS2
    primer_f:           str   = ""    # forward primer (blank = skip cutadapt)
    primer_r:           str   = ""    # reverse primer
    discardUntrimmed:   bool  = False # discard reads where primer not found
    cutadaptErrorRate:  float = 0.1  # -e  fraction mismatches allowed
    cutadaptOverlap:    int   = 3    # -O  minimum overlap bases
    # --- COX1 params ---
    truncLen_cox1_f: int   = 230
    # "F/R/primer_f/primer_r" the form judged on every sample before Start and the user went ahead with
    truncLenChecked: str   = ""
    truncLen_cox1_r: int   = 200
    codon_table:     int   = 5      # 5=invertebrate mt, 2=vertebrate mt
    cox1_min_len:    int   = 300
    cox1_max_len:    int   = 330
    run_lulu:        bool  = True
    # --- PacBio params ---
    pb_min_len:    int   = 1000
    pb_max_len:    int   = 1600
    pb_maxEE:      float = 3.0
    pb_region:     str   = "V1-V9"
    # --- ONT params ---
    ont_region:        str   = "V1-V9"   # V1-V9 or V7-V8 etc.
    ont_min_abundance: float = 0.0001    # Emu min abundance threshold
    ont_db_path:       str   = ""        # path to Emu database directory
    # --- ONT-WGS (bacterial isolate genomes) → ont_wgs_pipeline.py ---
    wgs_min_read_len:     int   = 1000     # drop reads shorter than this (bp)
    wgs_min_read_q:       float = 10.0     # drop reads with mean Q below this
    wgs_genome_size:      str   = "auto"   # e.g. "5m"; auto = 5 Mb working estimate
    wgs_asm_coverage:     int   = 100      # Flye --asm-coverage (0 = use all reads)
    wgs_read_type:        str   = "auto"   # auto | nano-hq | nano-raw | pacbio-hifi | pacbio-raw
    wgs_short_min_len:    int   = 50       # Illumina: fastp, shortest read kept
    wgs_short_min_q:      int   = 20       # Illumina: fastp sliding-window mean quality
    wgs_min_contig:       int   = 500      # Illumina-only: shortest SPAdes contig kept
    wgs_short_polish:     bool  = True     # hybrid: Polypolish + Pypolca with the Illumina reads
    wgs_assembler:        str   = "default"  # default | unicycler | both (bacteria, Illumina-only / hybrid) — v2.58
    wgs_kingdom:          str   = "bacteria"  # bacteria | fungi (ITS + type material, BUSCO, AUGUSTUS)
    wgs_busco_lineage:    str   = "fungi"  # fungi: compleasm / BUSCO lineage
    wgs_augustus_species: str   = "auto"   # fungi: AUGUSTUS model; auto = from the genus
    wgs_medaka_model:     str   = "auto"   # auto = taken from the read headers
    wgs_medaka_bacteria:  bool  = True     # bacterial methylation-aware model
    wgs_skip_medaka:      bool  = False
    wgs_verify_ani:       bool  = True     # skani vs the closest reference (needs internet)
    wgs_run_amr:          bool  = True     # AMRFinderPlus
    wgs_run_vf:           bool  = True     # abricate + VFDB
    wgs_run_mobsuite:     bool  = True     # MOB-suite plasmid reconstruction
    wgs_run_checkm2:      bool  = True     # completeness / contamination
    wgs_run_annotation:   bool  = True     # Bakta
    wgs_db_16s:           str   = ""       # 16S reference (Emu dir or SILVA trainset)
    wgs_keep_intermediate: bool = False
    wgs_run_typestrain:   bool  = True     # TYGS/JSpecies-style type-strain comparison
    wgs_run_anib:         bool  = True     # ANIb + ANIm + TETRA (else skani only)
    wgs_run_tree:         bool  = True     # genome tree + 16S tree
    wgs_run_mapping:      bool  = True     # reads/assembly vs closest reference
    wgs_run_readtax:      bool  = True     # Kraken2+Bracken / Centrifuger / GOTTCHA2 on the reads
    wgs_ts_max:           int   = 10       # type strains compared / shown in trees
    wgs_core_max:         int   = 20       # genomes in the core-gene tree (autoMLST-style 15-20)
    wgs_cgview_modes:     str   = "cog,genes"  # CGView maps: COG categories and / or the annotated genes
    wgs_keep_bam:         bool  = False    # deliver the reads-vs-reference BAM
    wgs_sample_names:     dict  = {}       # {group key: sample name} from the UI
    wgs_input_type:       str   = "auto"   # auto | reads | assembly (one genome FASTA per sample)
    wgs_run_card:         bool  = True     # CARD resistance genes (abricate)
    wgs_run_mlst_tree:    bool  = True     # 7-gene MLST tree (closest PubMLST STs, IQ-TREE)
    wgs_run_core_tree:    bool  = True     # autoMLST-style core-gene tree (BUSCO markers, IQ-TREE)
    wgs_tree_scope:       str   = "sample" # MLST / core-gene tree: sample (one each) | together (v2.68)
    wgs_map_ref:          str   = "auto"   # mapping reference: auto | accession | FASTA | S1=ACC;S2=ACC (v2.70)
    wgs_annotator:        str   = "bakta"  # genome annotation: bakta | prokka | both (v2.73)
    wgs_run_cog:          bool  = True     # COG functional categories (COGclassifier) — colours the map
    wgs_run_cgview:       bool  = True     # CGView circular genome map
    wgs_map_genes:        str   = "card"   # the gene source marked on the map: card | amr | vf | all (v2.81)
    wgs_ref_genomes:      str   = ""       # the customer's own reference genomes for the trees (v2.81)
    wgs_run_serovar:      bool  = True     # Salmonella serovar: SISTR + SeqSero2 (v2.81)
    wgs_run_colistin:     bool  = True     # colistin genes: mgrB, phoP, phoQ, pmrA, pmrB (v2.82)
    wgs_colistin_refs:    str   = ""       # their reference strain(s); blank = K. pneumoniae / type strain
    wgs_provean_db:       str   = ""       # BLAST protein database for PROVEAN scores (v2.82)
    # --- Functional prediction ---
    run_tax4fun:   bool  = False
    run_picrust2:  bool  = False
    # --- Sequencer type (for 16S/12S pipelines) ---
    sequencerType: str   = "illumina"   # illumina | ont | qiime2_vsearch
    # --- VSEARCH OTU clustering identity, used when sequencerType == "qiime2_vsearch" ---
    otuSimilarity: float = 0.97
    # Merge UNOISE OTUs within this identity (e.g. 0.97) — nanopore near-copies; 0 = off
    otuMergeId:    float = 0.0
    # BLAST the OTUs the reference left unassigned against NCBI nt (VSEARCH runs; internet).
    # Off unless ticked: it sends the customer's sequences to NCBI.
    ncbiUnassigned: bool = False
    # --- VSEARCH UNOISE denoising params (qiime2_vsearch only). minsize=8 is the
    # standard USEARCH/UNOISE3 SOP default; lower it (e.g. 2-4) to retain more
    # low-abundance real variants as their own OTUs if the resulting OTU count
    # looks too low vs. a reference pipeline on the same samples — see
    # qiime2_vsearch_pipeline.py's cluster_otus() for the full rationale. ---
    otuUnoiseAlpha:   float = 2.0
    otuUnoiseMinsize: int   = 8
    # --- ONT long-read filtering for DADA2 (used when sequencerType == "ont") ---
    # DADA2 was built for short, high-accuracy Illumina reads with a hard truncLen.
    # ONT reads vary in length and have far higher (mostly indel) error rates, so
    # instead of truncLen we filter by length range; BAND_SIZE/HOMOPOLYMER_GAP_PENALTY
    # in the R script's dada() call compensate for indel-heavy errors at denoising time.
    ontMinLen: int = 300   # minimum read length to keep (bp)
    ontMaxLen: int = 600   # maximum read length to keep (bp)
    # --- Manual sample↔file pairing (overrides filename auto-detection) ---
    # Each entry: {"sample": "AC", "file1": "AC_1.fastq.gz", "file2": "AC_2.fastq.gz"}
    # file2 blank/omitted → that sample is treated as single-end/long-read.
    # If any entry has a non-empty file2, ALL entries must (fully paired job).
    sampleFileMap: list[dict] = []
    # Long-PCR / PopGen name their samples from the files: {that name: the name to use} (run_names.py)
    sampleRenames: dict = {}
    # --- Custom classifier (QIIME2) ---
    customClassifierMode: str   = "default"  # default | train | upload
    customClassifierPath: str   = ""          # path to .qza (upload mode)
    trainAmpliconMinLen:  int   = 200         # min len for extract-reads (train mode)
    trainAmpliconMaxLen:  int   = 600         # max len for extract-reads (train mode)
    # --- CPU threads (applies to all pipelines) ---
    nThreads:      int   = 4
    ont_chimera:   bool  = False   # ONT-16S: reference-based chimera removal (off by default)
    ont_parallel:  int   = 0       # ONT-16S: Emu samples at once (0 = from CPU count and free memory)
    # MaAsLin 3 (multivariable differential abundance) — runs when metadata has a
    # variable with replicated levels. Empty fixed = every usable metadata column.
    run_fastqc:        bool = False   # also run FastQC + MultiQC when installed (read_qc.py always runs)
    run_maaslin3:      bool = True
    maaslin_fixed:     str  = ""     # "group,age"
    maaslin_random:    str  = ""     # "subject"  (repeated measures)
    maaslin_reference: str  = ""     # "group,Control;site,North"
    maaslin_rank:      str  = "Genus"
    # --- Shared db paths override ---
    db_paths_json: str   = ""
    # --- Read orientation repair (paired-end DADA2 only) ---
    # Some libraries carry a large fraction of read pairs in the opposite
    # orientation (R1 starting at the reverse primer). DADA2 cannot merge
    # those and cutadapt only searches one fixed orientation, so they are
    # silently lost at the merge step. "auto" checks a subsample and only
    # reorients when it actually finds mixed orientation.
    reorient:           str   = "auto"    # auto | TRUE | FALSE
    reorientAmbiguous:  str   = "keep"    # keep | drop
    reorientMinPct:     float = 5.0       # auto-mode trigger threshold (%)
    # --- Off-target / host contamination ---
    offtargetWarnPct:   float = 20.0      # warn at/above this % of reads
    filterOfftarget:    bool  = False     # drop Eukaryota/Mitochondria/Chloroplast ASVs
    # --- Negative-control decontamination ---
    decontam:           str   = "none"    # none | prevalence
    decontamThreshold:  float = 0.1
    controlSamples:     list[str] = []    # sample IDs that are blanks/negative controls
    mockSamples:        list[str] = []    # sample IDs that are mock communities (positive controls)
    mockStandard:       str   = "zymo_d6300"   # controls.STANDARDS key for the mock samples
    # --- Sanger identification / phylogeny, marker "SANGER" → sanger_pipeline.py ---
    sanger_blast:         str   = "web:core_nt"  # web:<NCBI db> | local:<db or FASTA> | none
    sanger_target:        str   = ""        # locus when neither file names nor the form say (e.g. "16S rRNA")
    sanger_accessions:    str   = ""        # reference accessions for the trees: "A, B" or "rbcL: A, B; matK: C"
    sanger_outgroup:      str   = ""        # outgroup accession(s), same syntax
    sanger_keep_uncultured: bool = False    # identification may use uncultured / environmental hits
    sanger_tree:          bool  = True
    sanger_tree_scope:    str   = "sample"  # sample (one tree each — the customer report) | locus
    sanger_tree_refs:     int   = 18        # BLAST references per tree (at most)
    sanger_tree_per_species: int = 1        # BLAST references of one species (more: strains of the samples' species)
    sanger_req_min_cov:   float = 20        # % of the sample region a requested accession must cover (BLAST ones: 70)
    sanger_blast_refs:    bool  = True      # off = trees from the requested accessions only
    sanger_min_length:    int   = 200       # bp after end trimming
    sanger_min_q:         int   = 20        # mean quality after trimming
    sanger_species_identity: float = 0      # 0 = locus default (16S 98.65, ITS 98.41, else 99)
    sanger_samples:       list  = []        # the sample table edited in the app [{key, sample, locus, F, R}]
    # --- ONT long-PCR target sequencing, marker "ONT-LPCR" → longpcr_pipeline.py (v2.69) ---
    lpcr_variant_mode:    str   = "consensus"  # consensus (own consensus) | reference (wild type) | both
    lpcr_references:      str   = ""        # the sequence itself (ref_text.py), accessions 'ACC, ACC' or 'Sample=ACC; …' (+ a *ref*.fasta in the upload)
    lpcr_depth:           float = 100       # x — PASS when the target's mean depth reaches it
    lpcr_min_q:           float = 10        # mean read quality of the target reads
    lpcr_medaka:          str   = "auto"    # auto | on | off — medaka polishing of the consensus
    lpcr_min_depth:       int   = 20        # high-confidence alleles: depth
    lpcr_min_alt:         int   = 5         #   ALT reads
    lpcr_min_af:          float = 10        #   ALT_AF (%)
    lpcr_indel_min_af:    float = 20        #   ALT_AF of insertions / deletions (%)
    lpcr_hp_max:          int   = 5         #   indels in homopolymer runs this long are flagged, not called
    lpcr_group_id:        float = 0.96      # vsearch identity for sequence groups
    # CRISPR/Cas editing at the cut site (v2.74) — needs the unedited (wild-type) sequence as reference
    lpcr_read_type:       str   = "auto"    # auto | ont | short (Illumina / MGI paired-end, R1 + R2 = one sample)
    lpcr_crispr:          str   = "auto"    # auto (on when a guide or a region is given) | on | off
    lpcr_guide:           str   = ""        # protospacer 20 nt, or 'Sample=ACGT…; Sample=ACGT…'
    lpcr_pam:             str   = "NGG"     # PAM beside the protospacer
    lpcr_pam_side:        str   = "3prime"  # 3prime = Cas9 (PAM after), 5prime = Cas12a (PAM before)
    lpcr_cut_offset:      int   = 3         # blunt cut this many bp 5' of the PAM (SpCas9)
    lpcr_window:          int   = 10        # quantification window: ± bp around the cut
    lpcr_sub_min_q:       Optional[int] = 30       # short reads: base quality a substitution needs (0 = every base)
    lpcr_region:          str   = ""        # no guide: reference region '160-180' (1-based) or 'S1=160-180; …'
    lpcr_control:         str   = ""        # unedited control sample name(s); empty = found by name
    # --- Shotgun metagenome, marker "SHOTGUN" → shotgun_pipeline.py (back in v2.80.0) ---
    sg_platform:        str   = "illumina"  # illumina (paired) | ont
    sg_kraken_db:       str   = ""          # the Kraken 2 index folder; empty = kraken2_db of db_paths.json
    sg_host:            str   = "none"      # none | human | mouse | a host FASTA path
    sg_confidence:      float = 0.0         # Kraken 2 confidence (0–1)
    sg_bracken_level:   str   = "S"         # S = species, G = genus
    sg_bracken_threshold: int = 10          # reads a taxon needs before Bracken keeps it
    sg_min_len:         int   = 500         # ONT only: minimum read length
    sg_min_q:           float = 10          # ONT only: minimum mean read quality
    sg_min_abundance:   float = 0.01        # % of a sample below which a species is dropped
    sg_memory_mapping:  bool  = False       # index larger than the RAM: Kraken 2 on the part the reads need (kraken_big_index.py)
    sg_amr:             bool  = True        # read-based resistome (AMRFinderPlus reference genes)
    sg_amr_min_identity: float = 0          # 0 = AMRFinderPlus's own cut-off per gene
    sg_amr_min_breadth: float = 60          # % of the gene a read set must cover before it is reported
    sg_func:            bool  = False       # HUMAnN function profile (slow, ~25 GB — the run gets the machine)
    sg_func_panels:     str   = "gut,food,environment"
    sg_mags:            bool  = False       # assemble and bin genomes (slow)
    sg_mag_min_contig:  int   = 1500
    sg_mag_polish:      bool  = False       # ONT: polish each bin with medaka
    # --- Population genomics (SNP), marker "POPGEN" → popgen_pipeline.py ---
    pg_reference:       str   = ""        # FASTA path, a name in databases/popgen_refs/, or NCBI accession GCA_/GCF_
    pg_library:         str   = "wgs"       # wgs | ddrad (RAD-seq / GBS: no duplicate marking)
    pg_aligner:         str   = "auto"    # auto | bwa-mem2 | bwa
    pg_ploidy:          int   = 2
    pg_caller:          str   = "bcftools"  # bcftools | gatk
    pg_qual:            float = 30
    pg_min_dp:          float = 5         # mean genotype depth per site
    pg_max_dp:          float = 0         # 0 = no upper limit
    pg_max_missing:     float = 0.2
    pg_maf:             float = 0.05
    pg_ld_window:       int   = 50
    pg_ld_step:         int   = 5
    pg_ld_r2:           float = 0.2
    pg_pop_col:         str   = "group"   # metadata column holding each sample's population
    pg_tree:            bool  = True
    pg_bootstrap:       int   = 1000
    pg_k_min:           int   = 2
    pg_k_max:           int   = 10
    pg_structure:       bool  = True
    pg_structure_snps:  int   = 5000
    pg_structure_reps:  int   = 3
    pg_structure_burnin: int  = 10000
    pg_structure_mcmc:  int   = 20000
    pg_parallel:        int   = 0         # samples mapped at once (0 = threads / 4)

class WorkerConfig(BaseModel):
    max_workers: int = 1
    pause_minutes: Optional[float] = None


class QueueMove(BaseModel):
    job_id: str
    to: int                       # 1 = next to run

# ── License endpoints ─────────────────────────────────────────────────────────
# Every pipeline license.py knows is listed. Shotgun was filtered out here between v2.46.0 and
# v2.80.0, while the pipeline was out of the app; it is back, and license.py was never edited, so a
# key issued in that time still decodes exactly as it did — bit 9 has never moved.
_REMOVED_PIPELINES: set = set()


def _drop_removed(d):
    if isinstance(d, dict) and isinstance(d.get("pipelines"), list) and _REMOVED_PIPELINES:
        d = dict(d, pipelines=[x for x in d["pipelines"] if x not in _REMOVED_PIPELINES])
    return d


try:
    from license import check_license, activate_license, deactivate_license, get_machine_id as _get_mid

    @app.get("/license/status")
    def license_status():
        return _drop_removed(check_license())

    class LicenseKeyBody(BaseModel):
        license_key: str

    @app.post("/license/activate")
    def license_activate(body: LicenseKeyBody):
        return _drop_removed(activate_license(body.license_key))

    @app.post("/license/deactivate")
    def license_deactivate():
        return deactivate_license()

    @app.get("/license/machine-id")
    def license_machine_id():
        return {"machine_id": _get_mid()}

except ImportError:
    pass

# ─────────────────────────────────────────────────────────────────────────────
def _classic_index():
    for d in [BASE_DIR.parent / "frontend" / "dist", BASE_DIR.parent / "frontend" / "build"]:
        idx = d / "index.html"
        if idx.exists():
            return idx
    return None


def _default_ui_is_classic() -> bool:
    """v2.18: the console (frontend-beta/) is the page at /, the old React UI
    moved to /classic. Either of these puts the old one back at / without a
    redeploy:  NGA_DEFAULT_UI=classic  in the environment, or an empty file
    backend/ui_classic  (touch it, restart the backend)."""
    return (os.environ.get("NGA_DEFAULT_UI", "").lower() == "classic"
            or (BASE_DIR / "ui_classic").exists())


@app.get("/")
def root():
    console = BASE_DIR.parent / "frontend-beta" / "index.html"
    if console.exists() and not _default_ui_is_classic():
        return FileResponse(str(console), headers={"Cache-Control": "no-cache"})
    idx = _classic_index()
    if idx:
        return FileResponse(str(idx))
    return {"message": "16S/12S Analysis API 🧬", "max_workers": MAX_WORKERS}


@app.get("/classic", include_in_schema=False)
@app.get("/classic/", include_in_schema=False)
def classic_ui():
    """The previous React console, kept for the chart types and tools that
    have not moved to the new console yet."""
    idx = _classic_index()
    if idx:
        return FileResponse(str(idx))
    return JSONResponse(status_code=404, content={"error": "The classic UI is not built on this machine."})

# ── 1. Upload ─────────────────────────────────────────────────────────────────
FASTQ_EXTS = (".fastq", ".fastq.gz", ".fq", ".fq.gz")
# Sanger: chromatograms and the lab's request form
SANGER_EXTS = (".ab1", ".abi", ".xlsx")


def _sanger_preview(job_dir: Path, saved: list) -> dict:
    """How sanger_pipeline.py will pair the chromatograms (sample × locus, F / R) — shown in
    the form for correction — plus what the request form says."""
    try:
        import importlib
        sp = importlib.import_module("sanger_pipeline")
        importlib.reload(sp)
        ab1 = [f for f in saved if f.lower().endswith((".ab1", ".abi"))]
        form = {}
        xl = [f for f in saved if f.lower().endswith(".xlsx") and not Path(f).name.startswith("~$")]
        if xl:
            form = sp.read_request_form(job_dir / xl[0])
        groups = sp.group_reads(ab1, form)
        return {"groups": groups, "form": {"file": xl[0] if xl else "", "sheet": form.get("sheet", ""),
                                           "accessions": form.get("accessions", []),
                                           "accessions_given": len(form.get("accessions_given") or []),
                                           "outgroup": form.get("outgroup", []),
                                           "rows": len(form.get("samples", []))},
                "files": ab1}
    except Exception as e:
        print(f"[upload] Sanger preview failed: {e}")
        return {"groups": [], "form": {}, "files": [], "error": str(e)}


def _sanger_blast(v: str) -> str:
    """web:<db> as given; local:<name> → a FASTA / BLAST db under databases/sanger, or a path."""
    v = (v or "web:core_nt").strip()
    if v.startswith("local:"):
        x = v[6:]
        for cand in (Path(x), BASE_DIR / "databases" / "sanger" / x):
            if cand.exists() or any(cand.parent.glob(cand.name + ".*")):
                return f"local:{cand}"
        if x == "ITS_refseq":
            return f"local:{BASE_DIR / 'databases' / 'wgs' / 'its_refseq' / 'ITS_RefSeq_Fungi'}"
        if x == "16S_type":
            try:
                _dpf = BASE_DIR / "databases" / "db_paths.json"
                dp = json.loads(_dpf.read_text()) if _dpf.exists() else {}
            except Exception:
                dp = {}
            f16 = dp.get("ncbi_16s_type") or str(BASE_DIR / "databases" / "wgs" / "ncbi_16s" / "bacteria.16SrRNA.fna")
            return f"local:{f16}"
    return v


# genome assemblies for ONT-WGS (annotation / typing without assembling again)
ASM_EXTS = (".fasta", ".fa", ".fna", ".fas", ".fasta.gz", ".fa.gz", ".fna.gz")


def _wgs_groups_preview(job_dir: Path, saved: list) -> list:
    """How the ONT-WGS pipeline will group these files into samples — returned
    with the upload so the UI can show (and rename) the samples before the run."""
    try:
        import importlib
        w = importlib.import_module("ont_wgs_pipeline")
        folders = {}
        fm = job_dir / "upload_folders.json"
        if fm.exists():
            folders = json.loads(fm.read_text())
        fq = [f for f in saved if f.lower().endswith(FASTQ_EXTS)]
        fa = [f for f in saved if f.lower().endswith(ASM_EXTS)]
        # each FASTQ is read briefly (first reads) to tell Nanopore / PacBio / Illumina apart
        groups = (w.group_reads(fq, folders, {}, w.sniff_kinds(job_dir, fq)) if fq
                  else w.group_assemblies(fa, folders))
        out = []
        for g in groups:
            sf = w._sr_files(g.get("short") or {})
            out.append({"key": g["key"], "keys": g.get("keys", [g["key"]]), "sample": g["sample"],
                        "barcode": g.get("barcode", ""), "folder": g.get("folder", ""),
                        "n_files": len(g["files"]) + len(sf), "files": list(g["files"]) + sf,
                        "assembly": bool(g.get("assembly")),
                        "mode": "assembly" if g.get("assembly") else g.get("mode", "long"),
                        "reads": w.group_summary(g)})
        return out
    except Exception as e:
        print(f"[upload] group preview failed: {e}")
        return []


def _unique_name(job_dir: Path, name: str, folder: str) -> str:
    """Uploads are stored flat; two folders holding the same file name must not
    overwrite each other, so the second one is prefixed with its folder."""
    if not (job_dir / name).exists():
        return name
    pre = re.sub(r"[^A-Za-z0-9._-]+", "_", Path(folder).name or "dup")
    cand, i = f"{pre}__{name}", 2
    while (job_dir / cand).exists():
        cand, i = f"{pre}_{i}__{name}", i + 1
    return cand


def _register_job(job_id: str, saved: list, extra: Optional[dict] = None):
    with jobs_lock:
        jobs[job_id] = {
            "status": "uploaded", "files": saved,
            "progress": 0, "log_lines": [], "step_label": "Waiting...",
            "marker": "—", "database": "—", **(extra or {}),
        }
        _owner = _srv_auth.current_user_name()        # server mode: who started it
        if _owner:
            jobs[job_id]["owner"] = _owner
        save_jobs()


@app.post("/upload")
async def upload_files(files: list[UploadFile] = File(...)):
    """Store uploaded FASTQ / ZIP files.

    Streams to disk instead of reading each file into memory: a whole-genome
    ONT upload is several GB, and the old `await file.read()` held all of it in
    RAM (twice for a ZIP). The folder each FASTQ came from — inside a ZIP, or
    the relative path a folder upload sends as the file name — is remembered in
    upload_folders.json, because for MinKNOW deliveries that folder name is the
    sample name the customer knows.
    """
    import zipfile as _zf
    job_id  = str(uuid.uuid4())[:8]
    job_dir = UPLOAD_DIR / job_id
    job_dir.mkdir(parents=True, exist_ok=True)
    saved: list[str] = []
    folders: dict[str, str] = {}
    for file in files:
        raw_name = (file.filename or "").replace("\\", "/")
        fname = Path(raw_name).name
        rel_dir = str(Path(raw_name).parent) if "/" in raw_name else ""
        if not fname:
            continue
        if fname.lower().endswith(".zip"):
            tmp_zip = job_dir / f".upload_{uuid.uuid4().hex[:6]}.zip"
            with open(tmp_zip, "wb") as dst:
                shutil.copyfileobj(file.file, dst, 8 << 20)
            try:
                with _zf.ZipFile(tmp_zip) as zf:
                    for member in zf.namelist():
                        bname = Path(member).name
                        if not bname or not bname.lower().endswith(FASTQ_EXTS + ASM_EXTS + SANGER_EXTS):
                            continue
                        mdir = str(Path(member).parent)
                        mdir = "" if mdir == "." else mdir
                        out_name = _unique_name(job_dir, bname, mdir)
                        with zf.open(member) as src, open(job_dir / out_name, "wb") as dst:
                            shutil.copyfileobj(src, dst, 8 << 20)
                        saved.append(out_name)
                        if mdir:
                            folders[out_name] = mdir
            except Exception as e:
                print(f"[upload] ZIP extract failed for {fname}: {e}")
            finally:
                tmp_zip.unlink(missing_ok=True)
        else:
            out_name = _unique_name(job_dir, fname, rel_dir)
            with open(job_dir / out_name, "wb") as dst:
                shutil.copyfileobj(file.file, dst, 8 << 20)
            saved.append(out_name)
            if rel_dir:
                folders[out_name] = rel_dir
    if folders:
        (job_dir / "upload_folders.json").write_text(json.dumps(folders, indent=1))
    _register_job(job_id, saved)
    res = {"job_id": job_id, "files": saved, "wgs_groups": _wgs_groups_preview(job_dir, saved)}
    if any(f.lower().endswith((".ab1", ".abi")) for f in saved):
        res["sanger"] = _sanger_preview(job_dir, saved)
    return res


class PathImportBody(BaseModel):
    path: str
    recursive: bool = True
    input_type: str = "auto"      # ONT-WGS: reads | assembly | auto (FASTQ if any, else FASTA)


def _to_wsl_path(p: str) -> Path:
    """C:\\Users\\x\\Downloads\\run  →  /mnt/c/Users/x/Downloads/run (WSL)."""
    p = p.strip().strip('"').strip("'")
    m = re.match(r"^([A-Za-z]):[\\/](.*)$", p)
    if m and not Path(p).exists():
        p = f"/mnt/{m.group(1).lower()}/" + m.group(2).replace("\\", "/")
    return Path(os.path.expanduser(p))


@app.post("/upload/from_path")
def upload_from_path(body: PathImportBody):
    """Use FASTQ files already on this computer instead of uploading them.

    A whole-genome ONT delivery is 5-10 GB; pushing it through the browser
    only to land on the same disk is slow and doubles the space used. The files
    are linked, not copied — deleting the job later removes the links, never
    the lab's data.
    """
    src = _to_wsl_path(body.path)
    if not src.is_dir():
        return JSONResponse(status_code=400, content={
            "error": "folder_not_found",
            "message": f"Folder not found on the analysis machine: {src}"})
    pattern = "**/*" if body.recursive else "*"
    files = [f for f in src.glob(pattern) if f.is_file()]
    fq = [f for f in files if f.name.lower().endswith(FASTQ_EXTS)]
    fa = [f for f in files if f.name.lower().endswith(ASM_EXTS)]
    kind = (body.input_type or "auto").lower()
    if kind == "sanger":
        return _sanger_from_path(src, files)
    found = sorted(fa if kind == "assembly" or (kind == "auto" and not fq) else fq,
                   key=lambda f: str(f))
    if kind == "longpcr":                       # v2.69: reads + the request forms + a reference FASTA
        _edge = re.compile(r"(^|/)(QcReads|AssemblyBasedAnalysis|JBrowse|HTML_Report|Final_Report_All_Sets)(/|$)")
        found = sorted((f for f in files if not _edge.search(str(f.parent.relative_to(src)))
                        and not f.name.endswith("_fastQ.fastq.gz")
                        and (f.name.lower().endswith(FASTQ_EXTS)
                             or (f.name.lower().endswith(".xlsx") and not f.name.startswith("~$"))
                             or (f.name.lower().endswith(ASM_EXTS) and re.search(r"ref|wild|wt", f.name, re.I)))),
                       key=lambda f: str(f))
        if not any(f.name.lower().endswith(FASTQ_EXTS) for f in found):
            found = []
    if not found:
        return JSONResponse(status_code=400, content={
            "error": "no_fastq", "message": (f"No assembly FASTA files (.fasta / .fa / .fna) under {src}"
                                             if kind == "assembly" else f"No FASTQ files under {src}")})
    job_id = str(uuid.uuid4())[:8]
    job_dir = UPLOAD_DIR / job_id
    job_dir.mkdir(parents=True, exist_ok=True)
    saved, folders = [], {}
    for f in found:
        rel_dir = str(f.parent.relative_to(src.parent))
        out_name = _unique_name(job_dir, f.name, rel_dir)
        try:
            (job_dir / out_name).symlink_to(f.resolve())
        except OSError:
            shutil.copy2(f, job_dir / out_name)
        saved.append(out_name)
        folders[out_name] = rel_dir
    (job_dir / "upload_folders.json").write_text(json.dumps(folders, indent=1))
    _register_job(job_id, saved, {"source_path": str(src)})
    total = sum(f.stat().st_size for f in found)
    return {"job_id": job_id, "files": saved, "source": str(src),
            "total_mb": round(total / 1_048_576, 1),
            "wgs_groups": _wgs_groups_preview(job_dir, saved)}


def _sanger_from_path(src: Path, files: list):
    """Sanger delivery folder: .ab1 linked; .ab1 inside .zip files (as labs send them) copied out;
    the first request form (.xlsx) linked too."""
    import zipfile as _zf
    ab1 = sorted((f for f in files if f.name.lower().endswith((".ab1", ".abi"))), key=lambda f: str(f))
    zips = [f for f in files if f.name.lower().endswith(".zip")]
    xl = sorted(f for f in files if f.name.lower().endswith(".xlsx") and not f.name.startswith("~$"))
    if not xl:
        # the .ab1 folder picked, the request form one or two levels up (U2BI_195/<code>/<code>/*.ab1
        # with U2BI_195/U2BI-194.xlsx): take the nearest form above
        for up in list(src.parents)[:3]:
            try:
                xl = sorted(f for f in up.iterdir() if f.is_file() and f.name.lower().endswith(".xlsx")
                            and not f.name.startswith("~$"))
            except OSError:
                xl = []
            if xl:
                break
    job_id = str(uuid.uuid4())[:8]
    job_dir = UPLOAD_DIR / job_id
    job_dir.mkdir(parents=True, exist_ok=True)
    saved, folders = [], {}
    for f in ab1 + xl[:1]:
        try:
            rel_dir = str(f.parent.relative_to(src.parent))
        except ValueError:                       # the form found above the chosen folder
            rel_dir = ""
        out_name = _unique_name(job_dir, f.name, rel_dir)
        try:
            (job_dir / out_name).symlink_to(f.resolve())
        except OSError:
            shutil.copy2(f, job_dir / out_name)
        saved.append(out_name)
        folders[out_name] = rel_dir
    for z in zips:
        try:
            with _zf.ZipFile(z) as zf:
                for m in zf.namelist():
                    b = Path(m).name
                    if b and b.lower().endswith((".ab1", ".abi")) and not m.startswith("__MACOSX"):
                        out_name = _unique_name(job_dir, b, str(Path(m).parent))
                        (job_dir / out_name).write_bytes(zf.read(m))
                        saved.append(out_name)
                        folders[out_name] = f"{z.name}/{Path(m).parent}"
        except Exception as e:
            print(f"[upload] {z}: {e}")
    if not any(f.lower().endswith((".ab1", ".abi")) for f in saved):
        return JSONResponse(status_code=400, content={
            "error": "no_ab1", "message": f"No Sanger chromatograms (.ab1) under {src} (zip files included)"})
    (job_dir / "upload_folders.json").write_text(json.dumps(folders, indent=1))
    _register_job(job_id, saved, {"source_path": str(src)})
    total = sum((job_dir / f).stat().st_size for f in saved)
    return {"job_id": job_id, "files": saved, "source": str(src), "total_mb": round(total / 1_048_576, 1),
            "sanger": _sanger_preview(job_dir, saved)}


# ── 1b. Data preparation: read-orientation check / repair ─────────────────────
# Standalone pre-run step. Paired-end amplicon libraries sometimes carry a large
# fraction of read pairs in the opposite orientation (R1 starting at the reverse
# primer instead of the forward one). DADA2's mergePairs() cannot merge those —
# R1 and revcomp(R2) are biologically misaligned — and cutadapt's paired-end mode
# only searches one fixed orientation, so it leaves them untrimmed rather than
# fixing them. The only symptom is a merge rate far below expectation with no
# error anywhere, which is very hard to diagnose from the UI. These endpoints let
# the user see the problem and fix it before committing to a full run.
def _pair_fastqs(file_names: list[str]) -> list[tuple[str, str, str]]:
    """
    Pair R1/R2 filenames. Returns [(sample, r1, r2), ...].

    Handles the naming conventions actually seen in the wild:
      Sample_1.fq.gz / Sample_2.fq.gz
      Sample_R1.fastq.gz / Sample_R2.fastq.gz
      Sample_R1_001.fastq.gz / Sample_R2_001.fastq.gz
      Sample_L001_R1_001.fastq.gz / Sample_L001_R2_001.fastq.gz
    """
    import re as _re2
    exts = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
    known = set(file_names)
    seen: set[str] = set()
    pairs: list[tuple[str, str, str]] = []
    # Ordered most-specific first so "_R1" wins over a bare "_1"
    patterns = [r"(.*)(_R1)(_\d+)?$", r"(.*)(_1)(_\d+)?$", r"(.*)(R1)(_\d+)?$"]

    for f in sorted(file_names):
        low = f.lower()
        ext = next((e for e in exts if low.endswith(e)), None)
        if ext is None or f in seen:
            continue
        stem = f[: -len(ext)]
        m = None
        for pat in patterns:
            m = _re2.match(pat, stem, _re2.IGNORECASE)
            if m:
                break
        if not m:
            continue
        pre, tag, suf = m.group(1), m.group(2), m.group(3) or ""
        mate_tag = tag[:-1] + "2"            # _R1 -> _R2 ; _1 -> _2
        cand = f"{pre}{mate_tag}{suf}{f[-len(ext):]}"
        if cand in known:
            sample = pre.rstrip("_") or stem
            pairs.append((sample, f, cand))
            seen.add(f)
            seen.add(cand)
    return pairs


class PrepBody(BaseModel):
    primer_f:  str = ""
    primer_r:  str = ""
    ambiguous: str = "keep"     # keep | drop
    replace:   bool = True      # reoriented files replace the originals for the run


def _run_reorient_tool(args: list[str]) -> dict:
    """Invoke python_scripts/reorient_reads.py and parse its JSON report."""
    script = BASE_DIR / "python_scripts" / "reorient_reads.py"
    if not script.exists():
        raise FileNotFoundError(f"reorient_reads.py not found at {script}")
    proc = subprocess.run([sys.executable, str(script)] + args,
                          capture_output=True, text=True, timeout=3600)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr.strip() or "reorient_reads.py failed")
    return json.loads(proc.stdout)


@app.post("/prep/{job_id}/orientation-check")
def prep_orientation_check(job_id: str, body: PrepBody):
    """Scan a subsample of each read pair and report orientation consistency."""
    job_dir = UPLOAD_DIR / job_id
    if not job_dir.exists():
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    if not body.primer_f or not body.primer_r:
        return JSONResponse(status_code=400,
                            content={"error": "primer_f and primer_r are required"})

    names = [f.name for f in job_dir.iterdir() if f.is_file()]
    pairs = _pair_fastqs(names)
    if not pairs:
        return {"paired": False, "samples": [],
                "message": "No R1/R2 pairs found — orientation repair applies to "
                           "paired-end data only."}

    results, worst = [], 0.0
    for sample, r1, r2 in pairs:
        try:
            rep = _run_reorient_tool([
                "--r1", str(job_dir / r1), "--r2", str(job_dir / r2),
                "--primer-f", body.primer_f, "--primer-r", body.primer_r,
                "--check", "--sample-size", "20000",
            ])
            rep["sample"] = sample
            results.append(rep)
            worst = max(worst, rep.get("pct_flipped", 0.0))
        except Exception as e:
            results.append({"sample": sample, "error": str(e)})

    return {
        "paired": True,
        "samples": results,
        "max_pct_flipped": round(worst, 2),
        "needs_reorientation": worst >= 5.0,
        "recommendation": (
            f"{worst:.1f}% of read pairs are in the opposite orientation. DADA2 "
            f"cannot merge these, so they would be lost at the merge step. "
            f"Reorienting before the run is strongly recommended."
            if worst >= 5.0 else
            "Read orientation is consistent — no reorientation needed."
        ),
    }


@app.post("/prep/{job_id}/reorient")
def prep_reorient(job_id: str, body: PrepBody):
    """Rewrite every read pair into a consistent orientation."""
    job_dir = UPLOAD_DIR / job_id
    if not job_dir.exists():
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    if not body.primer_f or not body.primer_r:
        return JSONResponse(status_code=400,
                            content={"error": "primer_f and primer_r are required"})

    names = [f.name for f in job_dir.iterdir() if f.is_file()]
    pairs = _pair_fastqs(names)
    if not pairs:
        return JSONResponse(status_code=400,
                            content={"error": "No R1/R2 pairs found in this job"})

    out_dir = job_dir / "_reoriented"
    out_dir.mkdir(exist_ok=True)
    results = []
    for sample, r1, r2 in pairs:
        try:
            rep = _run_reorient_tool([
                "--r1", str(job_dir / r1), "--r2", str(job_dir / r2),
                "--primer-f", body.primer_f, "--primer-r", body.primer_r,
                "--outdir", str(out_dir), "--ambiguous", body.ambiguous,
            ])
            rep["sample"] = sample
            results.append(rep)
        except Exception as e:
            results.append({"sample": sample, "error": str(e)})

    replaced = False
    if body.replace and results and all("error" not in r for r in results):
        # Move originals aside and promote the reoriented files in their place.
        # The reoriented copies MUST take over the original filenames: both the
        # R pipeline's R1/R2 discovery and _pair_fastqs above key on the "_1"/
        # "_R1" token sitting immediately before the extension, so a file called
        # Sample_1_reoriented.fq.gz is no longer recognised as an R1 at all and
        # the job would fail to find any paired-end data.
        backup = job_dir / "_original"
        backup.mkdir(exist_ok=True)
        for (_, r1, r2), rep in zip(pairs, results):
            for orig_name, key in ((r1, "out_r1"), (r2, "out_r2")):
                src = job_dir / orig_name
                if src.exists():
                    shutil.move(str(src), str(backup / orig_name))
                new_p = Path(rep.get(key, ""))
                if new_p.exists():
                    shutil.move(str(new_p), str(job_dir / orig_name))
                    rep[key] = str(job_dir / orig_name)
        try:
            out_dir.rmdir()
        except OSError:
            pass
        replaced = True
        with jobs_lock:
            if job_id in jobs:
                jobs[job_id]["files"] = sorted(
                    f.name for f in job_dir.iterdir() if f.is_file())
                jobs[job_id]["reoriented"] = True
                save_jobs()

    total = sum(r.get("total_pairs", 0) for r in results if "error" not in r)
    flipped = sum(r.get("flipped", 0) for r in results if "error" not in r)
    written = sum(r.get("written_pairs", 0) for r in results if "error" not in r)
    return {
        "samples": results,
        "replaced_originals": replaced,
        "originals_kept_in": str(job_dir / "_original") if replaced else None,
        "total_pairs": total,
        "flipped_pairs": flipped,
        "written_pairs": written,
        "summary": (f"Reoriented {flipped:,} of {total:,} read pairs; "
                    f"{written:,} pairs written."),
    }

# ── 2. Run (submit to thread pool) ────────────────────────────────────────────
# ═══════════════════════════════════════════════════════════════════════════
#  Taxonomy database resolution
#
#  This used to happen inside run_r_pipeline(), AFTER run_params.json had
#  already been written, and it would SILENTLY SWAP the user's chosen database
#  for a different one whenever it judged the choice unusable. Two things went
#  wrong with that:
#
#    * A run could complete against a different reference than the one Job
#      Detail showed, and the report would cite the wrong database with nothing
#      anywhere to contradict it.
#    * When no replacement was found it passed an EMPTY --dbPath to R, whose own
#      fallback then picked "the first available file" in databases/ — on one
#      machine that was an EMU species_taxid.fasta.
#
#  Now: the user's explicit choice is either used or the job is REFUSED with an
#  explanation. Automatic resolution happens only when nothing was chosen, and
#  is recorded so the UI can say so.
# ═══════════════════════════════════════════════════════════════════════════

DADA2_TAXONOMY_MARKERS_EXCLUDED = ("ONT-16S", "ONT16S", "ONT", "PACBIO",
                                   "ITS1", "ITS2", "ITS", "COX1", "ONT-WGS", "POPGEN", "SANGER", "ONT-LPCR",
                                   "SHOTGUN")


_BLAST_LIMITS = ("fish", "vertebrates", "all")


def _db_reject_reason(p: str) -> str:
    """Why this path cannot serve as a DADA2 assignTaxonomy() reference — '' if it can.

    Filename-based and deliberately narrow: a fast pre-check so the user is told
    at submit time instead of eight minutes in. The authoritative check reads the
    file's own headers and lives in tax_helpers.R; anything this lets through
    still has to pass that one.
    """
    if not p:
        return ""
    n = Path(p).name.lower()
    if "species_taxid" in p or any(seg.startswith("emu_") or seg == "emu" for seg in Path(p).parts):
        return ("this is an EMU database, which belongs to the ONT pipeline. "
                "DADA2 needs a SILVA-style trainset FASTA.")
    if not p.endswith((".fa.gz", ".fasta.gz", ".fa", ".fasta")):
        return "this is not a FASTA file."
    # toSpecies trainsets are NOT rejected: silva_nr99_*_toSpecies_trainset.fa.gz
    # is a full 7-rank trainset, and the old check threw it away for having
    # "tospecies" in its name. Only assignSpecies-style names are refused.
    if n.startswith("fishmito_"):
        return ("this is the fish BLAST reference (fishmito_*), used by BLAST naming, not a DADA2 trainset. "
                "Pick the MIDORI2 DADA2 file (MIDORI2_CYTB / 12S) as the DADA2 reference.")
    if "assignspecies" in n or "assign_species" in n or "species_assignment" in n:
        return ("this is an assignSpecies file — species labels only, with no "
                "Domain..Genus hierarchy. Pick the *_toGenus_trainset file instead; "
                "the species file is found automatically from the same folder.")
    return ""


def resolve_taxonomy_db(marker: str, db_path: str, db_paths_json: str = ""):
    """(resolved_path, was_auto, error_message).

    A non-empty error_message means: refuse the job. Never substitute silently.
    """
    marker_up = (marker or "").upper()
    if marker_up in DADA2_TAXONOMY_MARKERS_EXCLUDED:
        return db_path, False, ""          # those pipelines resolve their own

    # 1. The user chose something — use it, or refuse. No substitution.
    if db_path:
        reason = _db_reject_reason(db_path)
        if reason:
            return "", False, f"{Path(db_path).name}: {reason}"
        if not os.path.exists(db_path):
            return "", False, f"{Path(db_path).name}: file not found at {db_path}"
        return db_path, False, ""

    # 2. Nothing chosen — resolve, and record that it was automatic.
    dp_file = db_paths_json or str(Path.home() / "r16s-app" / "backend" / "databases" / "db_paths.json")
    try:
        dp = json.loads(Path(dp_file).read_text()) if Path(dp_file).exists() else {}
        # 12S deliberately has no cross-marker fallback: it used to fall back to
        # an 18S protist reference, which gives confidently-wrong taxonomy.
        prefs = {"16S": ["SILVA_16S_sp", "SILVA_16S"],
                 "12S": ["12S", "MIDORI2_12S"],     # MIDORI2 srRNA = mitochondrial 12S
                 "CYTB": ["MIDORI2_CYTB"],          # MIDORI2 Cytb (download_databases.sh --fishmito)
                 "18S-NEMA": ["NemaBase_18S", "PR2_18S"]}.get(marker_up, ["SILVA_16S_sp", "SILVA_16S"])
        for k in prefs:
            v = dp.get(k, "")
            if v and Path(v).exists() and not _db_reject_reason(v):
                return v, True, ""
    except Exception as e:
        print(f"[db] db_paths.json lookup failed: {e}")

    db_dir = BASE_DIR / "databases"
    if db_dir.exists():
        # rglob, not glob: the trainsets live in databases/SILVA/, and scanning
        # only the top level is why an empty --dbPath reached R on one machine.
        cands = [f for f in db_dir.rglob("*") if f.is_file()
                 and f.name.lower().endswith((".fa.gz", ".fasta.gz", ".fa", ".fasta"))
                 and not _db_reject_reason(str(f))]
        togenus  = [f for f in cands if "togenus" in f.name.lower()
                    and any(k in f.name.lower() for k in ("trainset", "train_set"))]
        trainset = [f for f in cands if any(k in f.name.lower()
                    for k in ("trainset", "train_set", "nr99"))]
        for pool in (togenus, trainset):
            if pool:
                return str(sorted(pool)[0]), True, ""

    # Deliberately NOT "use the first file we can find". Picking an arbitrary
    # FASTA as a taxonomy reference is how a run ends up with confidently-wrong
    # names, and that is not a decision to make quietly on the user's behalf.
    return "", False, ("no taxonomy database selected, and no *_trainset FASTA was found "
                       f"under {db_dir}. Choose one in Step 5 — Taxonomy Classification.")


@app.post("/run/{job_id}")
async def run_analysis(job_id: str, params: RunParams, check: bool = False):
    """check=true: every test a run has to pass, and nothing else — Run again asks before it clears the
    results, so a run that is refused (licence, database, settings) leaves the job as it was."""
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    if check and _addon_busy(job_id):
        return JSONResponse(status_code=409, content={"error": _addon_busy(job_id)})
    blocked = _archive_blocks_run(job_id)
    if blocked:
        return blocked
    if (params.marker or "").upper() == "POPGEN":
        _pe = _popgen_check(params)
        if _pe:
            return JSONResponse(status_code=400, content={"error": _pe})
    if (params.marker or "").upper() == "SHOTGUN":
        _se = _shotgun_check(params)
        if _se:
            return JSONResponse(status_code=400, content={"error": _se})

    if (params.marker or "").upper() == "ONT-LPCR":
        _le = _longpcr_check(params, job_id)
        if _le:
            return JSONResponse(status_code=400, content={"error": _le})

    # BLAST naming options reach a command line: only known values pass.
    if (params.blast_limit or "fish") not in _BLAST_LIMITS:
        return JSONResponse(status_code=400, content={"error": "blast_limit must be fish, vertebrates or all"})
    if not re.fullmatch(r"[0-9.]+(,[0-9.]+){4}", params.blast_id or "98.5,95,90,85,80"):
        return JSONResponse(status_code=400, content={
            "error": "blast_id must be five % identities: species,genus,family,order,class (e.g. 98.5,95,90,85,80)"})
    if (params.tax_method or "dada2") not in ("dada2", "blast", "both"):
        return JSONResponse(status_code=400, content={"error": "tax_method must be dada2, blast or both"})
    if (params.its_tax or "unite") not in ("unite", "ncbi_lca"):
        return JSONResponse(status_code=400, content={"error": "its_tax must be unite or ncbi_lca"})
    for _k, _lo, _hi in (("lca_identity", 50, 100), ("lca_coverage", 10, 100), ("lca_hits", 1, 100),
                         ("its_min_len", 20, 1000), ("merge_overlap", 5, 200)):
        _v = getattr(params, _k)
        if _v is None or not (_lo <= float(_v) <= _hi):
            return JSONResponse(status_code=400, content={"error": f"{_k} must be between {_lo} and {_hi} (got {_v})"})
    if (params.pool or "FALSE") not in ("FALSE", "TRUE", "pseudo"):
        return JSONResponse(status_code=400, content={"error": "pool must be FALSE, TRUE or pseudo"})
    # Nanopore 16S reads are one file per sample (or chunk files of one sample) — never a
    # read pair. A file paired as "file2" means the form guessed Illumina mates from names
    # like X_R1 / X_R2 (often replicates R1, R2, R3): Emu would silently drop the second file.
    if (params.marker or "").upper() in ("ONT-16S", "ONT16S", "ONT"):
        _paired = [m for m in (params.sampleFileMap or []) if str((m or {}).get("file2") or "").strip()]
        if _paired:
            _ex = _paired[0]
            return JSONResponse(status_code=400, content={
                "error": f"ONT 16S reads are single files, but {len(_paired)} sample(s) were paired as read 1 / "
                         f"read 2 (e.g. {_ex.get('file1')} + {_ex.get('file2')} as sample {_ex.get('sample')}). "
                         "Set Sequencer to 'ONT R10.4+ (single-end)': every file becomes its own sample "
                         "(…_R1, …_R2, …_R3 stay separate replicates)."})

    # ── Integrity gate (detect tampered license.py) ───────────────────────────
    if not _integrity_ok():
        return JSONResponse(
            status_code=403,
            content={"error": "integrity_violation",
                     "message": "Application integrity check failed. Please reinstall."}
        )

    # ── License gate ──────────────────────────────────────────────────────────
    try:
        from license import LICENSE_ENABLED, check_license, is_pipeline_allowed
        if LICENSE_ENABLED:
            lic = check_license()
            if lic["status"] not in ("active", "dev", "disabled"):
                return JSONResponse(
                    status_code=403,
                    content={"error": "license_required", "details": lic}
                )
            # ONT Long-PCR (v2.69) comes with the ONT 16S licence (keys have no bit for it)
            _lic_marker = {"ONT-LPCR": "ONT-16S"}.get((params.marker or "").upper(), params.marker)
            if lic["status"] == "active" and not is_pipeline_allowed(_lic_marker):
                return JSONResponse(
                    status_code=403,
                    content={
                        "error": "pipeline_not_licensed",
                        "message": (
                            f"Pipeline '{params.marker}' is not included in your license. "
                            f"Allowed: {', '.join(lic.get('pipelines', []))}"
                        ),
                    }
                )
    except ImportError:
        pass  # license module not available → allow all

    # ── Resolve the taxonomy database BEFORE anything is recorded ────────────
    # so Job Detail shows what the run actually used, and an unusable choice is
    # refused now rather than eight minutes into the run.
    _db_requested = params.dbPath
    _db_resolved, _db_auto, _db_err = resolve_taxonomy_db(
        "CYTB" if (params.marker or "").upper() == "12S" and (params.mito_gene or "").upper() == "CYTB"
        else params.marker, params.dbPath, params.db_paths_json)
    if _db_err:
        return JSONResponse(status_code=400, content={
            "error": "database_not_usable",
            "message": f"Taxonomy database cannot be used — {_db_err}",
        })
    if check:
        return {"ok": True, "job_id": job_id}
    params.dbPath = _db_resolved
    if _db_auto:
        print(f"[db] No database chosen — auto-resolved to {Path(_db_resolved).name}")
    # The database label shown in Job Detail and written to summary.json used to
    # be the form default "SILVA_138.2" whatever file actually ran (installs had
    # SILVA 138.1, later 144). Name it from the file that will be used.
    if _db_resolved:
        try:
            from provenance import db_label as _db_label
            params.taxDatabase = _db_label(_db_resolved)
        except Exception:
            pass
    else:
        params.taxDatabase = {"ITS": "UNITE", "ITS1": "UNITE", "ITS2": "UNITE", "COX1": "MIDORI2",
                              "ONT-16S": "Emu database", "ONT16S": "Emu database",
                              "ONT": "Emu database", "ONT-WGS": "WGS databases",
                              "POPGEN": "Reference genome", "SANGER": "NCBI BLAST",
                              "ONT-LPCR": "—", "SHOTGUN": "Kraken 2 index"}.get(
                                  (params.marker or "").upper(), params.taxDatabase)

    # Snapshot the exact settings this run was submitted with, so it can be
    # reviewed later from Job Detail — regardless of outcome (success/error).
    try:
        params_snapshot = params.model_dump()   # pydantic v2
    except AttributeError:
        params_snapshot = params.dict()         # pydantic v1 fallback
    params_snapshot["dbPath"]           = _db_resolved
    params_snapshot["dbPath_requested"] = _db_requested
    params_snapshot["dbPath_auto"]      = _db_auto

    running = sum(1 for j in jobs.values() if j["status"] == "running")
    with jobs_lock:
        # "running" only once a worker thread has really picked it up
        # (run_r_pipeline sets it, with started_at). Marking it running here showed
        # a job as Running at 0 % with no log while it was in fact still queued
        # behind busy worker threads.
        jobs[job_id]["status"]     = "queued"
        jobs[job_id]["step_label"] = "Queued — waiting for a free slot..." if running >= MAX_WORKERS else "Starting..."
        jobs[job_id]["marker"]     = params.marker
        jobs[job_id]["database"]   = params.taxDatabase
        jobs[job_id]["job_name"]   = params.job_name
        jobs[job_id]["params"]     = params_snapshot
        # These settings ARE the names now (run_names.py) — unless this run carries on in a results folder
        # that was renamed: its history would then be read as not followed yet.
        if not (RESULTS_DIR / job_id / "rename_history.json").exists():
            jobs[job_id].pop("names_synced", None)
        jobs[job_id]["run_at"]     = time.time()
        jobs[job_id]["queue_seq"]  = seq = time.time()
        save_jobs()

    # Also persist to disk in the results folder — survives jobs.json pruning
    try:
        run_params_file = RESULTS_DIR / job_id
        run_params_file.mkdir(parents=True, exist_ok=True)
        (run_params_file / "run_params.json").write_text(
            json.dumps(params_snapshot, indent=2, ensure_ascii=False))
    except Exception as _pe:
        print(f"[params] WARNING: failed to write run_params.json: {_pe}")

    executor.submit(run_r_pipeline, job_id, params, seq)
    return {"job_id": job_id, "status": jobs[job_id]["status"]}

def params_snapshot_of(params) -> dict:
    try:
        return params.model_dump()
    except AttributeError:
        return params.dict()


def _is_exclusive(params) -> bool:
    """Jobs that must run alone. HUMAnN holds ~25 GB for the whole function step, so a shotgun run
    with the function profile on gets the machine to itself and everything else waits (job_gate.py)."""
    if str(getattr(params, "marker", "") or "").upper() != "SHOTGUN" or not getattr(params, "sg_func", False):
        return False
    return bool(_humann_status().get("ready"))


def run_r_pipeline(job_id: str, params: RunParams, seq: Optional[float] = None):
    def _cancelled():
        return jobs.get(job_id) is None or jobs[job_id].get("status") == "cancelled"

    def _waiting(label):
        if label.startswith("Queued — #1"):
            names = [str((jobs.get(a) or {}).get("job_name") or a) for a in GATE.snapshot()["active"]]
            if names:
                label += " · starts after " + ", ".join(names)
        if any(j.get("status") == "waiting_checkpoint" for j in list(jobs.values())):
            label += " (the running job is paused at a checkpoint and waits for its user)"
        with jobs_lock:
            j = jobs.get(job_id)
            if j and j.get("status") == "queued" and j.get("step_label") != label:
                j["step_label"] = label
                save_jobs()

    if not GATE.enter(job_id, _is_exclusive(params), _cancelled, _waiting, seq=seq):
        return                          # cancelled while waiting for its turn
    try:
        _run_r_pipeline_body(job_id, params)
    finally:
        GATE.leave(job_id)


def _requeue_waiting() -> int:
    """At startup: jobs that were still waiting when the server stopped go back in the
    queue in their saved order, after one pause (an interrupted job may still be giving
    its memory back)."""
    waiting = sorted((j.get("queue_seq") or j.get("run_at") or 0, jid) for jid, j in list(jobs.items())
                     if j.get("status") == "queued")
    n = 0
    for seq, jid in waiting:
        if not _visible_job(jobs[jid]):          # a pipeline the app no longer has (none today)
            with jobs_lock:
                jobs[jid].update({"status": "cancelled", "step_label": "Pipeline removed",
                                  "error": "This job's pipeline is not part of the app any more."})
            continue
        try:
            params = RunParams(**(jobs[jid].get("params") or {}))
        except Exception as e:
            with jobs_lock:
                jobs[jid].update({"status": "error", "step_label": "Could not go back in the queue",
                                  "error": f"Server restarted; the job could not be requeued: {e}"})
            continue
        executor.submit(run_r_pipeline, jid, params, seq)
        n += 1
    if n:
        GATE.pause_now()
        print(f"[queue] {n} waiting job(s) back in the queue after a restart")
    save_jobs()
    return n


def _archive_reconcile_all():
    """A move that was interrupted by a restart left the job saying "moving" for
    ever: the console showed a progress bar that never advanced, archiving
    refused ("already being moved") and restoring refused ("already on the
    server"). On start-up, look at the disk and write down where each unsettled
    job's files actually are."""
    try:
        import job_archive as _ja
    except Exception:
        return
    changed = False
    for jid, j in list(jobs.items()):
        try:
            r = _ja.reconcile(jid, j, UPLOAD_DIR / jid, RESULTS_DIR / jid)
        except Exception as e:
            print(f"[archive] could not work out where {jid} is: {e}")
            continue
        if not r:
            continue
        with jobs_lock:
            j = jobs.get(jid)
            if not j:
                continue
            if r.get("clear_dirs"):
                j.pop("input_dir", None)
                j.pop("output_dir", None)
            if r.get("uploads"):
                j["input_dir"] = r["uploads"]
            if r.get("results"):
                j["output_dir"] = r["results"]
            a = dict(j.get("archive") or {})
            a.update({"state": r["state"], "error": r.get("error", "")})
            if r.get("root"):
                a["root"] = r["root"]
            j["archive"] = a
            changed = True
        print(f"[archive] {jid}: the move did not finish — files are on the {r['where']}")
    if changed:
        with jobs_lock:
            save_jobs()
    for d in _ja.partials(keep_ids=set(jobs)):
        try:
            shutil.rmtree(d, ignore_errors=True)
            print(f"[archive] removed the leftovers of an interrupted move: {d}")
        except Exception:
            pass


@app.on_event("startup")
def _startup_requeue():
    _requeue_waiting()
    _archive_reconcile_all()
    _srv.start_purge_thread()          # server mode: trash items older than 15 days


def _run_r_pipeline_body(job_id: str, params: RunParams):
    with jobs_lock:
        if jobs.get(job_id, {}).get("status") == "cancelled":
            return                      # cancelled while it was still queued
        # set by POST /jobs/{id}/resume: carry on from the finished samples on disk
        _resume = bool(jobs[job_id].pop("resume", False))
        jobs[job_id]["status"]      = "running"
        jobs[job_id]["step_label"]  = "Initializing pipeline..."
        jobs[job_id]["started_at"]  = time.time()
        jobs[job_id]["finished_at"] = None     # a re-run must not inherit the last end time
        jobs[job_id]["pid"]         = None
        save_jobs()

    input_dir  = str(UPLOAD_DIR / job_id)
    output_dir = str(RESULTS_DIR / job_id)
    os.makedirs(output_dir, exist_ok=True)
    log_file = Path(output_dir) / "pipeline.log"

    # ── Manual sample↔file manifest (from frontend pairing UI) ────────────────
    # Written into input_dir so dada2_pipeline.R picks it up and skips
    # filename-based auto-detection entirely (fixes ONT-vs-paired-end mixups).
    if params.sampleFileMap:
        try:
            manifest_path = Path(input_dir) / "sample_manifest.json"
            manifest_path.write_text(json.dumps(params.sampleFileMap, ensure_ascii=False, indent=2))
            import sample_rename as _SR
            _SR.history_settled(Path(output_dir))      # a resumed run: the reads are filed under these names now
            print(f"[manifest] Wrote sample_manifest.json ({len(params.sampleFileMap)} samples) for job {job_id}")
        except Exception as _me:
            print(f"[manifest] WARNING: failed to write sample_manifest.json: {_me}")

    # Persist output_dir so replot endpoint can find it
    with jobs_lock:
        jobs[job_id]["output_dir"] = output_dir

    # Write metadata.csv if provided
    metadata_path = ""
    if params.metadata:
        import csv
        meta_file = Path(output_dir) / "metadata.csv"
        # Collect all column names (including custom ones)
        all_keys = ["sampleId", "group", "description"]
        for row in params.metadata:
            for k in row.model_fields_set | set(row.model_extra or {}):
                if k not in all_keys:
                    all_keys.append(k)
        with open(meta_file, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=all_keys, extrasaction="ignore")
            writer.writeheader()
            for row in params.metadata:
                d = {"sampleId": row.sampleId, "group": row.group, "description": row.description}
                if row.model_extra:
                    d.update(row.model_extra)
                writer.writerow(d)
        metadata_path = str(meta_file)
        with jobs_lock:
            jobs[job_id]["metadata_path"] = metadata_path

    # The taxonomy database was resolved and validated in /run before this job
    # was ever queued (see resolve_taxonomy_db), so params.dbPath is the one
    # recorded in run_params.json and shown in Job Detail. Nothing here may
    # change it — a run must never use a reference other than the one on record.
    db_path = params.dbPath

    # ── Route to the correct pipeline script ────────────────────────────────
    marker = params.marker.upper()

    db_paths_json = params.db_paths_json or str(
        Path.home() / "r16s-app" / "backend" / "databases" / "db_paths.json"
    )

    # Which pipeline script ends up running is decided by the branch chain
    # below, so record it THERE rather than re-deriving it later from the
    # marker. A second copy of this decision is a second copy that can drift
    # from the first — and the post-run step that needed to know had no copy at
    # all: it referenced a name that was never defined anywhere.
    _ran_dada2 = False
    # what ran, for provenance.json and the report; set in each branch below
    _pipe_kind = "dada2"
    _pipe_dbs: list = []          # [(role, path)] — the reference files this run used

    def _dbp(key: str) -> str:
        try:
            v = json.loads(Path(db_paths_json).read_text()).get(key, "")
            return v if v and Path(v).exists() else ""
        except Exception:
            return ""

    if marker in ("ITS1", "ITS2", "ITS") and params.sequencerType in ("ont", "qiime2_vsearch"):
        # ── ITS on Nanopore (or VSEARCH OTUs): single-end long reads ────────
        # its_pipeline.R is DADA2 paired-end only (it stops on "No R2 FASTQ files").
        # Nanopore ITS goes through the VSEARCH OTU pipeline instead: chopper,
        # cutadapt both orientations, reference chimera check, UNOISE, map back,
        # UNITE names cut by the fungal identity floors (Vu et al. 2019).
        region = "ITS1" if marker in ("ITS1", "ITS") else "ITS2"
        its_db = (params.dbPath if params.dbPath and Path(params.dbPath).is_file()
                  else _dbp("UNITE_ITS1" if region == "ITS1" else "UNITE_ITS2"))
        if not its_db:
            with jobs_lock:
                jobs[job_id].update({"status": "error", "finished_at": time.time(),
                                     "step_label": "UNITE reference not installed",
                                     "error": "UNITE reference not installed — run: "
                                              "bash ~/r16s-app/download_databases.sh"})
                save_jobs()
            return
        # The ONT read-length window defaults to 300-600 bp (16S V7-V8); ITS1 / ITS2
        # spacers run from ~100 bp, so an untouched default is widened for ITS.
        lo, hi = params.ontMinLen, params.ontMaxLen
        if (lo, hi) == (300, 600):
            lo, hi = 100, 900
        cmd = [
            sys.executable, str(R_SCRIPTS_DIR.parent / "qiime2_vsearch_pipeline.py"),
            "--input",          input_dir,
            "--output",         output_dir,
            "--db_path",        its_db,
            "--threads",        str(params.nThreads),
            "--otu_similarity", str(params.otuSimilarity),
            "--unoise_alpha",   str(params.otuUnoiseAlpha),
            "--unoise_minsize", str(params.otuUnoiseMinsize),
            "--otu_merge_id",   str(params.otuMergeId or 0),
        ] + (["--ncbi_unassigned"] if params.ncbiUnassigned else []) + [
            "--min_len",        str(lo),
            "--max_len",        str(hi),
            "--topN",           str(params.topN),
            "--marker",         region,
            "--job_name",       params.job_name or job_id,
            # Illumina's cutadapt defaults (-e 0.1 -O 3) drop nanopore reads whose primer
            # site carries a couple of errors; untouched defaults become the ONT ones
            "--cutadapt_error_rate", str(0.2 if (params.sequencerType == "ont" and
                                                 params.cutadaptErrorRate == 0.1) else params.cutadaptErrorRate),
            "--cutadapt_overlap",    str(10 if (params.sequencerType == "ont" and
                                                params.cutadaptOverlap == 3) else params.cutadaptOverlap),
        ]
        if params.primer_f:
            cmd += ["--primer_f", params.primer_f]
        if params.primer_r:
            cmd += ["--primer_r", params.primer_r]
        if params.metadata:
            cmd += ["--metadata", metadata_path]
        _pipe_kind = "qiime2_vsearch"
        _pipe_dbs = [("taxonomy", its_db)]

    elif marker in ("ITS1", "ITS2", "ITS"):
        # ── ITS fungal pipeline ─────────────────────────────────────────────
        region = "ITS1" if marker in ("ITS1", "ITS") else "ITS2"
        cmd = [
            "Rscript", str(R_SCRIPTS_DIR / "its_pipeline.R"),
            "--input_dir",  input_dir,
            "--output_dir", output_dir,
            "--its_region", region,
            "--maxEE_f",    str(params.maxEE_F),
            "--maxEE_r",    str(params.maxEE_R),
            "--threads",    str(params.nThreads),
            "--job_name",   params.job_name or job_id,
            "--topN",       str(params.topN),
        ]
        if params.primer_f:
            cmd += ["--primer_f", params.primer_f]
        if params.primer_r:
            cmd += ["--primer_r", params.primer_r]
        cmd += ["--error_rate", str(params.cutadaptErrorRate),
                "--min_overlap", str(params.cutadaptOverlap)]
        if params.discardUntrimmed:
            cmd += ["--discard_untrimmed", "TRUE"]
        if params.metadata:
            cmd += ["--metadata", metadata_path]
        if db_paths_json:
            cmd += ["--db_paths", db_paths_json]
        # the UNITE file picked in the UI (it used to be ignored)
        if params.dbPath and Path(params.dbPath).is_file():
            cmd += ["--dbPath", params.dbPath]
        cmd += ["--minBoot", str(params.minBoot)]
        # the DADA2 settings of the form reached the ITS pipeline only in part (pool, chimera method
        # and minLen were always FALSE / consensus / 50)
        cmd += ["--minLen", str(int(params.its_min_len)), "--pool", params.pool or "FALSE",
                "--chimera_method", params.chimeraMethod or "consensus",
                "--merge_overlap", str(int(params.merge_overlap))]
        _pipe_kind = "its"
        if (params.its_tax or "unite") == "ncbi_lca":
            cmd += ["--tax_source", "ncbi_lca", "--lca_identity", str(params.lca_identity),
                    "--lca_coverage", str(params.lca_coverage), "--lca_hits", str(int(params.lca_hits)),
                    "--python", sys.executable]
            _pipe_dbs = []                    # NCBI nt online: no reference file of this machine
        else:
            _pipe_dbs = [("taxonomy", params.dbPath if params.dbPath and Path(params.dbPath).is_file()
                          else _dbp("UNITE_ITS1" if region == "ITS1" else "UNITE_ITS2"))]

    elif marker == "COX1":
        # ── COX1 metabarcoding pipeline ────────────────────────────────────
        cmd = [
            "Rscript", str(R_SCRIPTS_DIR / "cox1_pipeline.R"),
            "--input_dir",   input_dir,
            "--output_dir",  output_dir,
            "--truncLen_f",  str(params.truncLen_cox1_f),
            "--truncLen_r",  str(params.truncLen_cox1_r),
            "--maxEE_f",     str(params.maxEE_F),
            "--maxEE_r",     str(params.maxEE_R),
            "--codon_table", str(params.codon_table),
            "--min_length",  str(params.cox1_min_len),
            "--max_length",  str(params.cox1_max_len),
            "--threads",     str(params.nThreads),
            "--job_name",    params.job_name or job_id,
            "--topN",        str(params.topN),
            "--lulu",        str(params.run_lulu).upper(),
        ]
        if params.primer_f:
            cmd += ["--primer_f", params.primer_f]
        if params.primer_r:
            cmd += ["--primer_r", params.primer_r]
        cmd += ["--error_rate", str(params.cutadaptErrorRate),
                "--min_overlap", str(params.cutadaptOverlap)]
        if params.discardUntrimmed:
            cmd += ["--discard_untrimmed", "TRUE"]
        if params.metadata:
            cmd += ["--metadata", metadata_path]
        if db_paths_json:
            cmd += ["--db_paths", db_paths_json]
        # the MIDORI2 file picked in the UI (it used to be ignored)
        if params.dbPath and Path(params.dbPath).is_file():
            cmd += ["--dbPath", params.dbPath]
        cmd += ["--minBoot", str(params.minBoot)]
        _pipe_kind = "cox1"
        _pipe_dbs = [("taxonomy", params.dbPath if params.dbPath and Path(params.dbPath).is_file()
                      else _dbp("MIDORI2_COX1"))]

    elif marker == "ONT-WGS":
        # ── ONT whole-genome, bacterial isolates ────────────────────────────
        # Chunk merging, assembly, polishing, species ID, 16S, MLST, AMR,
        # virulence, plasmids and annotation — see ont_wgs_pipeline.py.
        # Heavy intermediates (merged reads, Flye/Medaka folders) go to the
        # upload side so the results folder — and its download zip — stays
        # the deliverable only.
        wgs_script = R_SCRIPTS_DIR.parent / "ont_wgs_pipeline.py"
        # not "dada2" (the default above): the post-run steps for amplicon tables —
        # MaAsLin 3, DADA2 provenance — must not run on a genome result
        _pipe_kind = "ont_wgs"
        try:
            _appv = json.loads((BASE_DIR.parent / "version.json").read_text())["version"]
        except Exception:
            _appv = ""
        cmd = [
            sys.executable, str(wgs_script),
            "--input",          input_dir,
            "--output",         output_dir,
            "--work_dir",       str(Path(input_dir) / "_wgs_work"),
            "--threads",        str(params.nThreads),
            "--job_name",       params.job_name or job_id,
            "--db_paths",       db_paths_json,
            "--min_read_len",   str(params.wgs_min_read_len),
            "--min_read_q",     str(params.wgs_min_read_q),
            "--genome_size",    params.wgs_genome_size or "auto",
            "--asm_coverage",   str(params.wgs_asm_coverage),
            "--read_type",      params.wgs_read_type or "auto",
            "--medaka_model",   params.wgs_medaka_model or "auto",
            "--medaka_bacteria", str(params.wgs_medaka_bacteria).lower(),
            "--verify_ani",     str(params.wgs_verify_ani).lower(),
            "--app_version",    _appv,
        ]
        if params.wgs_skip_medaka:
            cmd += ["--skip_medaka"]
        if not params.wgs_run_amr:
            cmd += ["--skip_amr"]
        if not params.wgs_run_vf:
            cmd += ["--skip_vf"]
        if not params.wgs_run_mobsuite:
            cmd += ["--skip_mobsuite"]
        if not params.wgs_run_checkm2:
            cmd += ["--skip_checkm2"]
        if not params.wgs_run_annotation:
            cmd += ["--skip_annotation"]
        if not params.wgs_run_typestrain:
            cmd += ["--skip_typestrain"]
        if not params.wgs_run_anib:
            cmd += ["--skip_anib"]
        if not params.wgs_run_tree:
            cmd += ["--skip_tree"]
        if not params.wgs_run_mapping:
            cmd += ["--skip_mapping"]
        if not params.wgs_run_readtax:
            cmd += ["--skip_readtax"]
        if params.wgs_keep_bam:
            cmd += ["--keep_bam"]
        cmd += ["--ts_max", str(max(3, min(25, int(params.wgs_ts_max or 10))))]
        cmd += ["--core_max", str(max(8, min(40, int(params.wgs_core_max or 20))))]
        cmd += ["--cgview_modes", ",".join(m for m in str(params.wgs_cgview_modes or "cog,genes").split(",")
                                           if m.strip() in ("cog", "genes")) or "cog,genes"]
        if params.wgs_keep_intermediate:
            cmd += ["--keep_intermediate"]
        if params.wgs_db_16s:
            cmd += ["--db_16s", params.wgs_db_16s]
        if params.wgs_sample_names:
            cmd += ["--sample_names", json.dumps(params.wgs_sample_names, ensure_ascii=False)]
        if (params.wgs_input_type or "auto") in ("reads", "assembly"):
            cmd += ["--input_type", params.wgs_input_type]
        if (params.wgs_kingdom or "bacteria") == "fungi":
            cmd += ["--kingdom", "fungi",
                    "--busco_lineage", re.sub(r"[^A-Za-z0-9_]", "", params.wgs_busco_lineage or "fungi") or "fungi",
                    "--augustus_species", re.sub(r"[^A-Za-z0-9_]", "", params.wgs_augustus_species or "auto") or "auto"]
        cmd += ["--short_min_len", str(max(20, int(params.wgs_short_min_len or 50))),
                "--short_min_q", str(max(5, min(40, int(params.wgs_short_min_q or 20)))),
                "--min_contig", str(max(200, int(params.wgs_min_contig or 500)))]
        if not params.wgs_short_polish:
            cmd += ["--skip_short_polish"]
        cmd += ["--assembler", params.wgs_assembler if params.wgs_assembler in ("unicycler", "both") else "default"]
        cmd += ["--tree_scope", "together" if params.wgs_tree_scope == "together" else "sample"]
        cmd += ["--annotator", params.wgs_annotator if params.wgs_annotator in ("prokka", "both") else "bakta"]
        _mr = _wgs_map_ref_arg(params.wgs_map_ref)
        if _mr:
            cmd += ["--map_ref", _mr]
        cmd += ["--map_genes", params.wgs_map_genes
                if params.wgs_map_genes in ("card", "amr", "vf", "all") else "card"]
        if (params.wgs_ref_genomes or "").strip():
            cmd += ["--ref_genomes", params.wgs_ref_genomes.strip()]
        if not params.wgs_run_serovar:
            cmd += ["--skip_serovar"]
        if not params.wgs_run_colistin:
            cmd += ["--skip_colistin"]
        if (params.wgs_colistin_refs or "").strip():
            cmd += ["--colistin_refs", params.wgs_colistin_refs.strip()]
        _pv = (params.wgs_provean_db or _provean_db()).strip()
        if _pv:
            cmd += ["--provean_db", _pv]
        for _flag, _on in (("--skip_card", params.wgs_run_card), ("--skip_mlst_tree", params.wgs_run_mlst_tree),
                           ("--skip_core_tree", params.wgs_run_core_tree), ("--skip_cog", params.wgs_run_cog),
                           ("--skip_cgview", params.wgs_run_cgview)):
            if not _on:
                cmd += [_flag]

    elif marker == "SANGER":
        # ── Sanger chromatograms: QC, F+R consensus, BLAST, trees — sanger_pipeline.py ──
        _pipe_kind = "sanger"
        try:
            _appv = json.loads((BASE_DIR.parent / "version.json").read_text())["version"]
        except Exception:
            _appv = ""
        cmd = [
            sys.executable, str(R_SCRIPTS_DIR.parent / "sanger_pipeline.py"),
            "--input", input_dir, "--output", output_dir,
            "--work_dir", str(Path(input_dir) / "_sanger_work"),
            "--threads", str(params.nThreads), "--app_version", _appv,
            "--blast", _sanger_blast(params.sanger_blast),
            "--form", "auto",
            # one tree per sample is the lab's report; 'auto' (per locus, split by genus) of older jobs
            # is run per sample too, so Run again gives the customer layout
            "--tree_scope", params.sanger_tree_scope if params.sanger_tree_scope == "locus" else "sample",
            "--tree_reference_count", str(max(0, min(60, int(params.sanger_tree_refs or 18)))),
            "--tree_max_per_species", str(max(1, min(60, int(params.sanger_tree_per_species or 1)))),
            "--req_min_coverage", str(max(0.0, min(100.0, float(20 if params.sanger_req_min_cov is None
                                                                else params.sanger_req_min_cov)))),
            "--min_trimmed_length", str(max(50, int(params.sanger_min_length or 200))),
            "--min_mean_q", str(max(5, int(params.sanger_min_q or 20))),
        ]
        if params.sanger_target:
            cmd += ["--target", params.sanger_target]
        if params.sanger_accessions:
            cmd += ["--accessions", params.sanger_accessions]
        if params.sanger_outgroup:
            cmd += ["--outgroup", params.sanger_outgroup]
        if params.sanger_keep_uncultured:
            cmd += ["--keep_uncultured"]
        if not params.sanger_tree:
            cmd += ["--skip_tree"]
        if not params.sanger_blast_refs:
            cmd += ["--no_blast_refs"]
        if params.sanger_species_identity and float(params.sanger_species_identity) > 0:
            cmd += ["--species_identity", str(float(params.sanger_species_identity))]
        if params.sanger_samples:
            _sf = Path(input_dir) / "sanger_samples.json"
            _sf.write_text(json.dumps(params.sanger_samples, ensure_ascii=False, indent=1))
            cmd += ["--samples", str(_sf)]

    elif marker == "ONT-LPCR":
        # ── ONT long-PCR target sequencing — longpcr_pipeline.py (v2.69) ─────────
        _pipe_kind = "longpcr"
        try:
            _appv = json.loads((BASE_DIR.parent / "version.json").read_text())["version"]
        except Exception:
            _appv = ""
        _lm = (params.lpcr_variant_mode or "consensus").lower()
        cmd = [
            sys.executable, str(R_SCRIPTS_DIR.parent / "longpcr_pipeline.py"),
            "--input", input_dir, "--output", output_dir,
            "--work_dir", str(Path(input_dir) / "_lpcr_work"),
            *(["--sample_names", json.dumps(params.sampleRenames, ensure_ascii=False)] if params.sampleRenames else []),
            "--threads", str(params.nThreads), "--app_version", _appv,
            "--job_name", params.job_name or job_id,
            "--variant_mode", _lm if _lm in ("consensus", "reference", "both") else "consensus",
            "--depth_threshold", str(max(1.0, float(params.lpcr_depth or 100))),
            "--min_q", str(max(0.0, min(40.0, float(10 if params.lpcr_min_q is None else params.lpcr_min_q)))),
            "--medaka", params.lpcr_medaka if params.lpcr_medaka in ("auto", "on", "off") else "auto",
            "--min_depth", str(max(1, int(20 if params.lpcr_min_depth is None else params.lpcr_min_depth))),
            "--min_alt", str(max(1, int(5 if params.lpcr_min_alt is None else params.lpcr_min_alt))),
            "--min_af", str(max(0.0, min(1.0, float(10 if params.lpcr_min_af is None else params.lpcr_min_af) / 100))),
            "--indel_min_af", str(max(0.0, min(1.0, float(20 if params.lpcr_indel_min_af is None
                                                           else params.lpcr_indel_min_af) / 100))),
            "--hp_max", str(max(2, int(5 if params.lpcr_hp_max is None else params.lpcr_hp_max))),
            "--group_id", str(max(0.80, min(0.999, float(params.lpcr_group_id or 0.96)))),
        ]
        if (params.lpcr_references or "").strip():
            cmd += ["--references", params.lpcr_references.strip()]
        _rt = (params.lpcr_read_type or "auto").lower()
        cmd += ["--read_type", _rt if _rt in ("auto", "ont", "short") else "auto"]
        _cr = (params.lpcr_crispr or "auto").lower()
        _ps = (params.lpcr_pam_side or "3prime").lower()
        cmd += ["--crispr", _cr if _cr in ("auto", "on", "off") else "auto",
                "--pam_side", _ps if _ps in ("3prime", "5prime") else "3prime",
                "--pam", re.sub(r"[^ACGTRYSWKMBDHVNacgtryswkmbdhvn]", "", params.lpcr_pam or "NGG") or "NGG",
                "--cut_offset", str(max(0, min(30, int(3 if params.lpcr_cut_offset is None
                                                       else params.lpcr_cut_offset)))),
                "--crispr_window", str(max(1, min(500, int(10 if params.lpcr_window is None
                                                           else params.lpcr_window))))]
        cmd += ["--sub_min_q", str(max(0, min(40, int(30 if params.lpcr_sub_min_q is None else params.lpcr_sub_min_q))))]
        if (params.lpcr_guide or "").strip():
            cmd += ["--guide", params.lpcr_guide.strip()[:4000]]
        # no guide used (the customer gives the expected positions instead): the window is the region
        # keeps what a spec can hold: sample and record names (# ( ) + / | too), the separators and the
        # dashes people type (– — − as well as -). Passed as --crispr_region=VALUE so a value that
        # happens to start with "-" is not read as another option, which made argparse end the job.
        _rg = re.sub(r"[^0-9A-Za-z_.=;:,#()+/|\-–—− ]", "", (params.lpcr_region or ""))[:2000].strip()
        if _rg:
            cmd += ["--crispr_region=" + _rg]
        if (params.lpcr_control or "").strip():
            cmd += ["--control", params.lpcr_control.strip()[:500]]

    elif marker == "SHOTGUN":
        # ── Shotgun metagenome — shotgun_pipeline.py (back in v2.80.0) ─────────
        # fastp / chopper + optional host removal, Kraken 2 + Bracken for the profile, then three
        # opt-in steps of its own: the read-based resistome (shotgun_amr), the HUMAnN function
        # profile (shotgun_func, holds the machine — see _is_exclusive) and MAG binning
        # (shotgun_mags). The tables it writes are asv_table.csv / taxonomy.csv, so the chart
        # editor, MaAsLin 3 and Download results work on it like an amplicon run.
        _pipe_kind = "shotgun"
        _k2 = _sg_kraken_db(params, _dbp)          # checked at POST /run (_shotgun_check)
        cmd = [
            sys.executable, str(R_SCRIPTS_DIR.parent / "shotgun_pipeline.py"),
            "--input_dir",  input_dir,
            "--output_dir", output_dir,
            "--platform",   "ont" if (params.sg_platform or "illumina") == "ont" else "illumina",
            "--kraken_db",  _k2,
            "--host",       params.sg_host or "none",
            "--threads",    str(params.nThreads),
            "--confidence", str(max(0.0, min(1.0, float(params.sg_confidence or 0)))),
            "--bracken_level", "G" if params.sg_bracken_level == "G" else "S",
            "--bracken_threshold", str(max(0, int(10 if params.sg_bracken_threshold is None
                                                   else params.sg_bracken_threshold))),
            "--min_len",    str(max(0, int(params.sg_min_len or 0))),
            "--min_q",      str(max(0.0, float(params.sg_min_q or 0))),
            "--min_abundance", str(max(0.0, min(100.0, float(params.sg_min_abundance or 0)))),
            "--db_paths",   db_paths_json,
            "--amr_min_identity", str(max(0.0, min(100.0, float(params.sg_amr_min_identity or 0)))),
            "--amr_min_breadth",  str(max(0.0, min(100.0, float(params.sg_amr_min_breadth or 0)))),
        ]
        if params.sg_memory_mapping:
            cmd += ["--memory_mapping"]
        if not params.sg_amr:
            cmd += ["--no_amr"]
        if params.sg_func:
            cmd += ["--func", "--func_panels", params.sg_func_panels or "gut,food,environment"]
        if params.sg_mags:
            cmd += ["--mags", "--mag_min_contig",
                    str(max(200, int(1500 if params.sg_mag_min_contig is None else params.sg_mag_min_contig)))]
            if params.sg_mag_polish:
                cmd += ["--mag_polish"]
        if metadata_path:
            cmd += ["--metadata", metadata_path]
        _pipe_dbs = [("kraken2", _k2)]

    elif marker == "POPGEN":
        # ── Population genomics (SNP), reference-based — popgen_pipeline.py ─────
        # BAMs, per-sample reads and the calling parts stay on the upload side (_popgen_work), so the
        # results folder and its zip hold the deliverable; the work folder is also what lets a stopped
        # run carry on (popgen_state.json).
        _pipe_kind = "popgen"
        try:
            _appv = json.loads((BASE_DIR.parent / "version.json").read_text())["version"]
        except Exception:
            _appv = ""
        cmd = [
            sys.executable, str(R_SCRIPTS_DIR.parent / "popgen_pipeline.py"),
            "--input", input_dir, "--output", output_dir,
            "--work_dir", str(Path(input_dir) / "_popgen_work"),
            *(["--sample_names", json.dumps(params.sampleRenames, ensure_ascii=False)] if params.sampleRenames else []),
            "--reference", _popgen_ref(params.pg_reference),
            "--refs_dir", str(BASE_DIR / "databases" / "popgen_refs"),
            "--job_name", params.job_name or job_id, "--threads", str(params.nThreads),
            "--parallel", str(max(0, int(params.pg_parallel or 0))),
            "--aligner", params.pg_aligner or "auto", "--caller", params.pg_caller or "bcftools",
            "--library", params.pg_library or "wgs",
            "--ploidy", str(params.pg_ploidy),
            "--qual", str(params.pg_qual), "--min_dp", str(params.pg_min_dp), "--max_dp", str(params.pg_max_dp),
            "--max_missing", str(params.pg_max_missing), "--maf", str(params.pg_maf),
            "--ld_window", str(params.pg_ld_window), "--ld_step", str(params.pg_ld_step), "--ld_r2", str(params.pg_ld_r2),
            "--pop_col", params.pg_pop_col or "group",
            "--k_min", str(params.pg_k_min), "--k_max", str(params.pg_k_max), "--bootstrap", str(params.pg_bootstrap),
            "--structure_snps", str(params.pg_structure_snps), "--structure_reps", str(params.pg_structure_reps),
            "--structure_burnin", str(params.pg_structure_burnin), "--structure_mcmc", str(params.pg_structure_mcmc),
            "--app_version", _appv,
        ]
        if metadata_path:
            cmd += ["--metadata", metadata_path]
        if not params.pg_tree:
            cmd += ["--no_tree"]
        if not params.pg_structure:
            cmd += ["--no_structure"]
        _rp = _popgen_ref(params.pg_reference)
        _pipe_dbs = [("reference", _rp)] if Path(_rp).is_file() else []

    elif marker in ("ONT-16S", "ONT16S", "ONT"):
        # ── ONT 16S pipeline via Emu ────────────────────────────────────────
        emu_script = R_SCRIPTS_DIR.parent / "emu_pipeline.py"
        # Lookup emu db from db_paths.json if ont_db_path not specified
        # Try: ont_db_path → emu_db_mar2026 → emu_silva → any key starting with "emu_"
        _emu_db_auto = ""
        try:
            _dp = json.loads(Path(db_paths_json).read_text()) if Path(db_paths_json).exists() else {}
            for _key in ("emu_db_mar2026", "emu_silva"):
                _v = _dp.get(_key, "")
                if _v and Path(_v).exists():
                    _emu_db_auto = _v
                    break
            if not _emu_db_auto:
                for _key, _v in _dp.items():
                    if _key.startswith("emu_") and _v and Path(_v).exists():
                        _emu_db_auto = _v
                        break
        except Exception:
            pass
        # The database the user chose wins. This used to read
        #   params.ont_db_path or _emu_db_auto or db_path
        # so whenever emu_db_mar2026 existed it was used no matter what was
        # selected, while run_params.json and Job Detail recorded the selection —
        # a run with emu_silva on record actually ran against emu_db_mar2026.
        # The auto-lookup is now only a fallback for a choice that is not an Emu
        # database at all, and it says so in the log.
        _chosen = params.ont_db_path or db_path or ""
        if _chosen and Path(_chosen).is_file():
            _chosen = str(Path(_chosen).parent)
        _chosen_is_emu = bool(_chosen) and (Path(_chosen) / "taxonomy.tsv").exists()
        if _chosen_is_emu:
            ont_db = _chosen
        else:
            ont_db = _emu_db_auto or _chosen
            if _emu_db_auto and _chosen:
                print(f"[emu] WARNING: {_chosen} is not an Emu database (no taxonomy.tsv) "
                      f"— using {ont_db} instead")
        print(f"[emu] database: {ont_db}")
        # Validate: if ont_db points to a FILE (e.g. species_taxid.fasta was selected),
        # use the parent directory instead
        if ont_db and Path(ont_db).is_file():
            print(f"[emu] WARNING: db_path pointed to a file, using parent dir: {ont_db}")
            ont_db = str(Path(ont_db).parent)
        # Also validate taxonomy.tsv exists in the resolved db dir
        if ont_db and not (Path(ont_db) / "taxonomy.tsv").exists():
            print(f"[emu] WARNING: taxonomy.tsv not found in {ont_db}")
        cmd = [
            sys.executable, str(emu_script),
            "--input",         input_dir,
            "--output",        output_dir,
            "--db_path",       ont_db,
            "--threads",       str(params.nThreads),
            "--region",        params.ont_region,
            "--min_abundance", str(params.ont_min_abundance),
            "--topN",          str(params.topN),
            "--marker",        params.marker,
            "--job_name",      params.job_name or job_id,
        ]
        if params.primer_f:
            cmd += ["--primer_f", params.primer_f]
        if params.primer_r:
            cmd += ["--primer_r", params.primer_r]
        if params.ont_chimera:
            cmd += ["--chimera"]
        cmd += ["--parallel", str(max(0, int(params.ont_parallel or 0)))]
        if _resume:
            cmd += ["--resume"]
        if params.metadata:
            cmd += ["--metadata", metadata_path]
        _pipe_kind = "emu"
        _pipe_dbs = [("taxonomy", ont_db)]

    elif marker == "PACBIO":
        # ── PacBio CCS long-read 16S pipeline ──────────────────────────────
        cmd = [
            "Rscript", str(R_SCRIPTS_DIR / "pacbio_pipeline.R"),
            "--input_dir",  input_dir,
            "--output_dir", output_dir,
            "--min_length", str(params.pb_min_len),
            "--max_length", str(params.pb_max_len),
            "--maxEE",      str(params.pb_maxEE),
            "--threads",    str(params.nThreads),
            "--region",     params.pb_region,
            "--job_name",   params.job_name or job_id,
            "--pool",       params.pool,
            "--dbPath",     db_path,
            "--minBoot",    str(params.minBoot),
            "--topN",       str(params.topN),
        ]
        if params.primer_f:
            cmd += ["--primer_f", params.primer_f]
        if params.primer_r:
            cmd += ["--primer_r", params.primer_r]
        if params.metadata:
            cmd += ["--metadata", metadata_path]
        if db_paths_json:
            cmd += ["--db_paths_json", db_paths_json]
        _pipe_kind = "pacbio"
        _pipe_dbs = [("taxonomy", db_path)]

    elif params.sequencerType == "qiime2_vsearch":
        # ── 16S / 12S / 18S-nema — QIIME2/VSEARCH OTU-picking pipeline ─────
        # Alternative engine to DADA2: mirrors a manually-run QIIME2/VSEARCH
        # OTU-clustering workflow. Calls vsearch/cutadapt/chopper directly
        # (no qiime CLI / conda env required). Taxonomy reference (ont_db_path)
        # accepts EITHER an Emu-format directory (sequences.fasta + seq2taxid.tsv
        # + taxonomy.tsv) OR a plain SILVA trainset .fa.gz file — same files the
        # DADA2 pipeline's own Taxonomy Database picker already uses.
        vsearch_script = R_SCRIPTS_DIR.parent / "qiime2_vsearch_pipeline.py"
        _vs_db_auto = ""
        try:
            _dp = json.loads(Path(db_paths_json).read_text()) if Path(db_paths_json).exists() else {}
            for _key in ("emu_db_mar2026", "emu_silva"):
                _v = _dp.get(_key, "")
                if _v and Path(_v).exists():
                    _vs_db_auto = _v
                    break
            if not _vs_db_auto:
                for _key, _v in _dp.items():
                    if _key.startswith("emu_") and _v and Path(_v).exists():
                        _vs_db_auto = _v
                        break
        except Exception:
            pass
        # Unlike the ONT-16S/Emu branch, a FILE path here is valid and meaningful
        # (a standalone SILVA trainset .fa.gz — see qiime2_vsearch_pipeline.py's
        # _assign_taxonomy_trainset_format) — so it's passed through as-is, not
        # collapsed to its parent directory.
        # The database the user chose wins; the Emu auto-pick is only a
        # fallback when nothing was chosen. It used to come BEFORE the user's
        # choice, so whenever an emu_* database existed it was used regardless,
        # while run_params.json recorded the selection (the same bug v2.12 fixed
        # in the Emu branch).
        vsearch_db = params.ont_db_path or db_path or _vs_db_auto
        if not (params.ont_db_path or db_path) and _vs_db_auto:
            print(f"[vsearch] no database chosen — using {_vs_db_auto}")

        cmd = [
            sys.executable, str(vsearch_script),
            "--input",          input_dir,
            "--output",         output_dir,
            "--db_path",        vsearch_db,
            "--threads",        str(params.nThreads),
            "--otu_similarity", str(params.otuSimilarity),
            "--unoise_alpha",   str(params.otuUnoiseAlpha),
            "--unoise_minsize", str(params.otuUnoiseMinsize),
            "--otu_merge_id",   str(params.otuMergeId or 0),
        ] + (["--ncbi_unassigned"] if params.ncbiUnassigned else []) + [
            "--min_len",        str(params.ontMinLen),
            "--max_len",        str(params.ontMaxLen),
            "--topN",           str(params.topN),
            "--marker",         params.marker,
            "--job_name",       params.job_name or job_id,
            "--cutadapt_error_rate", str(params.cutadaptErrorRate),
            "--cutadapt_overlap",    str(params.cutadaptOverlap),
        ]
        if params.primer_f:
            cmd += ["--primer_f", params.primer_f]
        if params.primer_r:
            cmd += ["--primer_r", params.primer_r]
        if params.metadata:
            cmd += ["--metadata", metadata_path]
        _pipe_kind = "qiime2_vsearch"
        _pipe_dbs = [("taxonomy", vsearch_db)]

    else:
        # ── 16S / 12S / 18S-nema — standard DADA2 pipeline ─────────────────
        _ran_dada2 = True
        _pipe_dbs = [("taxonomy", db_path)]
        cmd = [
            "Rscript", str(R_SCRIPTS_DIR / "dada2_pipeline.R"),
            "--input",         input_dir,      "--output",        output_dir,
            "--marker",        params.marker,  "--truncLen_F",    str(params.truncLen_F),
            "--truncLen_R",    str(params.truncLen_R),
            "--maxEE_F",       str(params.maxEE_F),
            "--maxEE_R",       str(params.maxEE_R),
            "--trimLeft_F",    str(params.trimLeft_F),
            "--trimLeft_R",    str(params.trimLeft_R),
            "--nbases",        str(int(params.nbases)),
            "--pool",          params.pool,
            "--chimeraMethod", params.chimeraMethod,
            "--taxDatabase",   params.taxDatabase,
            "--dbPath",        db_path,
            "--minBoot",       str(params.minBoot),
            "--topN",          str(params.topN),
            "--threads",       str(params.nThreads),
            "--metadata",      metadata_path,
            "--db_paths_json", db_paths_json,
        ]
        if (params.tax_method or "dada2") in ("blast", "both") and (params.marker or "").upper() == "12S":
            _bkey = "FISHMITO_CYTB" if (params.mito_gene or "").upper() == "CYTB" else "FISHMITO_12S"
            cmd += ["--tax_method", params.tax_method, "--blast_db", _dbp(_bkey),
                    "--blast_limit", params.blast_limit or "fish",
                    "--blast_ncbi", "TRUE" if params.blast_ncbi else "FALSE",
                    "--blast_id", params.blast_id or "98.5,95,90,85,80", "--python", sys.executable]
        if params.primer_f:
            cmd += ["--primer_f", params.primer_f]
        if params.primer_r:
            cmd += ["--primer_r", params.primer_r]
        cmd += ["--error_rate", str(params.cutadaptErrorRate),
                "--min_overlap", str(params.cutadaptOverlap)]
        if params.discardUntrimmed:
            cmd += ["--discard_untrimmed", "TRUE"]
        if params.run_tax4fun:
            cmd += ["--tax4fun", "TRUE"]
            if db_paths_json:
                cmd += ["--tax4fun_ref", ""]  # will be auto-detected from db_paths.json
        if (params.truncLenChecked or "") == "/".join(
                [str(params.truncLen_F), str(params.truncLen_R), params.primer_f or "", params.primer_r or ""]):
            cmd += ["--trunclen_checked", "TRUE"]        # still what was judged: not asked a second time in mid-run
        if params.sequencerType == "ont":
            cmd += ["--single_end", "TRUE"]
            cmd += ["--ont_minLen", str(params.ontMinLen),
                    "--ont_maxLen", str(params.ontMaxLen)]
        # ── QC / data-repair options ──────────────────────────────────
        cmd += ["--reorient",           str(params.reorient),
                "--reorient_ambiguous", str(params.reorientAmbiguous),
                "--reorient_min_pct",   str(params.reorientMinPct),
                "--offtarget_warn_pct", str(params.offtargetWarnPct)]
        if params.filterOfftarget:
            cmd += ["--filter_offtarget", "TRUE"]
        if params.decontam and params.decontam != "none" and params.controlSamples:
            cmd += ["--decontam",           params.decontam,
                    "--decontam_threshold", str(params.decontamThreshold),
                    "--control_samples",    ",".join(params.controlSamples)]

    # ── Read quality before the run (read_qc.py, a few seconds) ──────────────
    # Kept with the result so the report can show what the raw reads looked like
    # and whether truncLen matched them. Never stops a run.
    if marker not in ("ONT-WGS", "POPGEN", "SANGER", "ONT-LPCR", "SHOTGUN"):
        try:
            import read_qc
            with jobs_lock:
                jobs[job_id]["step_label"] = "Checking read quality..."
            _qc = read_qc.run(input_dir, params.primer_f or "", params.primer_r or "", None, n=20000,
                              fastqc_dir=str(Path(output_dir) / "qc" / "fastqc") if params.run_fastqc else None,
                              threads=max(1, int(params.nThreads or 1)),
                              single=(params.sequencerType or "illumina") != "illumina"
                              or marker in ("ONT-16S", "ONT16S", "ONT"))
            if _qc.get("suggestion") and _qc.get("platform") == "paired" and marker not in ("ITS", "ITS1", "ITS2"):
                # the report says what the data suggest: from the trimmed reads of every sample, not from the
                # raw length minus the primer (which knows nothing of spacers)
                try:
                    import trunc_advice
                    _ta = trunc_advice.advise(Path(input_dir), params_snapshot_of(params), params.sampleFileMap or None,
                                              threads=max(1, int(params.nThreads or 1)))
                    if _ta.get("truncLen_F") is not None:
                        _qc["suggestion"] = {"truncLen_F": _ta["truncLen_F"], "truncLen_R": _ta["truncLen_R"],
                                             "reason": _ta.get("reason", ""), "ok": _ta.get("ok"),
                                             "insert_len": (_ta.get("amplicon") or {}).get("longest"), "from": "trunc_advice"}
                except Exception as _te:
                    print(f"[trunc_advice] WARNING: {_te}")
            (Path(output_dir) / "qc").mkdir(exist_ok=True)
            (Path(output_dir) / "qc" / "read_qc.json").write_text(json.dumps(_qc))
        except Exception as _qe:
            print(f"[read_qc] WARNING: {_qe}")

    try:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, bufsize=1)
        with jobs_lock:
            jobs[job_id]["pid"] = proc.pid
        log_lines: list[str] = []
        save_counter = 0

        # ── Step timing tracking ──────────────────────────────────────
        step_history: list[dict] = []
        cur_step_label: str | None = None
        cur_step_start: float | None = None

        # a resumed run keeps the interrupted run's log above its own
        with open(log_file, "a" if _resume else "w") as lf:
            if _resume:
                lf.write("\n" + "=" * 60 + f"\nRESUMED {time.strftime('%Y-%m-%d %H:%M:%S')} — "
                         "finished samples of the run above are reused\n" + "=" * 60 + "\n")
                lf.flush()
            for raw in proc.stdout:  # type: ignore
                line = raw.rstrip()
                if not line:
                    continue
                lf.write(line + "\n"); lf.flush()

                if line.startswith("CHECKPOINT:"):
                    # R script hit a checkpoint — pause and show warning to user
                    try:
                        body = line[11:]  # "low_merge|{json}"
                        chk_type, chk_json = body.split("|", 1) if "|" in body else (body, "{}")
                        chk_data = json.loads(chk_json)
                        ctype = chk_type.strip()
                        # The label and log line depend on which checkpoint fired.
                        # "trunclen" is raised BEFORE filtering, while the settings
                        # can still be corrected for free; "low_merge" is raised
                        # after, once the reads are already gone.
                        if ctype == "trunclen":
                            fwd = chk_data.get("forward", {})
                            rev = chk_data.get("reverse", {})
                            label = "⚠️  truncLen too high — waiting for user decision"
                            note = (
                                f"⚠️ truncLen would discard most reads: "
                                f"F={fwd.get('current')} keeps {float(fwd.get('keep_pct') or 0):.1f}%, "
                                f"R={rev.get('current')} keeps {float(rev.get('keep_pct') or 0):.1f}%. "
                                f"Suggested: F={chk_data.get('suggest_F')} R={chk_data.get('suggest_R')}"
                            )
                            if chk_data.get("samples_lost_n"):
                                # every sample is measured since v2.85.4; name who would be lost
                                lost = chk_data.get("samples_lost") or []
                                names = ", ".join(str(x.get("sample")) for x in lost[:8] if isinstance(x, dict))
                                more = ", …" if int(chk_data.get("samples_lost_n") or 0) > len(lost[:8]) else ""
                                note += (f". {chk_data.get('samples_lost_n')} of "
                                         f"{chk_data.get('samples_checked')} samples would lose most of "
                                         f"their reads: {names}{more}")
                        else:
                            label = "⚠️  Low merge rate — waiting for user decision"
                            note = (
                                f"⚠️ Checkpoint: merged={chk_data.get('merged_pct',0):.1f}%, "
                                f"nonchim={chk_data.get('nonchim_pct',0):.1f}%"
                            )
                        with jobs_lock:
                            jobs[job_id]["status"]          = "waiting_checkpoint"
                            jobs[job_id]["step_label"]      = label
                            jobs[job_id]["checkpoint_type"] = ctype
                            jobs[job_id]["checkpoint_data"] = chk_data
                            log_lines.append(note)
                            jobs[job_id]["log_lines"] = log_lines[-500:]
                        save_jobs()
                    except Exception as e:
                        print(f"[checkpoint] parse error: {e}")

                elif line.startswith("OFFTARGET_WARN:"):
                    # A large share of reads came back as non-target (host /
                    # organelle DNA co-amplified by the primers). Surface it on
                    # the job so the UI can show it — otherwise the only clue is
                    # a big "Unclassified" bar that looks like a database problem.
                    try:
                        warn_data = json.loads(line[len("OFFTARGET_WARN:"):])
                        with jobs_lock:
                            jobs[job_id]["offtarget_warning"] = warn_data
                            log_lines.append(
                                f"⚠️ Off-target reads: {warn_data.get('pct', 0):.1f}% "
                                f"are not from the target group (host/organelle DNA)"
                            )
                            jobs[job_id]["log_lines"] = log_lines[-500:]
                        save_jobs()
                    except Exception as e:
                        print(f"[offtarget] parse error: {e}")

                elif line.startswith("ZERO_READ_SAMPLES:"):
                    # filterAndTrim() writes no output file for a sample whose
                    # reads all fail, and the pipeline now drops those instead
                    # of letting derepFastq() abort the run. Surface which ones
                    # went missing — a quietly shorter sample list is exactly
                    # the kind of thing that reaches a customer report unnoticed.
                    try:
                        zr = json.loads(line[len("ZERO_READ_SAMPLES:"):])
                        names = zr.get("samples") or []
                        with jobs_lock:
                            jobs[job_id]["zero_read_samples"] = zr
                            log_lines.append(
                                f"⚠️ {zr.get('dropped', len(names))} sample(s) had no reads "
                                f"pass the filter and were dropped: {', '.join(names)}. "
                                f"Continuing with {zr.get('kept')} sample(s). "
                                f"Check truncLen against the read lengths and the Step 1 primers."
                            )
                            jobs[job_id]["log_lines"] = log_lines[-500:]
                        save_jobs()
                    except Exception as e:
                        print(f"[zero-read] parse error: {e}")

                elif line.startswith("MERGE_CEILING_WARN:"):
                    # truncLen_F + truncLen_R - 12 is the longest insert that can
                    # merge. When the longest surviving ASV lands exactly on that
                    # number, longer amplicons were dropped with no error at all,
                    # and the run just looks like it had less diversity than it
                    # did. Surface it — reading it off the ASV length plot by eye
                    # is how this went unnoticed for two runs.
                    try:
                        mc = json.loads(line[len("MERGE_CEILING_WARN:"):])
                        with jobs_lock:
                            jobs[job_id]["merge_ceiling_warning"] = mc
                            bits = []
                            if mc.get("clipped_top"):
                                bits.append(
                                    f"longest ASV ({mc.get('max_asv')} bp) sits on the "
                                    f"{mc.get('ceiling')} bp merge ceiling"
                                )
                            if mc.get("clipped_bottom"):
                                bits.append(
                                    f"shortest ASV ({mc.get('min_asv')} bp) sits on truncLen_F"
                                )
                            # Only propose new truncLen values when the reads
                            # can actually carry them. The suggestion used to be
                            # "250 - primer length", which on a real V3-V4 run
                            # came out 7 bp above what the reverse reads allowed
                            # — the app would have talked the user into wiping
                            # their own run. R now reports at_max when the
                            # ceiling cannot be raised.
                            if mc.get("at_max"):
                                tail = (
                                    f". truncLen is already at this library's maximum "
                                    f"(F={mc.get('suggest_F')} R={mc.get('suggest_R')}, "
                                    f"ceiling {mc.get('suggest_ceiling')} bp) — it cannot be "
                                    f"raised. The amplicon is longer than these reads can span, "
                                    f"so report the clipping as a known limit of the library."
                                )
                            else:
                                tail = (
                                    f". Try truncLen_F={mc.get('suggest_F')} "
                                    f"truncLen_R={mc.get('suggest_R')} "
                                    f"(ceiling {mc.get('suggest_ceiling')} bp) with maxEE_R raised."
                                )
                                if not mc.get("measured", True):
                                    tail += (" These are estimated from read length minus primer "
                                             "length, not measured — check the read-length QC first.")
                            log_lines.append(
                                "⚠️ truncLen is clipping the amplicon: "
                                + "; ".join(bits)
                                + tail
                            )
                            jobs[job_id]["log_lines"] = log_lines[-500:]
                        save_jobs()
                    except Exception as e:
                        print(f"[merge_ceiling] parse error: {e}")

                elif line.startswith("PROGRESS:"):
                    try:
                        body = line[9:]
                        pct_str, label = body.split("|", 1) if "|" in body else (body, "")
                        new_label = label.strip()

                        # Detect step transition — new label = new step. A running count appended to the
                        # same step (emu_pipeline: '... — 7,000/24,008 reads (29%), ~12 min left') updates
                        # that step's label; it is not a step of its own.
                        _base = lambda x: re.sub(r"\s+—\s+[\d,]+/[\d,]+ reads\b.*$", "", x or "")
                        if new_label and cur_step_label and new_label != cur_step_label \
                                and _base(new_label) == _base(cur_step_label):
                            cur_step_label = new_label
                        elif new_label and new_label != cur_step_label:
                            if cur_step_label is not None:
                                step_history.append({
                                    "label":      cur_step_label,
                                    "started_at": cur_step_start,
                                    "ended_at":   time.time(),
                                    "status":     "completed",
                                })
                            cur_step_label = new_label
                            cur_step_start = time.time()

                        live_steps = step_history + (
                            [{"label": cur_step_label, "started_at": cur_step_start,
                              "ended_at": None, "status": "running"}]
                            if cur_step_label else []
                        )

                        with jobs_lock:
                            # Don't overwrite waiting_checkpoint status
                            if jobs[job_id].get("status") != "waiting_checkpoint":
                                jobs[job_id]["status"] = "running"
                            jobs[job_id]["progress"]     = int(pct_str)
                            jobs[job_id]["step_label"]   = new_label
                            jobs[job_id]["step_history"] = live_steps
                            if new_label:
                                log_lines.append(new_label)
                                jobs[job_id]["log_lines"] = log_lines[-500:]
                    except Exception:
                        pass
                else:
                    # Keep every non-empty output line (previously only lines matching
                    # a keyword shortlist were kept, which silently hid most of the
                    # pipeline's actual output from the UI). Capped at 500 most-recent
                    # lines per job to bound memory — full untruncated output still
                    # always goes to the on-disk log_file above regardless of this cap.
                    log_lines.append(line)
                    with jobs_lock:
                        jobs[job_id]["log_lines"] = log_lines[-500:]

                # Save to disk every ~20 lines
                save_counter += 1
                if save_counter % 20 == 0:
                    save_jobs()

        proc.wait(timeout=7200)
        now = time.time()

        # Close the last step
        if cur_step_label is not None:
            step_history.append({
                "label":      cur_step_label,
                "started_at": cur_step_start,
                "ended_at":   now,
                "status":     "completed" if proc.returncode == 0 else "error",
            })

        # ── Post-run extras ───────────────────────────────────────────────
        # PICRUSt2 and the chart tables are nice-to-haves that run AFTER the
        # pipeline has already succeeded and written its results — but they sit
        # inside the same try as the status decision below, so anything that
        # escapes here is caught by the outer handler and the job is marked
        # error, discarding a finished run.
        #
        # That is exactly what happened: the log read "dada2_pipeline.R
        # completed successfully", the output folder was written, and 21 minutes
        # of work was reported as a failure because of a NameError in an
        # if-condition two lines later. Whether the chart tables got built has
        # no bearing on whether the analysis ran.
        #
        # So nothing in here may reach the outer handler. A failure is recorded
        # against the job and written to the log, and the run keeps whatever
        # status the PIPELINE earned it.
        try:
          # ── provenance.json: tool versions + reference checksums ──────────
          if proc.returncode == 0:
              try:
                  import provenance as _prov
                  with jobs_lock:
                      jobs[job_id]["step_label"] = "Recording tool and database versions..."
                  _dbs = list(_pipe_dbs)
                  _spf = _prov.species_file_from_log(Path(output_dir))
                  if _spf:
                      _dbs.append(("species", _spf))
                  _xt = None
                  _prov.write(output_dir, _pipe_kind, _dbs, extra_tools=_xt)
              except Exception as _pe2:
                  print(f"[provenance] WARNING: {_pe2}")

          # ── PICRUSt2 functional prediction (post-pipeline) ────────────────
          if proc.returncode == 0 and params.run_picrust2:
              try:
                  from picrust2_pipeline import run_picrust2
                  with jobs_lock:
                      jobs[job_id]["step_label"] = "PICRUSt2 functional prediction..."
                      jobs[job_id]["progress"]   = 95

                  asv_fasta = str(Path(output_dir) / "asvs.fasta")
                  asv_table = str(Path(output_dir) / "asv_table.csv")
                  pic_out   = str(Path(output_dir) / "PICRUSt2")

                  if Path(asv_fasta).exists() and Path(asv_table).exists():
                      pic_result = run_picrust2(
                          job_id          = job_id,
                          asv_fasta       = asv_fasta,
                          asv_table_csv   = asv_table,
                          output_dir      = pic_out,
                          threads         = max(1, int(params.nThreads or 4)),
                      )
                      with jobs_lock:
                          jobs[job_id]["picrust2"] = pic_result
                  else:
                      with jobs_lock:
                          jobs[job_id]["picrust2"] = {
                              "success": False,
                              "message": "ASV FASTA or table not found — PICRUSt2 skipped"
                          }
              except Exception as e:
                  with jobs_lock:
                      jobs[job_id]["picrust2"] = {"success": False, "message": str(e)}

          # ── Auto-run viz_pipeline.R for DADA2 pipelines ──────────────────────
          # Generates r_tables/*.csv and r_plots/*.pdf used by Edit Charts.
          _viz_script = R_SCRIPTS_DIR / "viz_pipeline.R"
          # ITS, COX1 and PacBio write the same table layout as DADA2 from
          # v2.17, so they get the same statistics and chart tables (they used
          # to stop at alpha diversity). (Emu runs it inside emu_pipeline.py.)
          if proc.returncode == 0 and (_ran_dada2 or _pipe_kind in ("its", "cox1", "pacbio", "shotgun")) \
                  and _viz_script.exists():
              try:
                  with jobs_lock:
                      jobs[job_id]["step_label"] = "Building interactive charts (r_tables)..."
                      jobs[job_id]["progress"]   = 97
                  _viz_cmd = [
                      shutil.which("Rscript") or "Rscript",
                      str(_viz_script),
                      "--output_dir", output_dir,
                      "--marker",     params.marker,
                      "--threads",    str(params.nThreads),
                  ]
                  if metadata_path and Path(metadata_path).exists():
                      _viz_cmd += ["--metadata", metadata_path]
                  _viz_proc = subprocess.run(
                      _viz_cmd, capture_output=True, text=True, timeout=600
                  )
                  with open(log_file, "a") as _lf:
                      _lf.write("\n--- viz_pipeline.R ---\n")
                      if _viz_proc.stdout:
                          _lf.write(_viz_proc.stdout)
                      if _viz_proc.returncode != 0 and _viz_proc.stderr:
                          _lf.write("\n[viz ERROR]\n" + _viz_proc.stderr[-1000:])
                  if _viz_proc.returncode == 0:
                      print(f"[viz] r_tables/ populated for job {job_id}")
                  else:
                      print(f"[viz] WARNING: viz_pipeline.R exited {_viz_proc.returncode} for job {job_id}")
              except subprocess.TimeoutExpired:
                  print(f"[viz] WARNING: viz_pipeline.R timed out for job {job_id}")
              except Exception as _ve:
                  print(f"[viz] WARNING: viz_pipeline.R failed: {_ve}")

          # ── MaAsLin 3: every metadata variable at once ─────────────────────
          _ma_script = R_SCRIPTS_DIR / "maaslin3_run.R"
          if (proc.returncode == 0 and params.run_maaslin3 and _ma_script.exists()
                  and metadata_path and Path(metadata_path).exists()
                  and (Path(output_dir) / "asv_table.csv").exists()
                  and _pipe_kind in ("dada2", "its", "cox1", "pacbio", "emu", "qiime2_vsearch", "shotgun")):
              try:
                  with jobs_lock:
                      jobs[job_id]["step_label"] = "MaAsLin 3 differential abundance..."
                      jobs[job_id]["progress"]   = 98
                  _ma_cmd = [shutil.which("Rscript") or "Rscript", str(_ma_script),
                             "--output_dir", output_dir, "--metadata", metadata_path,
                             "--rank", params.maaslin_rank or "Genus",
                             "--threads", str(max(1, int(params.nThreads or 1)))]
                  if params.maaslin_fixed:
                      _ma_cmd += ["--fixed", params.maaslin_fixed]
                  if params.maaslin_random:
                      _ma_cmd += ["--random", params.maaslin_random]
                  if params.maaslin_reference:
                      _ma_cmd += ["--reference", params.maaslin_reference]
                  _ex = [x for x in list(params.controlSamples or []) + list(params.mockSamples or []) if x]
                  if _ex:
                      _ma_cmd += ["--exclude", ",".join(_ex)]
                  _ma = subprocess.run(_ma_cmd, capture_output=True, text=True, timeout=1800)
                  with open(log_file, "a") as _lf:
                      _lf.write("\n--- maaslin3_run.R ---\n" + (_ma.stdout or "")[-4000:])
                      if _ma.returncode != 0:
                          _lf.write("\n[maaslin3 ERROR]\n" + (_ma.stderr or "")[-1500:])
              except Exception as _me:
                  print(f"[maaslin3] WARNING: {_me}")

          # ── MaAsLin 3 on the function tables of a shotgun run ──────────────
          # The same script with --feature_table: pathways, KO and the gene panels, each into
          # r_tables/maaslin3_func_<tag>.csv, which the shotgun report reads. It never fails a run.
          if (proc.returncode == 0 and params.run_maaslin3 and _ma_script.exists()
                  and _pipe_kind == "shotgun" and params.sg_func
                  and metadata_path and Path(metadata_path).exists()):
              for _tag, _tbl in (("pathways", "r_tables/func_pathways.csv"), ("ko", "r_tables/func_ko.csv"),
                                 ("panels", "r_tables/func_panels.csv")):
                  if not (Path(output_dir) / _tbl).exists():
                      continue
                  try:
                      with jobs_lock:
                          jobs[job_id]["step_label"] = f"MaAsLin 3 on the function tables ({_tag})..."
                      _fa_cmd = [shutil.which("Rscript") or "Rscript", str(_ma_script),
                                 "--output_dir", output_dir, "--metadata", metadata_path,
                                 "--feature_table", str(Path(output_dir) / _tbl), "--tag", _tag,
                                 "--threads", str(max(1, int(params.nThreads or 1)))]
                      if params.maaslin_fixed:
                          _fa_cmd += ["--fixed", params.maaslin_fixed]
                      if params.maaslin_random:
                          _fa_cmd += ["--random", params.maaslin_random]
                      if params.maaslin_reference:
                          _fa_cmd += ["--reference", params.maaslin_reference]
                      _fa = subprocess.run(_fa_cmd, capture_output=True, text=True, timeout=1800)
                      with open(log_file, "a") as _lf:
                          _lf.write(f"\n--- maaslin3_run.R ({_tag}) ---\n" + (_fa.stdout or "")[-2500:])
                          if _fa.returncode != 0:
                              _lf.write("\n[maaslin3 ERROR]\n" + (_fa.stderr or "")[-1200:])
                  except Exception as _fe:
                      print(f"[maaslin3:{_tag}] WARNING: {_fe}")

        except Exception as _pe:
            _msg = f"Post-run step failed after a successful pipeline: {_pe}"
            print(f"[post] WARNING: {_msg}")
            try:
                with open(log_file, "a") as _lf:
                    _lf.write("\n[post-run WARNING] " + _msg + "\n")
            except Exception:
                pass
            with jobs_lock:
                jobs[job_id].setdefault("post_warnings", []).append(_msg)

        with jobs_lock:
            if jobs[job_id].get("status") in ("cancelled", "queued"):
                pass                    # stopped by the user, or already waiting to run again: not a failure
            elif proc.returncode == 0:
                jobs[job_id]["status"]   = "completed"
                jobs[job_id]["progress"] = 100
            else:
                jobs[job_id]["status"] = "error"
                with open(log_file) as lf:
                    jobs[job_id]["error"] = "".join(lf.readlines()[-30:])
            jobs[job_id]["finished_at"]  = now
            jobs[job_id]["step_history"] = step_history
            save_jobs()

    except subprocess.TimeoutExpired:
        with jobs_lock:
            jobs[job_id]["status"]      = "error"
            jobs[job_id]["error"]       = "Timeout — exceeded 2 hours"
            jobs[job_id]["finished_at"] = time.time()
            save_jobs()
    except Exception as e:
        with jobs_lock:
            jobs[job_id]["status"]      = "error"
            jobs[job_id]["error"]       = str(e)
            jobs[job_id]["finished_at"] = time.time()
            save_jobs()

# ── 3. Status ─────────────────────────────────────────────────────────────────
@app.get("/status/{job_id}")
def get_status(job_id: str):
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    return jobs[job_id]

# ── 4. Progress + logs ────────────────────────────────────────────────────────
@app.get("/progress/{job_id}")
def get_progress(job_id: str):
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})

    cpu_pct:     float | None = None
    ram_mb:      float | None = None
    ram_total_mb: float | None = None

    if jobs[job_id].get("status") == "running" and HAS_PSUTIL:
        try:
            pid = jobs[job_id].get("pid")

            # ── CPU: use system-wide measurement ───────────────────────────────
            # Per-process cpu_percent(interval=None) returns 0.0 on first call
            # for every newly-forked child (multithread R forks many short-lived
            # children). System-wide avoids this — and for single-job workloads
            # it accurately reflects what the pipeline is consuming.
            cpu_pct = round(psutil.cpu_percent(interval=None), 1)

            # ── RAM: sum parent + all children (recursive) ──────────────────────
            if pid:
                if pid not in _proc_cache:
                    _proc_cache[pid] = psutil.Process(pid)

                p = _proc_cache[pid]
                try:
                    children = p.children(recursive=True)
                except psutil.NoSuchProcess:
                    children = []

                # Cache new children so future cpu_percent calls have a baseline
                for child in children:
                    if child.pid not in _proc_cache:
                        try:
                            _proc_cache[child.pid] = child
                            child.cpu_percent(interval=None)   # establish baseline
                        except (psutil.NoSuchProcess, psutil.AccessDenied):
                            pass

                all_procs = [p] + [_proc_cache.get(c.pid, c) for c in children]
                ram_bytes = 0
                for pp in all_procs:
                    try:
                        if pp.is_running():
                            ram_bytes += pp.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                ram_mb = round(ram_bytes / 1024 / 1024, 1)
            else:
                # No PID yet — use system RAM used as fallback
                vm = psutil.virtual_memory()
                ram_mb = round(vm.used / 1024 / 1024, 1)

            # Always report machine totals for the UI
            vm_total     = psutil.virtual_memory()
            ram_total_mb = round(vm_total.total / 1024 / 1024, 1)

        except Exception:
            # Process may have ended — clean up cache
            if pid and pid in _proc_cache:
                del _proc_cache[pid]

    # Collect static machine info (available even when not running)
    cpu_info: dict = {}
    if HAS_PSUTIL:
        try:
            cpu_info = {
                "logical":  psutil.cpu_count(logical=True)  or 1,
                "physical": psutil.cpu_count(logical=False) or 1,
                "ram_total_mb": round(
                    psutil.virtual_memory().total / 1024 / 1024, 1),
            }
        except Exception:
            pass

    return {
        "percent":      jobs[job_id].get("progress", 0),
        "logs":         jobs[job_id].get("log_lines", []),
        "step_label":   jobs[job_id].get("step_label", ""),
        "cpu_pct":      cpu_pct,
        "ram_mb":       ram_mb,
        "ram_total_mb": ram_total_mb,
        "started_at":   jobs[job_id].get("started_at"),
        **cpu_info,
    }

# ── 5. Job detail (step breakdown) ───────────────────────────────────────────
@app.get("/detail/{job_id}")
def get_detail(job_id: str):
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Not found"})
    j = jobs[job_id]
    started  = j.get("started_at")
    finished = j.get("finished_at")
    total_secs = round(finished - started, 1) if started and finished and finished >= started \
        else None
    return {
        "status":       j.get("status"),
        "started_at":   started,
        "finished_at":  finished,
        "total_secs":   total_secs,
        "step_history": j.get("step_history", []),
        "error":        j.get("error", ""),
        "params":       j.get("params", {}),
        "run_at":       j.get("run_at"),
        "files":        j.get("files", []),
        "reoriented":   j.get("reoriented", False),
        "offtarget_warning": j.get("offtarget_warning"),
    }

# ── 5b. All jobs dashboard ────────────────────────────────────────────────────
# ── Pipelines the app no longer has ──────────────────────────────────────────
# There are none. Shotgun was the only one (hidden v2.46.0, back in v2.80.0), and its old jobs —
# never deleted from jobs_history.json or results/ — are listed and open again as they were.
_REMOVED_MARKERS: set = set()


def _visible_job(j: dict) -> bool:
    """False for a job of a pipeline the app no longer has."""
    if not _REMOVED_MARKERS:
        return True
    mk = j.get("marker") or (j.get("params") or {}).get("marker") or ""
    return str(mk).upper() not in _REMOVED_MARKERS


@app.get("/jobs")
def list_jobs():
    summary = []
    for jid, j in jobs.items():
        if not _visible_job(j):
            continue
        summary.append({
            "job_id":     jid,
            "job_name":   j.get("job_name", ""),
            "status":     j.get("status"),
            "progress":   j.get("progress", 0),
            "marker":     j.get("marker", "—"),
            "database":   j.get("database", "—"),
            "files":      j.get("files", []),
            "step_label": j.get("step_label", ""),
            "error":      j.get("error", ""),
            "started_at": j.get("started_at"),
            "finished_at": j.get("finished_at"),
            "owner":      j.get("owner", ""),
            "archive":    j.get("archive") or None,
        })
    return {"jobs": summary, "max_workers": MAX_WORKERS}

# ── 6. Cancel job ─────────────────────────────────────────────────────────────
def _stop_job_processes(job_id: str, pid: int | None, grace: float = 10.0) -> int:
    """End a job's pipeline and everything it started (R, Kraken 2, HUMAnN …): SIGTERM, then SIGKILL. The pid is
    trusted only while its command line names the job: after a restart it may be another program's. -> how many."""
    if not (pid and HAS_PSUTIL):
        return 0
    try:
        p = psutil.Process(int(pid))
        if not any(job_id in a for a in p.cmdline()):
            return 0
        procs = p.children(recursive=True) + [p]
    except (psutil.Error, ValueError):
        return 0
    for q in procs:
        try:
            q.terminate()
        except psutil.Error:
            pass
    for q in psutil.wait_procs(procs, timeout=grace)[1]:
        try:
            q.kill()
        except psutil.Error:
            pass
    return len(procs)

@app.delete("/jobs/{job_id}")
def cancel_job(job_id: str):
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    with jobs_lock:
        pid = jobs[job_id].get("pid")
        jobs[job_id]["status"]     = "cancelled"
        jobs[job_id]["step_label"] = "Cancelled by user"
        save_jobs()
    # the label alone left the program running, with its RAM and its place in the queue (until v2.86.7)
    threading.Thread(target=_stop_job_processes, args=(job_id, pid), daemon=True).start()
    return {"job_id": job_id, "status": "cancelled"}

# ── 6b. Checkpoint continue/abort ─────────────────────────────────────────────
@app.post("/jobs/{job_id}/checkpoint/continue")
def checkpoint_continue(job_id: str):
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    output_dir = jobs[job_id].get("output_dir", "")
    if not output_dir:
        return JSONResponse(status_code=400, content={"error": "No output dir"})
    # Write signal file — R script is polling for this
    signal_file = Path(output_dir) / "checkpoint_signal"
    signal_file.write_text("continue")
    with jobs_lock:
        jobs[job_id]["status"]     = "running"
        jobs[job_id]["step_label"] = "Continuing pipeline after checkpoint..."
        jobs[job_id].pop("checkpoint_data", None)
        jobs[job_id].pop("checkpoint_type", None)
        save_jobs()
    return {"ok": True, "message": "Pipeline continuing"}

@app.post("/jobs/{job_id}/checkpoint/abort")
def checkpoint_abort(job_id: str):
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    # only a job actually paused at a checkpoint: this had no status check at
    # all, so on a finished job it wrote a signal file into the result folder
    # (the backup drive, for an archived job) and relabelled it "cancelled"
    if jobs[job_id].get("status") != "waiting_checkpoint":
        return JSONResponse(status_code=400, content={"error":
            f"This job is not paused at a checkpoint (it is '{jobs[job_id].get('status')}')"})
    output_dir = jobs[job_id].get("output_dir", "")
    if output_dir:
        signal_file = Path(output_dir) / "checkpoint_signal"
        signal_file.write_text("abort")
    with jobs_lock:
        jobs[job_id]["status"]     = "cancelled"
        jobs[job_id]["step_label"] = "Aborted at checkpoint — adjust settings and re-run"
        jobs[job_id].pop("checkpoint_data", None)
        jobs[job_id].pop("checkpoint_type", None)
        save_jobs()
    return {"ok": True, "message": "Pipeline aborted"}

# ── 6b2. Resume an ONT 16S run that stopped part-way ---------------------------
RESUMABLE_MARKERS = ("ONT-16S", "ONT16S", "ONT")

def _emu_finished(out_dir: Path) -> int:
    d = out_dir / "emu_output"
    if not d.is_dir():
        return 0
    return sum(1 for s in d.iterdir() if s.is_dir() and any(s.glob("*rel-abundance*.tsv")))


@app.post("/jobs/{job_id}/resume")
def resume_job(job_id: str):
    """Carry on an ONT 16S (Emu) run that was cut off (server restart, Windows Update,
    power cut): same input files, same recorded settings, same results folder. Samples
    whose Emu tables are on disk are reused; only the rest run, then the tables and plots.
    Unlike /reset, nothing in the results folder is deleted."""
    j = jobs.get(job_id)
    if not j:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    blocked = _archive_blocks_run(job_id)
    if blocked:
        return blocked
    if j.get("status") not in ("error", "cancelled"):
        return JSONResponse(status_code=400, content={
            "error": f"Only a run that stopped can be resumed (this one is '{j.get('status')}')"})
    _names_carry(job_id)
    params_d = dict(j.get("params") or {})
    if (params_d.get("marker") or j.get("marker") or "").upper() not in RESUMABLE_MARKERS:
        return JSONResponse(status_code=400, content={"error": "Resume is available for ONT 16S runs"})
    out_dir = job_out(job_id)
    if not job_in(job_id).is_dir():
        return JSONResponse(status_code=400, content={"error": "The input files of this job are gone"})
    try:
        params = RunParams(**params_d)
    except Exception as e:
        return JSONResponse(status_code=400, content={"error": f"Recorded settings unreadable: {e}"})
    n_done = _emu_finished(out_dir)
    with jobs_lock:
        j["resume"]     = True
        j["status"]     = "queued"
        j["error"]      = None
        j["step_label"] = f"Resume queued — {n_done} sample(s) already finished are kept"
        j["queue_seq"]  = seq = time.time()
        save_jobs()
    executor.submit(run_r_pipeline, job_id, params, seq)
    return {"job_id": job_id, "status": "queued", "finished_samples": n_done}


def _addon_busy(job_id: str) -> str:
    """Why this job's results must not be cleared now: an add-on or a rename is working in them."""
    t = next((t for t in list(TASKS.values()) if t.get("job_id") == job_id
              and t.get("status") in ("queued", "running")), None)
    return f"{t.get('job_name') or 'an add-on'} is still queued or running on this job — run it again when that is done" \
        if t else ""


# ── 6c. Reset job to "uploaded" so it can be re-run with new params -----------
@app.post("/jobs/{job_id}/reset")
def reset_job(job_id: str):
    """
    Reset a paused/aborted/error job back to 'uploaded' so the user can
    re-submit it with adjusted parameters without re-uploading files.
    Clears results folder so the pipeline starts fresh.
    """
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})

    j = jobs[job_id]
    allowed = ("waiting_checkpoint", "cancelled", "error", "completed")
    if j.get("status") not in allowed:
        return JSONResponse(status_code=400,
                            content={"error": f"Cannot reset a job with status '{j.get('status')}'"})

    # A job whose files were moved to the backup drive has its output_dir
    # pointing THERE, and the rmtree below would delete the only copy of its
    # results — on a button whose warning says only that the current results are
    # replaced. The re-run would then read an empty uploads folder and produce
    # nothing, so there is no version of this that works: bring the job back
    # first and say so.
    blocked = _archive_blocks_run(job_id)
    if blocked:
        return blocked

    if _addon_busy(job_id):
        return JSONResponse(status_code=409, content={"error": _addon_busy(job_id)})
    _names_carry(job_id)            # the results about to go are what remembers an earlier rename

    # Write abort signal if pipeline is still waiting at checkpoint
    output_dir = j.get("output_dir", "")
    if output_dir:
        signal_file = Path(output_dir) / "checkpoint_signal"
        try:
            signal_file.write_text("abort")
        except Exception:
            pass
        # Remove results so R starts fresh
        try:
            shutil.rmtree(output_dir, ignore_errors=True)
        except Exception:
            pass

    with jobs_lock:
        jobs[job_id]["status"]          = "uploaded"
        jobs[job_id]["progress"]        = 0
        jobs[job_id]["step_label"]      = "Waiting to re-run..."
        jobs[job_id]["step_history"]    = []
        jobs[job_id]["log_lines"]       = []
        jobs[job_id].pop("checkpoint_data", None)
        jobs[job_id].pop("checkpoint_type", None)
        jobs[job_id].pop("output_dir", None)
        jobs[job_id].pop("error", None)
        jobs[job_id].pop("pid", None)
        save_jobs()

    return {"ok": True, "job_id": job_id, "status": "uploaded"}

# ── 6d. Get checkpoint data ────────────────────────────────────────────────────
@app.get("/jobs/{job_id}/checkpoint")
def get_checkpoint(job_id: str):
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    j = jobs[job_id]
    if j.get("status") != "waiting_checkpoint":
        return JSONResponse(status_code=400, content={"error": "No active checkpoint"})
    return {
        "checkpoint_type": j.get("checkpoint_type"),
        "checkpoint_data": j.get("checkpoint_data", {}),
    }

# ── 6e. PDF report ────────────────────────────────────────────────────────────
# Wraps report_builder.py, which is also a standalone CLI. The report is built on
# demand rather than at the end of a run: it is usually wanted over several runs
# finished at different times, and it should stay rebuildable without re-running
# anything. Everything it needs is already on disk in the result folders.
class ReportRequest(BaseModel):
    job_ids: List[str]
    title:    Optional[str] = None
    subtitle: Optional[str] = None
    company:  Optional[str] = None
    labels:   Optional[List[str]] = None
    top_asv:  int = 30          # 30 / 50 / 100 — only used by the single-run layout
    compare:  bool = False      # force the comparison layout on one folder
    format:   str = "pdf"       # "pdf" or "docx" (an editable Word file from the same HTML)
    group_col: Optional[str] = None        # one run: the grouping (metadata.csv column) to analyse
    groups:    Optional[List[str]] = None  # one run: report only the samples of these groups
    archaea:   bool = True                 # False: leave the archaea section out (a Bacteria-only project)
    samples:   Optional[Dict[str, List[str]]] = None   # {job id: samples to report}; a job not named = all
    per_sample: bool = True        # WGS: one report file per sample (a zip of them when several)
    genome_map: str = "both"       # WGS: the CGView map(s) shown — cog | genes | both


def _wgs_reports_zip(wr, each: list, req, app_name: str, out_dir_of: dict):
    """WGS: one report per sample — <job>_<sample>_report.pdf / .docx — in one zip.
    each: [(job id, sample)]; out_dir_of: {job id: result folder}."""
    import importlib, tempfile, zipfile as _zf
    tmp = Path(tempfile.mkdtemp(prefix="wgs_reports_"))
    word = (req.format or "pdf").lower() in ("docx", "word")
    try:
        if word:
            dx = importlib.reload(importlib.import_module("docx_export"))
        else:
            from weasyprint import HTML as _WH
    except ImportError:
        return JSONResponse(status_code=501, content={
            "error": ("python-docx is" if word else "weasyprint is") + " not installed in the backend environment",
            "hint": f"{sys.executable} -m pip install " + ("python-docx cairosvg" if word else "weasyprint")})
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"docx_export unavailable: {e}"})
    jobs_ = {k for k, _ in each}
    files = []
    for k, smp in each:
        lab = (jobs.get(k) or {}).get("job_name") or k
        stem = re.sub(r"[^A-Za-z0-9_.-]", "", (f"{lab}_{smp}" if len(jobs_) > 1 else smp).replace(" ", "_"))[:80] \
            + "_report"
        try:
            doc = wr.build_html(out_dir_of[k], title=req.title,
                                company="" if importlib.import_module("u2bio").is_u2bio(lab) else (req.company or ""),
                                app=app_name, subtitle=req.subtitle, samples=[smp], genome_map=req.genome_map)
            dest = tmp / (stem + (".docx" if word else ".pdf"))
            U2 = importlib.import_module("u2bio")
            if word:
                dx.html_to_docx(U2.brand(doc, "wgs", lab, word=True), dest)
            else:
                _WH(string=U2.brand(doc, "wgs", lab)).write_pdf(str(dest))
            files.append(dest)
        except Exception as e:
            (tmp / f"{stem}_ERROR.txt").write_text(f"{type(e).__name__}: {e}\n")
            files.append(tmp / f"{stem}_ERROR.txt")
    zstem = re.sub(r"[^A-Za-z0-9_.-]", "", "_".join(((jobs.get(k) or {}).get("job_name") or k)
                                                     for k in dict.fromkeys(k for k, _ in each)).replace(" ", "_"))[:60]
    zpath = Path(tempfile.gettempdir()) / "amplicon_reports" / f"{zstem}_reports.zip"
    zpath.parent.mkdir(exist_ok=True)
    with _zf.ZipFile(zpath, "w", _zf.ZIP_DEFLATED) as z:
        for f in files:
            z.write(f, f.name)
    shutil.rmtree(tmp, ignore_errors=True)
    return FileResponse(str(zpath), media_type="application/zip", filename=zpath.name)


def _sanger_customer_report(sr, out: Path, jid: str, order: str, samples, fmt):
    """Sanger, U2Bio order: the chosen samples' customer reports (MOLECULAR IDENTIFICATION REPORT, each starting
    at Page 1), then the run's full results on U2Bio's letterhead — read QC, chromatograms, forward + reverse
    consensus, BLAST hits, trees, methods — so the customer gets every result. One PDF (or Word)."""
    import tempfile
    out = Path(out)
    stem = re.sub(r"[^A-Za-z0-9_.-]", "", (order or jid).replace(" ", "_"))[:60] + "_MOLECULAR_IDENTIFICATION_REPORT"
    try:
        sids = sr.customer_samples(out, samples)
        full = sr.build_html(out, company="", samples=sids, order_id=order)
        if (fmt or "pdf").lower() in ("docx", "word"):
            cust = sr.build_customer_html(out, sids, order_id=order, word=True)
            m = re.search(r"<body\b[^>]*>(.*)</body>", sr.U2.brand(full, "sanger_run", order, word=True), re.S | re.I)
            if m:
                cust = cust.replace("</body>", '<div class="pb"></div>' + m.group(1) + "</body>")
            return _report_docx(cust, stem)
        from weasyprint import HTML as _WH
        docs = [_WH(string=sr.build_sample_html(out, sid, order_id=order), base_url=str(out)).render() for sid in sids]
        docs.append(_WH(string=sr.U2.brand(full, "sanger_run", order), base_url=str(out)).render())
        pdf_path = Path(tempfile.gettempdir()) / "amplicon_reports" / f"{stem}.pdf"
        pdf_path.parent.mkdir(exist_ok=True)
        docs[0].copy([pg for d in docs for pg in d.pages]).write_pdf(str(pdf_path))
    except ValueError as e:
        return JSONResponse(status_code=400, content={"error": str(e)})
    except ImportError:
        return JSONResponse(status_code=501, content={"error": "weasyprint is not installed in the backend environment"})
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"Sanger customer report failed: {e}"})
    return FileResponse(str(pdf_path), media_type="application/pdf", filename=pdf_path.name)


def _report_docx(doc: str, stem: str, kind: str = ""):
    """The report as a Word file. docx_export is reloaded on every call, like
    report_builder, so a fix there needs no backend restart. kind: the U2Bio letterhead's title, put on
    when the report's order is U2Bio's (u2bio.use() set by the caller)."""
    import importlib, tempfile
    if kind:
        doc = importlib.import_module("u2bio").brand(doc, kind, word=True)
    try:
        dx = importlib.import_module("docx_export")
        importlib.reload(dx)
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"docx_export unavailable: {e}"})
    out_dir = Path(tempfile.gettempdir()) / "amplicon_reports"
    out_dir.mkdir(exist_ok=True)
    path = out_dir / f"{stem}.docx"
    try:
        importlib.invalidate_caches()
        dx.html_to_docx(doc, path)
    except dx.MissingDependency as e:
        return JSONResponse(status_code=501, content={
            "error": f"{e} is not installed in the environment the backend runs in",
            "hint": f"{sys.executable} -m pip install python-docx cairosvg",
            "python": sys.executable})
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"Word build failed: {e}"})
    return FileResponse(str(path), filename=path.name, media_type=(
        "application/vnd.openxmlformats-officedocument.wordprocessingml.document"))


# ── 6f. Customer report (12S / CytB, the lab's per-sample format) ─────────────
# custom_report.py runs FastQC, fastp and the R figures, so it takes minutes: it is
# built in a background thread and polled. Result: <job>/customer_report.zip.
CUSTOM_REPORTS: dict = {}
_CUSTOM_LOCK = threading.Lock()
_JOB_ID_RE = re.compile(r"[A-Za-z0-9_-]{1,80}")


def _custom_out(job_id: str) -> Path:
    j = jobs.get(job_id) or {}
    return job_out(job_id)


def _custom_name(job_id: str) -> str:
    j = jobs.get(job_id) or {}
    return (re.sub(r"[^A-Za-z0-9_.-]+", "_", j.get("job_name") or job_id)[:60] or job_id) + "_customer_report"


def _custom_state(job_id: str) -> dict:
    """In-memory state, or — after a backend restart — the zip already on disk."""
    st = CUSTOM_REPORTS.get(job_id)
    if st:
        return st
    z = _custom_out(job_id) / "customer_report.zip"
    if z.exists():
        return {"status": "done", "zip": str(z), "name": _custom_name(job_id), "recovered": True}
    return {"status": "none"}


# Pipelines the customer report knows how to describe truthfully.
_CUSTOM_MARKERS = ("12S", "16S", "ONT-16S", "ONT16S", "ONT", "18S", "18S-NEMA", "COX1", "COI")


class CustomReportRequest(BaseModel):
    samples: Optional[List[str]] = None   # None = every sample of the run
    split: bool = True                    # one package per sample (samples of different customers)


# Download results only (amp_combined: tables, figures and the run report, which knows these runs); the
# customer report's own text (custom_report.py) does not describe them.
_PKG_ONLY_MARKERS = ("ITS", "ITS1", "ITS2", "PACBIO")


def _summary_pipeline(out_dir: Path) -> str:
    try:
        return str(json.loads((Path(out_dir) / "summary.json").read_text()).get("pipeline") or "")
    except Exception:
        return ""


def _custom_check(job_id: str, packages: bool = False):
    """(out_dir, None) or (None, error response). packages: Download results, which also covers
    ITS Illumina (DADA2 + UNITE) and PacBio full-length 16S."""
    if not _JOB_ID_RE.fullmatch(job_id):
        return None, JSONResponse(status_code=400, content={"error": "bad job id"})
    out_dir = _custom_out(job_id)
    if not (out_dir / "asv_table.csv").exists():
        return None, JSONResponse(status_code=400, content={
            "error": "this job has no ASV table (not a finished amplicon run)"})
    marker, seq = "", ""
    for f in ("run_params.json", "summary.json"):
        try:
            d = json.loads((out_dir / f).read_text())
            marker = marker or str(d.get("marker") or "")
            seq = seq or str(d.get("sequencerType") or "")
        except Exception:
            pass
    marker = marker or str((jobs.get(job_id) or {}).get("marker") or "")
    try:
        pipe = str(json.loads((out_dir / "summary.json").read_text()).get("pipeline") or "")
    except Exception:
        pipe = ""
    if packages and (marker.upper() == "SHOTGUN" or pipe == "shotgun"):
        return out_dir, None                  # shotgun metagenome: Download results (no customer report text)
    if marker.upper() in ("ITS1", "ITS2", "ITS") and pipe == "qiime2_vsearch":
        return out_dir, None                  # Nanopore ITS through VSEARCH + UNITE
    if packages and (marker.upper() in _PKG_ONLY_MARKERS or pipe.startswith("pacbio") or pipe == "its"):
        return out_dir, None                  # ITS Illumina (DADA2) / PacBio: Download results
    if marker.upper() not in _CUSTOM_MARKERS:
        return None, JSONResponse(status_code=400, content={
            "error": f"the customer report covers 12S / CytB, 16S, ONT 16S, 18S and COI runs, not {marker or 'this run'}"})
    # 16S / 12S text describes paired Illumina reads through DADA2; ONT-through-DADA2 and
    # VSEARCH OTU runs of those markers would get sentences about steps they never had.
    if marker.upper() in ("16S", "12S", "18S", "18S-NEMA", "COX1", "COI") and (seq or "illumina").lower() != "illumina":
        return None, JSONResponse(status_code=400, content={
            "error": f"the customer report covers Illumina DADA2 runs of {marker}; this run used sequencerType={seq}"})
    return out_dir, None


@app.get("/custom_report/{job_id}/samples")
def custom_report_samples(job_id: str):
    out_dir, err = _custom_check(job_id)
    if err:
        return err
    try:
        import importlib
        ad = importlib.reload(importlib.import_module("amp_data"))
        run = ad.load_run(out_dir)
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"cannot read this run: {e}"})
    return {"kind": run.kind, "samples": [{"name": s, "reads": run.tracking[s].get("raw_data"),
                                           "assigned": run.tracking[s].get("Nonchim")} for s in run.samples]}


@app.post("/custom_report/{job_id}")
def start_custom_report(job_id: str, req: Optional[CustomReportRequest] = None):
    busy = _archive_busy_block(job_id)
    if busy:
        return busy
    req = req or CustomReportRequest()
    out_dir, err = _custom_check(job_id)
    if err:
        return err
    if req.samples is not None:
        if not req.samples:
            return JSONResponse(status_code=400, content={"error": "pick at least one sample"})
        try:
            import importlib
            known = set(importlib.reload(importlib.import_module("amp_data")).load_run(out_dir).samples)
        except Exception as e:
            return JSONResponse(status_code=500, content={"error": f"cannot read this run: {e}"})
        bad = [x for x in req.samples if x not in known]
        if bad:
            return JSONResponse(status_code=400, content={"error": f"not in this run: {', '.join(bad)}"})
    name = _custom_name(job_id)[:-len("_customer_report")]
    want = {"samples": list(dict.fromkeys(req.samples)) if req.samples else None, "split": bool(req.split)}
    with _CUSTOM_LOCK:
        cur = CUSTOM_REPORTS.get(job_id) or {}
        if cur.get("status") == "running":
            if cur.get("request") == want:
                return {"status": "running"}
            return JSONResponse(status_code=409, content={
                "error": "another customer report of this run is being built (other samples or mode) — try again "
                         "when it is done", "running": cur.get("request")})
        CUSTOM_REPORTS[job_id] = {"status": "running", "started": time.time(), "name": name + "_customer_report",
                                  "request": want}

    def _work():
        import importlib
        try:
            for m in ("amp_data", "qc_tools", "amplicon_excel", "custom_report"):
                importlib.reload(importlib.import_module(m))
            importlib.import_module("u2bio").use((jobs.get(job_id) or {}).get("job_name") or "")   # U2Bio letterhead
            import custom_report as _cr
            dest = out_dir / "customer_report"
            shutil.rmtree(dest, ignore_errors=True)
            res = _cr.build(out_dir, job_in(job_id), dest, job_label=name, samples=want["samples"],
                            split=want["split"])
            CUSTOM_REPORTS[job_id].update({"status": "done", "zip": res.get("zip"),
                                           "warnings": [v for k, v in res.items() if k.endswith("_error")]})
        except Exception as e:
            import traceback
            traceback.print_exc()
            CUSTOM_REPORTS[job_id].update({"status": "error", "error": str(e)})
    threading.Thread(target=_work, daemon=True).start()
    return {"status": "running"}


@app.get("/custom_report/{job_id}")
def custom_report_status(job_id: str):
    if not _JOB_ID_RE.fullmatch(job_id):
        return JSONResponse(status_code=400, content={"error": "bad job id"})
    st = dict(_custom_state(job_id))
    st.pop("zip", None)
    return st


@app.get("/custom_report/{job_id}/download")
def custom_report_download(job_id: str):
    if not _JOB_ID_RE.fullmatch(job_id):
        return JSONResponse(status_code=400, content={"error": "bad job id"})
    st = _custom_state(job_id)
    z = st.get("zip")
    if not z or not Path(z).exists():
        return JSONResponse(status_code=404, content={"error": "no customer report built for this job yet"})
    return FileResponse(z, filename=f"{st.get('name', job_id)}.zip", media_type="application/zip")


_ZIP_LOCKS: dict = {}

# -- Add-on tasks on a finished job (read-based taxonomy, result packages) ------
# They wait in the same queue as jobs (GATE), so they never run beside a job when
# the queue allows one at a time. Kept in memory: after a restart, start them again.
TASKS: dict = {}
TASKS_LOCK = threading.Lock()


def _job_out(jid: str) -> Path:
    return Path((jobs.get(jid) or {}).get("output_dir") or str(RESULTS_DIR / jid))


def _task_runner(t: dict, work, seq: float, light: bool = False):
    tid = t["task_id"]

    def _cancelled():
        return t.get("status") == "cancelled"

    def _waiting(label):
        t["step_label"] = label

    try:
        if not GATE.enter(tid, False, _cancelled, _waiting, seq=seq, light=light):
            return
        t.update(status="running", started_at=time.time(), step_label="Starting...")
        try:
            work(t)
            if t["status"] == "running":
                t.update(status="done", progress=100, step_label="Done", finished_at=time.time())
        except Exception as e:
            if t.get("status") != "cancelled":
                import traceback
                traceback.print_exc()
                t.update(status="error", error=str(e), step_label="Failed", finished_at=time.time())
        finally:
            GATE.leave(tid)
    finally:
        t["in_gate"] = False             # the same task id may be queued again from now on


def _submit_task(job_id: str, kind: str, label: str, work, request=None, light: bool = False):
    """Queue an add-on task; the same request while it waits/runs returns the running one,
    a different one → 409."""
    busy = _archive_busy_block(job_id)
    if busy:
        return busy                     # the mover is about to copy this folder
    tid = f"{job_id}~{kind}"
    with TASKS_LOCK:
        cur = TASKS.get(tid)
        if cur and cur["status"] in ("queued", "running"):
            if cur.get("request") == request:
                return cur
            return JSONResponse(status_code=409, content={
                "error": f"{cur['job_name']} is already queued or running — try again when it is done"})
        if cur and cur.get("in_gate"):
            return JSONResponse(status_code=409, content={
                "error": "the cancelled run is still stopping — try again in a few seconds"})
        TASKS[tid] = {"task_id": tid, "job_id": job_id, "kind": kind, "request": request,
                      "job_name": f"{(jobs.get(job_id) or {}).get('job_name') or job_id} · {label}",
                      "marker": (jobs.get(job_id) or {}).get("marker", ""), "status": "queued",
                      "step_label": "Queued", "progress": 0, "run_at": time.time(), "in_gate": True}
        t = TASKS[tid]
    executor.submit(_task_runner, t, work, time.time(), light)
    return t


def _task_view(t: dict) -> dict:
    return {k: v for k, v in t.items() if k not in ("request", "in_gate")}


def _run_streaming(t: dict, cmd: list, log_path: Path):
    """Run a helper script in its own process group; PROGRESS:pct|label lines move the task's
    bar. Cancel kills the whole group (kraken2 / centrifuger children too) at once, not at
    the script's next output line."""
    import signal
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "a", errors="replace") as lf:
        lf.write(f"\n### {time.strftime('%Y-%m-%d %H:%M:%S')}  {' '.join(map(str, cmd))}\n")
        p = subprocess.Popen([str(c) for c in cmd], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             text=True, errors="replace", bufsize=1, start_new_session=True)
        t["pid"] = p.pid
        stop = threading.Event()

        def _watch():
            while not stop.wait(2):
                if t.get("status") == "cancelled" and p.poll() is None:
                    try:
                        os.killpg(p.pid, signal.SIGTERM)
                        time.sleep(10)
                        if p.poll() is None:
                            os.killpg(p.pid, signal.SIGKILL)
                    except (ProcessLookupError, PermissionError):
                        pass
                    return
        threading.Thread(target=_watch, daemon=True).start()
        try:
            for line in p.stdout:
                lf.write(line)
                if line.startswith("PROGRESS:"):
                    pct, _, lab = line[9:].strip().partition("|")
                    try:
                        t["progress"] = int(float(pct))
                    except ValueError:
                        pass
                    if lab:
                        t["step_label"] = lab
        finally:
            rc = p.wait()
            stop.set()
    t.pop("pid", None)
    return rc


def _wgs_kingdom(out: Path) -> str:
    try:
        return json.loads((out / "summary.json").read_text()).get("kingdom") or "bacteria"
    except Exception:
        return "bacteria"


def _wgs_check(job_id: str):
    if not _JOB_ID_RE.fullmatch(job_id):
        return None, JSONResponse(status_code=400, content={"error": "bad job id"})
    out = _job_out(job_id)
    if not (out / "wgs_results.json").exists():
        return None, JSONResponse(status_code=404, content={"error": "not a finished ONT-WGS job"})
    if (jobs.get(job_id) or {}).get("status") in ("queued", "running"):
        return None, JSONResponse(status_code=409, content={"error": "the job itself is still running"})
    return out, None


class ReadtaxRequest(BaseModel):
    samples: Optional[List[str]] = None


# ── Population genomics (SNP) ─────────────────────────────────────────────────
_POPGEN_REFS = BASE_DIR / "databases" / "popgen_refs"
_ACC_RE = re.compile(r"GC[AF]_\d{9}\.\d+")


def _popgen_ref(ref: str) -> str:
    """A reference as the pipeline takes it: an accession as it is, a name of databases/popgen_refs/<name>/genome.fa,
    or a FASTA path."""
    ref = (ref or "").strip()
    if _ACC_RE.fullmatch(ref):
        return ref
    cached = _POPGEN_REFS / ref / "genome.fa"
    if ref and "/" not in ref and "\\" not in ref and cached.exists():
        return str(cached)
    if re.match(r"^[A-Za-z]:[\\/]", ref) or ref.startswith("\\\\"):     # a Windows path typed in the console
        return str(_to_wsl_path(ref))
    return ref


def _sg_kraken_db(params, dbp) -> str:
    """The Kraken 2 index this run uses: the one picked in the form, else kraken2_db of db_paths.json."""
    pick = (getattr(params, "sg_kraken_db", "") or "").strip()
    if pick:
        pick = str(_to_wsl_path(pick)) if re.match(r"^[A-Za-z]:[\\/]", pick) or pick.startswith("\\\\") else pick
        if Path(pick).is_dir():
            return pick
    return dbp("kraken2_db")


def _longpcr_check(params, job_id: str) -> str:
    """'' when the reference of a Long-PCR job can be read, else why not: a run without one used to finish
    with "references: none" and no CRISPR analysis."""
    import ref_text
    d = job_in(job_id)
    if not d.is_dir():
        return ""                       # said by the checks of the upload itself
    crispr = (params.lpcr_crispr or "auto").lower() != "off" and (
        (params.lpcr_guide or "").strip() or (params.lpcr_region or "").strip() or (params.lpcr_crispr or "").lower() == "on")
    mode = (params.lpcr_variant_mode or "consensus").lower()
    return ref_text.problem(params.lpcr_references, [f.name for f in d.iterdir()],
                            "The CRISPR analysis" if crispr else
                            "Reporting variants against a reference" if mode in ("reference", "both") else "")


def _shotgun_check(params) -> str:
    """'' when the shotgun settings can run, else why not."""
    def _dbp(key):
        try:
            v = json.loads(Path(params.db_paths_json or (BASE_DIR / "databases" / "db_paths.json")).read_text()).get(key, "")
            return v if v and Path(v).exists() else ""
        except Exception:
            return ""
    pick = (getattr(params, "sg_kraken_db", "") or "").strip()
    db = _sg_kraken_db(params, _dbp)
    if pick and db != pick and not Path(pick).is_dir():
        return (f"Kraken 2 index not found: {pick}. Give the folder that holds hash.k2d, or pick one "
                "of the indexes listed in the form.")
    if not db:
        return ("No Kraken 2 index on this computer. Run setup_shotgun.sh to install one, or pick an "
                "index in the form (it is registered as kraken2_db in databases/db_paths.json).")
    if not (Path(db) / "hash.k2d").exists() and not list(Path(db).glob("*.k2d")):
        return f"{db} does not look like a Kraken 2 index (no .k2d files in it)."
    if (params.sg_platform or "illumina") not in ("illumina", "ont"):
        return "sg_platform must be illumina or ont"
    if (params.sg_bracken_level or "S") not in ("S", "G"):
        return "sg_bracken_level must be S (species) or G (genus)"
    host = (params.sg_host or "none").strip()
    if host not in ("none", "human", "mouse") and not Path(host).is_file():
        return f"Host genome not found: {host} (none, human, mouse, or a FASTA path on this computer)"
    if not (0 <= float(params.sg_confidence or 0) <= 1):
        return "Kraken 2 confidence is 0 to 1"
    if not (0 <= float(params.sg_min_abundance or 0) <= 100):
        return "The minimum abundance is a percentage, 0 to 100"
    if params.sg_func:
        try:
            import shotgun_func as _SF
            bad = [x.strip() for x in str(params.sg_func_panels or "").split(",")
                   if x.strip() and x.strip() not in _SF.PANEL_SETS]
            if bad:
                return ("Gene panel" + ("s" if len(bad) > 1 else "") + " not known: " + ", ".join(bad)
                        + " — the panels are " + ", ".join(_SF.PANEL_SETS) + ".")
        except Exception:
            pass
    return ""


def _popgen_check(params) -> str:
    """'' when the population-genomics settings can run, else why not."""
    ref = (params.pg_reference or "").strip()
    if not ref:
        return "Give the reference genome: a FASTA path on this machine or an NCBI assembly accession (GCF_/GCA_)."
    r = _popgen_ref(ref)
    if not _ACC_RE.fullmatch(r) and not Path(r).is_file():
        return f"Reference not found: {ref} (a FASTA path on this machine, a reference listed in databases/popgen_refs, or GCF_/GCA_ accession)"
    if (params.sequencerType or "illumina") != "illumina":
        return "Population genomics takes Illumina paired-end reads."
    if (params.pg_library or "wgs") not in ("wgs", "ddrad"):
        return "pg_library must be wgs or ddrad"
    if params.pg_caller not in ("bcftools", "gatk"):
        return "pg_caller must be bcftools or gatk"
    if params.pg_aligner not in ("auto", "bwa-mem2", "bwa"):
        return "pg_aligner must be auto, bwa-mem2 or bwa"
    if int(params.pg_ploidy) not in (1, 2):
        return "ploidy must be 1 (haploid, e.g. most fungi) or 2 (diploid)"
    if not (0 <= params.pg_max_missing <= 1 and 0 <= params.pg_maf < 0.5 and 0 < params.pg_ld_r2 <= 1):
        return "missing share 0-1, MAF 0-0.5 and LD r² 0-1"
    if not (1 <= params.pg_k_min <= params.pg_k_max <= 30):
        return "K range must be 1 <= K min <= K max <= 30"
    if not re.fullmatch(r"[A-Za-z0-9_. -]{1,60}", params.pg_pop_col or "group"):
        return "population column: letters, digits, space, _ . - only"
    return ""


@app.get("/popgen/references")
def popgen_references():
    """References already downloaded / indexed for population genomics (databases/popgen_refs/<name>/genome.fa)."""
    out = []
    if _POPGEN_REFS.is_dir():
        for d in sorted(_POPGEN_REFS.iterdir()):
            fa = d / "genome.fa"
            if fa.exists():
                try:
                    size = sum(int(l.split("\t")[1]) for l in open(str(fa) + ".fai")) if Path(str(fa) + ".fai").exists() else 0
                except Exception:
                    size = 0
                out.append({"name": d.name, "path": str(fa), "size_mb": round(size / 1e6, 1),
                            "indexed": any(Path(str(fa) + x).exists() for x in (".bwt", ".bwt.2bit.64")),
                            "gff": (d / "genes.gff3").exists()})
    return {"references": out, "folder": str(_POPGEN_REFS)}


def _popgen_out(job_id: str):
    if not _JOB_ID_RE.fullmatch(job_id) or job_id not in jobs:
        return None
    return job_out(job_id)


@app.get("/popgen/{job_id}/report.{ext}")
def popgen_report_file(job_id: str, ext: str):
    """The population-genomics report of a finished job, as HTML or PDF."""
    out = _popgen_out(job_id)
    if out is None or ext not in ("html", "pdf"):
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    f = next(iter(sorted(out.glob(f"Report_*_PopGen_report.{ext}"))), None)
    if not f:
        return JSONResponse(status_code=404, content={"error": f"No {ext.upper()} report (yet) in this job"})
    if ext == "html":
        import u2bio
        u2bio.refresh_file(f)
    return FileResponse(f, filename=f.name, media_type="text/html" if ext == "html" else "application/pdf")


@app.post("/popgen/{job_id}/rerun")
async def popgen_rerun(job_id: str):
    """Run a population-genomics job again with its own settings; finished steps are kept (resume)."""
    if not _JOB_ID_RE.fullmatch(job_id) or job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    if jobs[job_id].get("status") in ("running", "queued"):
        return JSONResponse(status_code=409, content={"error": "the job is still running"})
    _names_carry(job_id)
    try:
        params = RunParams(**(jobs[job_id].get("params") or {}))
    except Exception as e:
        return JSONResponse(status_code=400, content={"error": f"saved settings unreadable: {e}"})
    if (params.marker or "").upper() != "POPGEN":
        return JSONResponse(status_code=400, content={"error": "not a population-genomics job"})
    return await run_analysis(job_id, params)


@app.get("/wgs/{job_id}/readtax")
def wgs_readtax_status(job_id: str):
    out, err = _wgs_check(job_id)
    if err:
        return err
    t = TASKS.get(f"{job_id}~readtax")
    work = job_in(job_id) / "_wgs_work"
    rows = []
    for sd in sorted((out / "samples").iterdir()) if (out / "samples").is_dir() else []:
        if not sd.is_dir():
            continue
        info = {}
        try:
            info = json.loads((sd / "readtax" / "readtax_info.json").read_text())
        except Exception:
            pass
        rows.append({"sample": sd.name, "reads_available": (work / sd.name / "reads.filtered.fastq.gz").exists()
                     or (work / sd.name / "short" / "R1.trim.fastq.gz").exists(),
                     "done": (sd / "readtax" / "read_taxonomy.tsv").exists(),
                     "tools": [{k: x.get(k) for k in ("label", "status", "note")} for x in info.get("tools", [])],
                     "note": info.get("note", "")})
    return {"task": _task_view(t) if t else None, "samples": rows}


@app.post("/wgs/{job_id}/readtax")
def wgs_readtax_start(job_id: str, req: Optional[ReadtaxRequest] = None):
    """Add read-based taxonomy to a finished ONT-WGS job (through the queue)."""
    req = req or ReadtaxRequest()
    out, err = _wgs_check(job_id)
    if err:
        return err
    if req.samples is not None and not req.samples:
        return JSONResponse(status_code=400, content={"error": "pick at least one sample"})
    known = {p.name for p in (out / "samples").iterdir() if p.is_dir()} if (out / "samples").is_dir() else set()
    want = list(dict.fromkeys(req.samples)) if req.samples else sorted(known)
    bad = [x for x in want if x not in known]
    if bad or not want:
        return JSONResponse(status_code=400, content={"error": f"not in this run: {', '.join(bad)}" if bad
                                                      else "pick at least one sample"})
    work = job_in(job_id) / "_wgs_work"
    gone = [s for s in want if not ((work / s / "reads.filtered.fastq.gz").exists()
                                    or (work / s / "short" / "R1.trim.fastq.gz").exists())]
    if len(gone) == len(want):
        return JSONResponse(status_code=400, content={
            "error": "the filtered reads of these samples are no longer in the upload folder — run the job again "
                     "(with read-based taxonomy on) to add it"})
    p = (jobs.get(job_id) or {}).get("params") or {}
    dbp = p.get("db_paths_json") or str(Path.home() / "r16s-app" / "backend" / "databases" / "db_paths.json")
    threads = int(p.get("nThreads") or 8)
    script = Path(__file__).resolve().parent / "readtax.py"

    def _work(t):
        cmd = [sys.executable, script, "--results", out, "--work_dir", work, "--db_paths", dbp,
               "--threads", threads, "--samples", ",".join(s for s in want if s not in gone)]
        rc = _run_streaming(t, cmd, out / "readtax.log")
        if rc != 0 and t["status"] == "running":
            t.update(status="error", step_label="Failed",
                     error="read-based taxonomy did not run for any sample — see readtax.log in the results "
                           "(tools/databases: setup_wgs.sh --readtax)")
    t = _submit_task(job_id, "readtax", "read-based taxonomy", _work, request={"samples": want})
    if isinstance(t, JSONResponse):
        return t
    return {"task": _task_view(t), "skipped_no_reads": gone}


# ── Mapping to a reference genome the user picks (v2.70) ─────────────────────
def _wgs_map_ref_one(v: str) -> str:
    v = (v or "").strip().strip('"').strip("'")
    if re.match(r"^[A-Za-z]:[\\/]", v) or v.startswith("\\\\"):      # a Windows path typed in the console
        v = str(_to_wsl_path(v))
    return v


def _wgs_map_ref_arg(spec: str, per_sample: Optional[dict] = None) -> str:
    """The --map_ref value: '' for auto, else JSON {"*": default, sample: ref} (any sample name or path
    passes as it is); Windows paths converted."""
    import wgs_remap as WR
    default, per = WR.parse_map_ref((spec or "")[:4000])
    for k, v in (per_sample or {}).items():
        per[str(k)] = str(v or "")
    plan = ({"*": _wgs_map_ref_one(default)} if default else {})
    plan.update({k: _wgs_map_ref_one(v) or "auto" for k, v in per.items()})
    if not plan or all((v or "auto").lower() in WR.AUTO for v in plan.values()):
        return ""
    return json.dumps(plan, ensure_ascii=False)


@app.get("/wgs/ref_check")
def wgs_ref_check(ref: str = ""):
    """Is this a reference genome the mapping can use? Downloads it into the reference cache (the run then
    finds it there) and returns its name and size."""
    import wgs_remap as WR
    import ont_wgs_pipeline as OW
    v = _wgs_map_ref_one(ref)
    if v.lower() in WR.AUTO:
        return {"auto": True}
    why = WR.check_spec(v)
    if why:
        return JSONResponse(status_code=400, content={"error": why})
    r, err = WR.resolve_reference(v, _TS_CACHE, OW.fetch_ncbi_genome)
    if not r:
        return JSONResponse(status_code=400, content={"error": err})
    n = L = 0
    try:
        for _, seq in OW.read_fasta(Path(r["path"])):
            n += 1
            L += len(seq)
    except Exception as e:
        return JSONResponse(status_code=400, content={"error": f"not a readable FASTA: {e}"})
    if not L:
        return JSONResponse(status_code=400, content={"error": "the file holds no sequence"})
    return {"accession": r["accession"], "organism": r["organism"], "strain": r.get("strain", ""),
            "length": L, "sequences": n}


class RemapRequest(BaseModel):
    samples: Optional[List[str]] = None
    reference: str = "auto"                 # for every sample: auto | accession | FASTA path
    references: Optional[dict] = None       # per sample {sample: accession / path / "" = auto} (wins)


@app.get("/wgs/{job_id}/remap")
def wgs_remap_status(job_id: str):
    """The reference each sample of a finished ONT-WGS job is mapped to, and whether its reads are still there."""
    out, err = _wgs_check(job_id)
    if err:
        return err
    try:
        res = json.loads((out / "wgs_results.json").read_text())
    except Exception:
        res = []
    work = job_in(job_id) / "_wgs_work"
    try:
        last = json.loads((out / "remap_status.json").read_text())
    except Exception:
        last = {}
    rows = []
    for r in res:
        if r.get("status") != "ok":
            continue
        S, m = r["sample"], r.get("mapping") or {}
        cands, seen = [], set()
        for t in ((r.get("typestrain") or {}).get("type_strains") or [])[:10]:
            a = t.get("accession")
            if a and a not in seen:
                seen.add(a)
                cands.append({"accession": a, "label": f"{t.get('organism', '')} {t.get('strain') or ''}".strip()
                              + " (T)" + (f" · ANI {t['skani_ani']:.2f} %" if isinstance(t.get("skani_ani"), (int, float)) else "")})
        ident = r.get("identification") or {}
        a = re.sub(r"^(RS_|GB_)", "", ident.get("accession") or "")
        if a and a not in seen and re.match(r"^GC[AF]_", a):
            cands.append({"accession": a, "label": (ident.get("gtdb_species") or ident.get("reference") or "") + " (GTDB)"})
        ar = r.get("mapping_auto_ref") or {}
        if ar.get("accession") and ar["accession"] not in seen:
            cands.insert(0, {"accession": ar["accession"], "label": f"{ar.get('organism', '')} {ar.get('strain') or ''}"
                             .strip() + " (automatic choice)"})
        has_reads = (work / S / "reads.filtered.fastq.gz").exists() or (work / S / "short" / "R1.trim.fastq.gz").exists()
        rows.append({"sample": S, "reference": m.get("reference", ""), "strain": m.get("strain", ""),
                     "accession": m.get("accession", ""), "chosen_by": m.get("chosen_by", "auto") if m else "",
                     "mode": m.get("mode", "reads") if m else "", "reads_available": has_reads,
                     "assembly_input": r.get("seq_mode") == "assembly",
                     "coverage": m.get("breadth_1x"), "mean_depth": m.get("mean_depth"), "candidates": cands,
                     "auto_ref": (r.get("mapping_auto_ref") or {}).get("accession", ""),
                     "read_mapping_kept": bool(r.get("mapping_previous")),
                     "last": last.get(S, "") if isinstance(last, dict) else ""})
    t = TASKS.get(f"{job_id}~remap")
    return {"task": _task_view(t) if t else None, "samples": rows}


@app.post("/wgs/{job_id}/remap")
def wgs_remap_start(job_id: str, req: Optional[RemapRequest] = None):
    """Map finished samples again to the reference the user picks (or back to the automatic one): reads
    when the run left them, else the assembly; no re-assembly (through the queue). The report is rebuilt."""
    import wgs_remap as WR
    req = req or RemapRequest()
    out, err = _wgs_check(job_id)
    if err:
        return err
    known = {p.name for p in (out / "samples").iterdir() if p.is_dir()} if (out / "samples").is_dir() else set()
    want = list(dict.fromkeys(req.samples)) if req.samples else sorted(known)
    bad = [x for x in want if x not in known]
    if bad or not want:
        return JSONResponse(status_code=400, content={"error": f"not in this run: {', '.join(bad)}" if bad
                                                      else "pick at least one sample"})
    if (req.reference or "").strip().startswith("{"):
        return JSONResponse(status_code=400, content={"error": "per-sample references go in 'references'"})
    ref = _wgs_map_ref_arg(req.reference, {k: v for k, v in (req.references or {}).items() if k in want}) or "auto"
    default, per = WR.parse_map_ref(ref)
    for v in [default] + list(per.values()):
        why = WR.check_spec(v)
        if why:
            return JSONResponse(status_code=400, content={"error": why})
    p = (jobs.get(job_id) or {}).get("params") or {}
    threads = int(p.get("nThreads") or 8)
    script = Path(__file__).resolve().parent / "wgs_remap.py"
    work = job_in(job_id) / "_wgs_work"

    def _work(t):
        cmd = [sys.executable, script, "--results", out, "--work_dir", work, "--threads", threads,
               "--reference", ref, "--samples", json.dumps(want, ensure_ascii=False), "--ref_cache", _TS_CACHE]
        if p.get("wgs_keep_bam"):
            cmd += ["--keep_bam"]
        rc = _run_streaming(t, cmd, out / "remap.log")
        if rc != 0 and t["status"] == "running":
            t.update(status="error", step_label="Failed",
                     error="no sample could be mapped — see remap.log in the results (reference accession, "
                           "network, or minimap2 / samtools: setup_wgs.sh)")
    t = _submit_task(job_id, "remap", "mapping to a reference", _work, request={"samples": want, "reference": ref})
    if isinstance(t, JSONResponse):
        return t
    return {"task": _task_view(t)}


# ── Rename the samples of a finished ONT-WGS job (v2.71) ─────────────────────
class WgsRenameRequest(BaseModel):
    names: dict                              # {current sample name: new name}
    mode: str = "relabel"                    # relabel: in place, nothing computed again (v2.71.1) | reanalyse


def _wgs_rename_plan(job_id: str, names: dict) -> dict:
    """{"params", "pairs", "manifest", "expect"} or {"error"}. Works out the new grouping overrides (or the
    sample_manifest.json rows) for the names asked."""
    import ont_wgs_pipeline as OW
    p = dict((jobs.get(job_id) or {}).get("params") or {})
    if (p.get("marker") or "").upper() != "ONT-WGS":
        return {"error": "only ONT-WGS jobs"}
    inp = job_in(job_id)
    if not inp.is_dir():
        return {"error": "the upload folder of this job is gone — run it again from the files"}
    itype = p.get("wgs_input_type") or "auto"
    over = {str(k): str(v) for k, v in (p.get("wgs_sample_names") or {}).items()}
    try:
        groups = OW.load_groups(inp, dict(over), itype)
    except Exception as e:
        return {"error": f"the upload could not be read again: {e}"}
    cur = [g["sample"] for g in groups]
    want = {}
    for old, new in (names or {}).items():
        old, new = str(old), str(new or "").strip()
        new = OW._clean_name(new) if new else ""
        if not new or new == old:
            continue
        if old not in cur:
            return {"error": f"'{old}' is not a sample of this job"}
        want[old] = new
    if not want:
        return {"error": "no name was changed"}
    final = [want.get(x, x) for x in cur]
    dup = sorted({x for x in final if final.count(x) > 1})
    if dup:
        return {"error": f"two samples would be called {dup[0]} — pick another name"}
    if any(len(x) > 120 for x in final):
        return {"error": "a sample name is longer than 120 characters"}
    man_rows = None
    for g in groups:
        if g["sample"] not in want:
            continue
        if str(g.get("key", "")).startswith("manifest|"):      # the sample↔file table from the form
            raw = g["key"].split("|", 1)[1]
            if man_rows is None:
                man_rows = json.loads((inp / "sample_manifest.json").read_text())
            for r in man_rows:
                if str(r.get("sample", "")).strip() == raw:
                    r["sample"] = want[g["sample"]]
        else:
            over[g["key"]] = want[g["sample"]]
    p["wgs_sample_names"] = over
    return {"params": p, "pairs": list(want.items()), "manifest": man_rows, "expect": final}


@app.get("/wgs/{job_id}/samples")
def wgs_samples(job_id: str):
    """The sample names of a finished ONT-WGS job (for the Rename samples dialog)."""
    out, err = _wgs_check(job_id)
    if err:
        return err
    try:
        res = json.loads((out / "wgs_results.json").read_text())
    except Exception:
        res = []
    return {"samples": [r.get("sample") for r in res if r.get("sample")],
            "upload_kept": job_in(job_id).is_dir()}


@app.post("/wgs/{job_id}/rename")
async def wgs_rename(job_id: str, req: WgsRenameRequest):
    """Give the samples of a finished ONT-WGS job new names and Re-analyse it: the assemblies are kept (their
    work folders take the new names), every step after polishing — identification, typing, trees, CARD, maps,
    reports — runs again under the new names."""
    import ont_wgs_pipeline as OW
    if job_id in _WGS_RENAMING:
        return JSONResponse(status_code=409, content={"error": "a rename of this job is already starting"})
    _WGS_RENAMING.add(job_id)
    try:
        return await _wgs_rename(job_id, req)
    finally:
        _WGS_RENAMING.discard(job_id)


_WGS_RENAMING: set = set()


def _wgs_relabel(job_id: str, out: Path, names: dict):
    """Rename in place (wgs_rename.py, a light queued task): the result files, file names and work folders
    take the new names; nothing is computed again. The job's grouping follows when the task succeeds, so a
    later Re-analyse keeps the names and the assemblies."""
    import wgs_rename as WRN
    import ont_wgs_pipeline as OW
    try:
        samples = [r.get("sample") for r in json.loads((out / "wgs_results.json").read_text()) if r.get("sample")]
    except Exception:
        samples = []
    pairs, why = WRN.check(samples, names)
    if why:
        return JSONResponse(status_code=400, content={"error": why})
    bad = [n for _, n in pairs if OW._clean_name(n) != n]
    if bad:
        return JSONResponse(status_code=400, content={"error": f"'{bad[0]}' would be shortened by the upload's naming "
                                                               "rule (a leading 'sample_') — pick another name"})
    inp = job_in(job_id)
    plan = _wgs_rename_plan(job_id, dict(pairs)) if inp.is_dir() else {"error": "upload folder gone"}
    if "error" not in plan and sorted(plan["expect"]) != sorted(dict(pairs).get(x, x) for x in samples):
        plan = {"error": "the upload groups into other samples than the results hold"}
    script = Path(__file__).resolve().parent / "wgs_rename.py"
    names_json = json.dumps(dict(pairs), ensure_ascii=False)

    def _work(t):
        cmd = [sys.executable, script, "--results", out, "--names", names_json]
        if inp.is_dir():
            cmd += ["--work_dir", inp / "_wgs_work", "--upload_dir", inp]
        rc = _run_streaming(t, cmd, out / "rename.log")
        if rc != 0:
            if t["status"] == "running":
                t.update(status="error", step_label="Failed", error="the rename did not finish — see rename.log in the results")
            return
        if "error" not in plan:                  # a later Re-analyse groups the upload under the new names
            if plan["manifest"] is not None:
                (inp / "sample_manifest.json").write_text(json.dumps(plan["manifest"], indent=1, ensure_ascii=False))
            with jobs_lock:
                if job_id in jobs:
                    jobs[job_id].setdefault("params", {})["wgs_sample_names"] = plan["params"]["wgs_sample_names"]
                    save_jobs()
    t = _submit_task(job_id, "rename", "rename samples", _work, request={"names": dict(pairs)}, light=True)
    if isinstance(t, JSONResponse):
        return t
    return {"ok": True, "task": _task_view(t), "renamed": [{"from": o, "to": n} for o, n in pairs],
            "grouping_updated": "error" not in plan}


class RenameRequest(BaseModel):
    names: dict                              # {current sample name: new name}


_RENAMING: set = set()


def _rename_guard(job_id: str):
    """(results dir, samples, family, None) or (None, None, None, the answer to send)."""
    if not _JOB_ID_RE.fullmatch(job_id):
        return None, None, None, JSONResponse(status_code=400, content={"error": "bad job id"})
    if job_id not in jobs:
        return None, None, None, JSONResponse(status_code=404, content={"error": "job not found"})
    out = _job_out(job_id)
    import sample_rename as SR
    samples, family = SR.samples_of(out)
    if not samples:
        return None, None, None, JSONResponse(status_code=404, content={
            "error": "this job has no finished result to rename"})
    if (jobs.get(job_id) or {}).get("status") not in ("completed", "error", "cancelled"):
        return None, None, None, JSONResponse(status_code=409, content={"error": "the job is not finished"})
    busy = [t for t in list(TASKS.values()) if t.get("job_id") == job_id and t.get("status") in ("queued", "running")]
    if busy:
        return None, None, None, JSONResponse(status_code=409, content={
            "error": f"{busy[0].get('job_name', 'an add-on')} is still queued or running on this job — "
                     "rename when it is done"})
    return out, samples, family, None


@app.get("/jobs/{job_id}/rename")
def jobs_rename_status(job_id: str):
    """The samples a rename would offer, and the state of a rename already running."""
    if not _JOB_ID_RE.fullmatch(job_id):
        return JSONResponse(status_code=400, content={"error": "bad job id"})
    out = _job_out(job_id)
    import sample_rename as SR
    samples, family = SR.samples_of(out)
    t = TASKS.get(f"{job_id}~rename")
    return {"samples": samples, "family": family, "task": _task_view(t) if t else None}


@app.post("/jobs/{job_id}/rename")
async def jobs_rename(job_id: str, req: RenameRequest):
    """Rename the samples of a finished run in place — every pipeline. Nothing is analysed again:
    the names change inside the results, the figures that come from the tables are drawn again, and
    the cached downloads go. A WGS job keeps its own path (genome maps, and Re-analyse as a mode)."""
    if job_id in _RENAMING:
        return JSONResponse(status_code=409, content={"error": "a rename of this job is already starting"})
    _RENAMING.add(job_id)
    try:
        if not _integrity_ok():
            return JSONResponse(status_code=403, content={"error": "integrity_violation",
                                                          "message": "Application integrity check failed."})
        try:
            from license import LICENSE_ENABLED, check_license
            if LICENSE_ENABLED:
                lic = check_license()
                if lic.get("status") != "active":
                    return JSONResponse(status_code=403, content={"error": lic.get("message", "licence not active")})
        except ImportError:
            pass
        out, samples, family, err = _rename_guard(job_id)
        if err:
            return err
        if family == "wgs":
            return _wgs_relabel(job_id, out, req.names)
        import sample_rename as SR
        pairs, why = SR.check(samples, req.names)
        if why:
            return JSONResponse(status_code=400, content={"error": why})
        job = jobs.get(job_id) or {}
        params = job.get("params") or {}
        # the metadata file is kept on the job, not in its params; the run also leaves a copy beside
        # the results. Without it viz_pipeline.R redraws everything ungrouped and the grouped figures
        # and tables of the run are lost.
        meta = job.get("metadata_path") or ""
        if not meta or not Path(meta).exists():
            meta = str(out / "metadata.csv") if (out / "metadata.csv").is_file() else ""
        script = Path(__file__).resolve().parent / "sample_rename.py"
        names_json = json.dumps(dict(pairs), ensure_ascii=False)
        inp = job_in(job_id)

        # A later Run again takes its names from the settings, so they follow. Worked out first: a name the
        # next run could not use (another sample of the upload has it) is refused before anything changes.
        import run_names as RN
        follow, why = {}, ""
        if inp.is_dir() and params:
            try:
                follow, why = RN.follow(_run_params(job_id), inp, out, dict(pairs), bool(job.get("names_synced")))
            except Exception as e:
                print(f"[rename] {job_id}: the settings cannot follow — {type(e).__name__}: {e}")
        if why:
            return JSONResponse(status_code=400, content={"error": why})

        work = {"longpcr": "_lpcr_work", "popgen": "_popgen_work", "wgs": "_wgs_work"}.get(family, "")
        work_dir = inp / work if work and (inp / work).is_dir() else None

        def _work(t):
            cmd = [sys.executable, script, "--results", out, "--names", names_json,
                   "--marker", str(params.get("marker") or ""), "--threads", str(params.get("nThreads") or 8)]
            if inp.is_dir():
                cmd += ["--upload_dir", inp]
            if work_dir:                      # the per-sample folders a Resume run would look for
                cmd += ["--work_dir", work_dir]
            if meta and Path(meta).exists():
                cmd += ["--metadata", meta]
            # a zip build runs in the request thread, so hold its lock: renaming folders under a
            # half-written Download results / Everything zip would break both
            with _ZIP_LOCKS.setdefault(job_id, threading.Lock()), \
                    _ZIP_LOCKS.setdefault(job_id + "~lpcr", threading.Lock()):
                rc = _run_streaming(t, cmd, out / "rename.log")
            if rc != 0:
                if t["status"] == "running":
                    t.update(status="error", step_label="Failed",
                             error="the rename did not finish — see rename.log in the results")
                return
            if follow:
                with jobs_lock:
                    if job_id in jobs:
                        jobs[job_id]["params"], jobs[job_id]["names_synced"] = follow, True
                        save_jobs()

        t = _submit_task(job_id, "rename", "rename samples", _work, request={"names": dict(pairs)}, light=True)
        if isinstance(t, JSONResponse):
            return t
        return {"ok": True, "task": _task_view(t), "renamed": [{"from": o, "to": n} for o, n in pairs],
                "run_again_keeps": bool(follow)}
    finally:
        _RENAMING.discard(job_id)


def _run_params(job_id: str) -> dict:
    """The settings the job's next run starts from (a very old job may hold its marker beside them)."""
    j = jobs.get(job_id) or {}
    p = dict(j.get("params") or {})
    if not p.get("marker") and str(j.get("marker") or "—") != "—":
        p["marker"] = j["marker"]
    return p


def _names_carry(job_id: str):
    """A run renamed in place before its settings followed a rename: put those names in the settings now.
    Called before anything that runs on them again or clears the results that remember them."""
    import run_names as RN
    j = jobs.get(job_id) or {}
    try:
        p, inp, out = _run_params(job_id), job_in(job_id), job_out(job_id)
        if j.get("names_synced") or not p.get("marker") or RN.family(p) == "wgs" or not inp.is_dir() \
                or not (out / "rename_notes.json").exists():
            return
        want = RN.carried(p, inp, out)
        new, err = RN.apply(p, inp, want) if want else ({}, "")
        if err:
            print(f"[rename] {job_id}: the settings keep the old names — {err}")
        if new:
            with jobs_lock:
                j["params"], j["names_synced"] = new, True
                save_jobs()
    except Exception as e:
        print(f"[rename] {job_id}: the settings keep the old names — {type(e).__name__}: {e}")


@app.get("/jobs/{job_id}/run-names")
def run_names_get(job_id: str):
    """What the next run would call each sample, and what the results call it now ("now" differs from
    "name" when the run was renamed in place before the settings followed a rename)."""
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    import run_names as RN
    j = jobs[job_id]
    p, inp = _run_params(job_id), job_in(job_id)
    if RN.family(p) == "wgs":
        return {"samples": [], "family": "wgs", "carried": False}
    try:
        cur = RN.current(p, inp) if inp.is_dir() else []
        was = {} if j.get("names_synced") or not cur else RN.carried(p, inp, job_out(job_id))
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"the samples of this job could not be read: {e}"})
    return {"samples": [{"name": c["name"], "now": was.get(c["name"], c["name"]), "files": c["files"]} for c in cur],
            "family": RN.family(p), "carried": bool(was)}


@app.post("/jobs/{job_id}/run-names")
def run_names_post(job_id: str, req: RenameRequest):
    """The job's settings with its samples under other names. Nothing is saved or started: Run again posts
    what comes back, so a name that cannot be used is refused before the old results are cleared."""
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    import run_names as RN
    try:
        p, err = RN.apply(_run_params(job_id), job_in(job_id), req.names)
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"the samples of this job could not be read: {e}"})
    if err:
        return JSONResponse(status_code=400, content={"error": err})
    return {"params": p}


@app.get("/wgs/{job_id}/rename")
def wgs_rename_status(job_id: str):
    t = TASKS.get(f"{job_id}~rename")
    return {"task": _task_view(t) if t else None}


async def _wgs_rename(job_id: str, req: WgsRenameRequest):
    import ont_wgs_pipeline as OW
    out, err = _wgs_check(job_id)
    if err:
        return err
    if (jobs.get(job_id) or {}).get("status") not in ("completed", "error", "cancelled"):
        return JSONResponse(status_code=409, content={"error": "the job is not finished"})
    busy = [t for t in list(TASKS.values()) if t.get("job_id") == job_id and t.get("status") in ("queued", "running")]
    if busy:
        return JSONResponse(status_code=409, content={"error": f"{busy[0].get('job_name', 'an add-on')} is still queued "
                                                               "or running on this job — rename when it is done"})
    if (req.mode or "relabel") != "reanalyse":
        return _wgs_relabel(job_id, out, req.names)
    # the run must be able to start before anything is changed (Re-analyse wipes the results first)
    if not _integrity_ok():
        return JSONResponse(status_code=403, content={"error": "integrity_violation",
                                                      "message": "Application integrity check failed. Please reinstall."})
    try:
        from license import LICENSE_ENABLED, check_license, is_pipeline_allowed
        if LICENSE_ENABLED:
            lic = check_license()
            if lic["status"] not in ("active", "dev", "disabled") or \
                    (lic["status"] == "active" and not is_pipeline_allowed("ONT-WGS")):
                return JSONResponse(status_code=403, content={"error": "the licence does not allow ONT-WGS runs now — "
                                                                       "nothing was changed"})
    except ImportError:
        pass
    plan = _wgs_rename_plan(job_id, req.names)
    if "error" in plan:
        return JSONResponse(status_code=400, content={"error": plan["error"]})
    p, pairs = plan["params"], plan["pairs"]
    inp = job_in(job_id)
    man = inp / "sample_manifest.json"
    man_old = man.read_text() if man.exists() else None

    def _undo_manifest():
        if man_old is not None:
            man.write_text(man_old)
    if plan["manifest"] is not None:
        man.write_text(json.dumps(plan["manifest"], indent=1, ensure_ascii=False))
    try:
        got = [g["sample"] for g in OW.load_groups(inp, dict(p["wgs_sample_names"]), p.get("wgs_input_type") or "auto")]
    except Exception:
        got = []
    if got != plan["expect"]:
        _undo_manifest()
        return JSONResponse(status_code=500, content={"error": "the new names did not come out of the grouping as "
                                                                "asked — nothing was changed"})
    # the work folders (assemblies, reads, caches) follow the names, in two steps so A↔B swaps work
    work = inp / "_wgs_work"
    stamp = int(time.time())
    moved, placed = [], []
    try:
        for i, (o, n) in enumerate(pairs):
            if (work / o).is_dir():
                tmp = work / f".rename_{stamp}_{i}"
                (work / o).rename(tmp)
                moved.append((tmp, o, n))
        for tmp, o, n in moved:
            if (work / n).exists():                        # an old folder of a sample no longer in the job
                (work / n).rename(work / f".stale_{stamp}_{n}")
            tmp.rename(work / n)
            placed.append((o, n))
    except OSError as e:
        for o, n in placed:
            try:
                (work / n).rename(work / f".rename_{stamp}_back_{o}")
            except OSError:
                pass
        for path in list(work.glob(f".rename_{stamp}_*")):
            o = next((o_ for t, o_, _n in moved if t == path), None) or path.name.split("_back_", 1)[-1]
            try:
                path.rename(work / o)
            except OSError:
                pass
        _undo_manifest()
        return JSONResponse(status_code=500, content={"error": f"work folders could not be renamed: {e}"})
    p["marker"] = "ONT-WGS"
    with jobs_lock:                  # a later Re-analyse (or a failed start below) keeps the new names
        jobs[job_id]["params"] = p
        save_jobs()
    r = reset_job(job_id)
    if isinstance(r, JSONResponse):
        return r
    shutil.rmtree(out, ignore_errors=True)      # no folder of an old name stays behind (reset only knows output_dir)
    res = await run_analysis(job_id, RunParams(**p))
    if isinstance(res, JSONResponse) and res.status_code >= 400:
        return res
    return {"ok": True, "renamed": [{"from": o, "to": n} for o, n in pairs]}


class ExtrasRequest(BaseModel):
    tools: Optional[List[str]] = None       # card, serovar, mlst_tree, core_tree, cgview (None = all)
    samples: Optional[List[str]] = None
    tree_scope: str = "sample"              # MLST / core-gene tree: sample (one each) | together (the samples given)
    map_genes: str = ""                     # v2.81: card | amr | vf | all ("" = the job's own setting)
    ref_genomes: str = ""                   # v2.81: the customer's reference genomes ("" = the job's own)
    colistin_refs: str = ""                 # v2.82: reference strain(s) for the colistin genes


_WGS_EXTRAS = {"card": "CARD resistance genes", "serovar": "Salmonella serovar (SISTR + SeqSero2)",
               "colistin": "Colistin genes (mgrB, phoP, phoQ, pmrA, pmrB)",
               "mlst_tree": "MLST tree (7 genes)",
               "core_tree": "Core-gene tree (autoMLST-style)", "cog": "COG categories (COGclassifier)",
               "cgview": "CGView genome map"}


@app.get("/wgs/{job_id}/extras")
def wgs_extras_status(job_id: str):
    """Which assembly-only analyses a finished ONT-WGS job already has (wgs_extras.py)."""
    out, err = _wgs_check(job_id)
    if err:
        return err
    if _wgs_kingdom(out) == "fungi":          # CARD, MLST / core-gene trees, COG, CGView: bacteria only
        return {"task": None, "samples": [], "tools": {}, "kingdom": "fungi"}
    try:
        res = json.loads((out / "wgs_results.json").read_text())
    except Exception:
        res = []
    rows = []
    for r in res:
        if r.get("status") != "ok":
            continue
        st = {}
        st["card"] = (f"{len(r['card'])} gene(s)" if "card" in r else "")
        for k in ("mlst_tree", "core_tree", "cgview"):
            v = r.get(k) or {}
            st[k] = ("done" if v.get("status") == "ok" else v.get("status", "")) if v else ""
            if k != "cgview" and st[k] == "done":        # v2.68: own tree, or shared with other samples
                n = len(v.get("isolates") or [])
                st[k] = f"done · together with {n - 1} other sample(s)" if n > 1 else "done · own tree"
        c = r.get("cog") or {}
        st["cog"] = ((f"{c.get('n_classified', 0):,} / {c.get('n_proteins', 0):,} proteins"
                      if c.get("status") == "ok" else c.get("status", "")) if c else "")
        sv = r.get("serovar") or {}                     # v2.81 / v2.82: both tick when they ran
        st["serovar"] = (((sv.get("serovar") or "no serovar called")
                          if sv.get("status") == "ok" else sv.get("status", "")) if sv else "")
        co = r.get("colistin") or {}
        if co:
            bad = [g["gene"] for g in co.get("genes", [])
                   if g.get("verdict") in ("absent", "truncated", "frameshift",
                                           "interrupted by an insertion", "pseudogene")]
            st["colistin"] = (("done · " + (", ".join(bad) + " disrupted" if bad
                                            else "all five genes intact"))
                              if co.get("status") == "ok" else co.get("status", ""))
        else:
            st["colistin"] = ""
        if st["cgview"] == "done":
            cgv = r.get("cgview") or {}
            kinds = (["COG"] if cgv.get("cog_categories") else []) + \
                    (["annotated genes"] if (cgv.get("genes") or {}).get("status") == "ok" else [])
            st["cgview"] = ("done (" + " + ".join(kinds) + ")") if kinds else "done (not coloured by COG)"
        rows.append({"sample": r["sample"], **st})
    t = TASKS.get(f"{job_id}~extras")
    return {"task": _task_view(t) if t else None, "samples": rows, "tools": _WGS_EXTRAS}


@app.post("/wgs/{job_id}/extras")
def wgs_extras_start(job_id: str, req: Optional[ExtrasRequest] = None):
    """Add CARD / MLST tree / core-gene tree / COG / CGView to a finished ONT-WGS job — from its
    assemblies, no re-assembly (through the queue)."""
    req = req or ExtrasRequest()
    out, err = _wgs_check(job_id)
    if err:
        return err
    tools = [t for t in (req.tools or list(_WGS_EXTRAS)) if t in _WGS_EXTRAS]
    if not tools:
        return JSONResponse(status_code=400, content={"error": "pick at least one analysis"})
    known = {p.name for p in (out / "samples").iterdir() if p.is_dir()} if (out / "samples").is_dir() else set()
    want = list(dict.fromkeys(req.samples)) if req.samples else sorted(known)
    bad = [x for x in want if x not in known]
    if bad or not want:
        return JSONResponse(status_code=400, content={"error": f"not in this run: {', '.join(bad)}" if bad
                                                      else "no sample to add to"})
    p = (jobs.get(job_id) or {}).get("params") or {}
    dbp = p.get("db_paths_json") or str(Path.home() / "r16s-app" / "backend" / "databases" / "db_paths.json")
    threads = int(p.get("nThreads") or 8)
    script = Path(__file__).resolve().parent / "wgs_extras.py"

    def _work(t):
        cmd = [sys.executable, script, "--results", out, "--db_paths", dbp, "--threads", threads,
               "--tools", ",".join(tools), "--samples", ",".join(want),
               "--ts_max", int(p.get("wgs_ts_max") or 10), "--core_max", int(p.get("wgs_core_max") or 20),
               "--cgview_modes", str(p.get("wgs_cgview_modes") or "cog,genes"),
               "--tree_scope", "together" if req.tree_scope == "together" else "sample"]
        _mg = req.map_genes or str(p.get("wgs_map_genes") or "card")
        cmd += ["--map_genes", _mg if _mg in ("card", "amr", "vf", "all") else "card"]
        _rg = (req.ref_genomes or str(p.get("wgs_ref_genomes") or "")).strip()
        if _rg:
            cmd += ["--ref_genomes", _rg]
        _cr = (req.colistin_refs or str(p.get("wgs_colistin_refs") or "")).strip()
        if _cr:
            cmd += ["--colistin_refs", _cr]
        _pv = (str(p.get("wgs_provean_db") or "") or _provean_db()).strip()
        if _pv:
            cmd += ["--provean_db", _pv]
        rc = _run_streaming(t, cmd, out / "extras.log")
        if rc != 0 and t["status"] == "running":
            t.update(status="error", step_label="Failed",
                     error="none of the analyses could run — see extras.log in the results "
                           "(tools: setup_wgs.sh adds prodigal, hmmer, cgview to ngamp-phylo)")
    t = _submit_task(job_id, "extras", "CARD / trees / genome map", _work,
                     request={"tools": tools, "samples": want, "tree_scope": req.tree_scope})
    if isinstance(t, JSONResponse):
        return t
    return {"task": _task_view(t)}


def _provean_db() -> str:
    """The protein database setup_wgs.sh --provean installed, if it did (v2.82). A PROVEAN score
    needs one; without it the colistin table simply carries no scores."""
    d = BASE_DIR / "databases" / "wgs" / "provean"
    try:
        for f in sorted(d.glob("*.phr")) + sorted(d.glob("*.pal")):
            return str(f.with_suffix(""))
    except Exception:
        pass
    return ""


# ── The isolate summary table of a WGS run (v2.81) ───────────────────────────
class IsolateTableRequest(BaseModel):
    rows: dict = {}                 # {sample: {column key: value}} — only what was edited
    note: str = ""


@app.get("/wgs/{job_id}/isolate_table")
def wgs_isolate_table(job_id: str):
    """The table as the report shows it: the customer's metadata, what this run found, and any
    edit saved here on top. Nothing is re-run to answer this."""
    out, err = _wgs_check(job_id)
    if err:
        return err
    try:
        import wgs_isolate_table as WIT
        return WIT.build(out)
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"isolate table failed: {e}"})


@app.post("/wgs/{job_id}/isolate_table")
async def wgs_isolate_table_save(job_id: str, req: IsolateTableRequest):
    """Save the edits and rebuild wgs_report.html — no step of the pipeline runs again."""
    out, err = _wgs_check(job_id)
    if err:
        return err
    try:
        import wgs_isolate_table as WIT
        WIT.save(out, req.rows or {}, req.note or "")
        table = WIT.build(out)
        WIT.write_csv(out, table)
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"the table could not be saved: {e}"})
    rebuilt, why = False, ""
    try:
        import importlib
        wr = importlib.import_module("wgs_report")
        importlib.reload(wr)
        (out / "wgs_report.html").write_text(wr.build_html(out), encoding="utf-8")
        rebuilt = True
    except Exception as e:
        why = str(e)
    return {"ok": True, "report_rebuilt": rebuilt, "error": why, "table": table}


# -- "Download results": per-sample / one-zip packages, every pipeline --------
class PackageRequest(BaseModel):
    samples: Optional[List[str]] = None      # None = every sample
    split: bool = True                       # one zip per sample
    include_reads: bool = False              # amplicon: also the quality-filtered reads
    ncbi_names: bool = False                 # VSEARCH ITS: NCBI names of unassigned OTUs (bacteria ...) in the profiles
    combined: bool = False                   # amplicon: the chosen samples in ONE result (one report, a column per sample)


def _pkg_check(job_id: str):
    """(out_dir, kind, None) or (None, None, error)."""
    if not _JOB_ID_RE.fullmatch(job_id):
        return None, None, JSONResponse(status_code=400, content={"error": "bad job id"})
    if (jobs.get(job_id) or {}).get("status") in ("queued", "running"):
        return None, None, JSONResponse(status_code=409, content={"error": "the job itself is still running"})
    out = _job_out(job_id)
    if (out / "wgs_results.json").exists():
        return out, "wgs", None
    o2, err = _custom_check(job_id, packages=True)
    if err:
        return None, None, err
    return o2, "amplicon", None


def _pkg_latest(out: Path):
    builds = sorted((out / "packages").glob("build_*/manifest.json"), key=lambda p: p.stat().st_mtime)
    if not builds:
        return None, None
    try:
        man = json.loads(builds[-1].read_text())
    except Exception:
        return None, None
    # A shotgun result built before v2.85.6 is laid out like target sequencing: "ออก Result" copied it to the
    # server again as long as it was there. It counts as not built, so it is built again.
    if _is_shotgun(out) and int(man.get("layout") or 1) < 2:
        return None, None
    return builds[-1].parent, man


@app.get("/jobs/{job_id}/preview")
def job_preview(job_id: str):
    """Result previews for the job page: per folder of Download results (1.QC ... 6.Diversity), the
    report's figures and the tables behind them (result_preview.py; cached in the run folder)."""
    if not _JOB_ID_RE.fullmatch(job_id):
        return JSONResponse(status_code=400, content={"error": "bad job id"})
    if (jobs.get(job_id) or {}).get("status") in ("queued", "running"):
        return JSONResponse(status_code=409, content={"error": "the job is still running"})
    out = _job_out(job_id)
    try:
        pipe = str(json.loads((out / "summary.json").read_text()).get("pipeline") or "")
    except Exception:
        pipe = ""
    more = "wgs" if (out / "wgs_results.json").exists() else "sanger" if (out / "sanger_results.json").exists() else ""
    if not more and not (out / "asv_table.csv").exists():
        return {"sections": [], "reason": "no previews for this kind of run"}
    try:
        import importlib
        if more:                                   # Sanger / WGS: result_preview_more.py
            importlib.reload(importlib.import_module("result_preview"))
            rm = importlib.reload(importlib.import_module("result_preview_more"))
            return rm.build(out, more)
        rp = importlib.reload(importlib.import_module("result_preview"))
        return rp.build(out)
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"preview failed: {type(e).__name__}: {e}"})


def _is_shotgun(out: Path) -> bool:
    if _summary_pipeline(out) == "shotgun":
        return True
    try:
        return str(json.loads((out / "run_params.json").read_text()).get("marker") or "").upper() == "SHOTGUN"
    except Exception:
        return False


@app.get("/packages/{job_id}")
def packages_status(job_id: str):
    out, kind, err = _pkg_check(job_id)
    if err:
        return err
    import importlib
    pk = importlib.reload(importlib.import_module("packages"))
    try:
        samples = pk.list_samples(out, kind)
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"cannot read this run: {e}"})
    d, man = _pkg_latest(out)
    t = TASKS.get(f"{job_id}~package")
    files = []
    for f in (man or {}).get("files", []):
        p = d / f["name"]
        if p.exists():
            files.append({"name": f["name"], "size": p.stat().st_size, "samples": f.get("samples", [])})
    return {"kind": kind, "samples": samples, "task": _task_view(t) if t else None,
            "shotgun": kind == "amplicon" and _is_shotgun(out),
            "ncbi": (out / "ncbi_unassigned.tsv").exists(),
            "latest": {"split": man.get("split"), "samples": man.get("samples"), "files": files,
                       "ncbi_names": man.get("ncbi_names", False), "combined": man.get("combined", False),
                       "warnings": man.get("warnings", []), "built_at": (d / "manifest.json").stat().st_mtime}
            if man else None}


@app.post("/packages/{job_id}")
def packages_start(job_id: str, req: Optional[PackageRequest] = None):
    """Build the chosen samples' packages through the job queue (progress n / N)."""
    req = req or PackageRequest()
    out, kind, err = _pkg_check(job_id)
    if err:
        return err
    if req.samples is not None and not req.samples:
        return JSONResponse(status_code=400, content={"error": "pick at least one sample"})
    import importlib
    pk = importlib.reload(importlib.import_module("packages"))
    known = pk.list_samples(out, kind)
    want = list(dict.fromkeys(req.samples)) if req.samples else list(known)
    bad = [x for x in want if x not in known]
    if bad or not want:
        return JSONResponse(status_code=400, content={"error": f"not in this run: {', '.join(bad)}" if bad
                                                      else "pick at least one sample"})
    label = pk.safe((jobs.get(job_id) or {}).get("job_name") or job_id)[:60]
    if label == "sample":
        label = job_id

    def _work(t):
        for m in ("amp_data", "qc_tools", "amplicon_excel", "custom_report", "amp_package", "amp_combined",
                  "report_builder", "shotgun_package", "docx_export", "wgs_package", "readtax", "tygs", "wgs_report",
                  "wgs_customer_report", "wgs_isolate_table", "packages"):
            try:
                importlib.reload(importlib.import_module(m))
            except Exception:
                pass
        P = importlib.import_module("packages")
        # U2Bio orders (U2BI…): the reports in the packages carry U2Bio's letterhead
        importlib.reload(importlib.import_module("u2bio")).use((jobs.get(job_id) or {}).get("job_name") or "")
        dest = out / "packages" / f"build_{int(time.time())}"

        def prog(i, n, lab):
            t["progress"] = int(100 * i / max(1, n))
            t["step_label"] = lab
            if t.get("status") == "cancelled":
                raise RuntimeError("cancelled")
        try:
            man = P.build(out, job_in(job_id), kind, want, req.split, dest, job_label=label,
                          include_reads=req.include_reads, progress=prog,
                          ncbi_names=bool(req.ncbi_names and (out / "ncbi_unassigned.tsv").exists()),
                          combined=bool(req.combined and kind == "amplicon"))
        except BaseException:
            shutil.rmtree(dest, ignore_errors=True)            # no half-written build left on disk
            raise
        for old in (out / "packages").glob("build_*"):        # keep only the newest build on disk
            if old != dest:
                shutil.rmtree(old, ignore_errors=True)
        t["files"] = [f["name"] for f in man["files"]]
        t["warnings"] = man.get("warnings", [])
    t = _submit_task(job_id, "package", "result packages", _work,
                     request={"samples": want, "split": req.split, "reads": req.include_reads,
                              "combined": req.combined},
                     light=True)                 # a result build: no 3-min pause before or after it
    if isinstance(t, JSONResponse):
        return t
    return {"task": _task_view(t)}


@app.get("/packages/{job_id}/file/{name}")
def packages_file(job_id: str, name: str):
    out, kind, err = _pkg_check(job_id)
    if err:
        return err
    d, man = _pkg_latest(out)
    ok = {f["name"] for f in (man or {}).get("files", [])}
    if name not in ok or not (d / name).exists():
        return JSONResponse(status_code=404, content={"error": "no such package — build it again"})
    return FileResponse(d / name, filename=name, media_type="application/zip")


# -- TYGS (dDDH) import per sample -------------------------------------------
def _wgs_sample(job_id: str, sample: str):
    out, err = _wgs_check(job_id)
    if err:
        return None, err
    names = {p.name for p in (out / "samples").iterdir() if p.is_dir()} if (out / "samples").is_dir() else set()
    if sample not in names:
        return None, JSONResponse(status_code=404, content={"error": f"no sample {sample!r} in this run"})
    return out / "samples" / sample, None


@app.get("/wgs/{job_id}/tygs")
def wgs_tygs_status(job_id: str):
    out, err = _wgs_check(job_id)
    if err:
        return err
    if _wgs_kingdom(out) == "fungi":          # TYGS takes prokaryote genomes only
        return {"samples": [], "recheck_minutes": 0, "kingdom": "fungi"}
    import importlib
    ty = importlib.reload(importlib.import_module("tygs"))
    rows = []
    for sd in sorted((out / "samples").iterdir()) if (out / "samples").is_dir() else []:
        if not sd.is_dir():
            continue
        t = ty.load(sd / "tygs") or {}
        rows.append({"sample": sd.name, "has_assembly": (sd / f"{sd.name}_assembly.fasta").exists(),
                     "state": ty.state(sd / "tygs"), "identification": t.get("identification"),
                     "result_link": t.get("result_link")})
    return {"samples": rows, "recheck_minutes": ty.MIN_RECHECK // 60}


@app.get("/wgs/{job_id}/tygs_assembly/{sample}")
def wgs_tygs_assembly(job_id: str, sample: str):
    """The polished assembly to upload at tygs.dsmz.de (named so the import finds it again)."""
    sd, err = _wgs_sample(job_id, sample)
    if err:
        return err
    fa = sd / f"{sample}_assembly.fasta"
    if not fa.exists():
        return JSONResponse(status_code=404, content={"error": "this sample has no assembly"})
    import wgs_package as _wp
    return FileResponse(fa, filename=f"{_wp.safe(sample)}_assembly.fasta", media_type="text/plain")


class TygsImport(BaseModel):
    link: str
    genome: Optional[str] = None


@app.post("/wgs/{job_id}/tygs/{sample}")
def wgs_tygs_import(job_id: str, sample: str, req: TygsImport):
    """Read a finished TYGS job (result link or GUID) into this sample. An unfinished job is
    re-checked at most every 30 min (TYGS asks for no more than one or two checks an hour)."""
    sd, err = _wgs_sample(job_id, sample)
    if err:
        return err
    import importlib
    ty = importlib.reload(importlib.import_module("tygs"))
    try:
        st = ty.import_result(req.link, sample, sd / "tygs", genome=req.genome or None,
                              cache=RESULTS_DIR / ".tygs_status")     # one status check per GUID
    except ty.TygsAmbiguous as e:
        return JSONResponse(status_code=409, content={"error": str(e), "genomes": e.names})
    except ty.TygsError as e:
        return JSONResponse(status_code=400, content={"error": str(e)})
    t = ty.load(sd / "tygs") or {}
    return {"state": st, "identification": t.get("identification")}


@app.post("/wgs/{job_id}/tygs/{sample}/remove")
def wgs_tygs_remove(job_id: str, sample: str):
    """Undo an import (wrong job / wrong genome); the report falls back to our own ANI call."""
    sd, err = _wgs_sample(job_id, sample)
    if err:
        return err
    shutil.rmtree(sd / "tygs", ignore_errors=True)
    return {"removed": True}


@app.get("/tasks/{task_id}")
def task_status(task_id: str):
    t = TASKS.get(task_id)
    if not t:
        return JSONResponse(status_code=404, content={"error": "no such task (finished tasks are forgotten "
                                                               "after a restart)"})
    return _task_view(t)


@app.post("/tasks/{task_id}/cancel")
def task_cancel(task_id: str):
    t = TASKS.get(task_id)
    if not t or t["status"] not in ("queued", "running"):
        return JSONResponse(status_code=400, content={"error": "this task is not waiting or running"})
    t.update(status="cancelled", step_label="Cancelled")
    return _task_view(t)


@app.post("/report")
def build_report(req: ReportRequest):
    import importlib, tempfile
    try:
        rb = importlib.import_module("report_builder")
        importlib.reload(rb)          # pick up edits without restarting the backend
    except Exception as e:
        return JSONResponse(status_code=500,
                            content={"error": f"report_builder unavailable: {e}"})

    picks = {k: [x for x in (v or []) if str(x).strip()] for k, v in (req.samples or {}).items()}
    empty = [((jobs.get(k) or {}).get("job_name") or k) for k, v in (req.samples or {}).items()
             if k in req.job_ids and v is not None and not picks.get(k)]
    if empty:
        return JSONResponse(status_code=400, content={
            "error": f"no sample ticked for {', '.join(empty)} — tick at least one, or leave that run out"})

    def _out_of(jid):
        return Path((jobs.get(jid) or {}).get("output_dir") or str(RESULTS_DIR / jid))

    # U2Bio orders (job name U2BI…): every report carries U2Bio's letterhead (u2bio.py), no other company name
    U2 = importlib.reload(importlib.import_module("u2bio"))
    _u2_order = next((n for n in (((jobs.get(k) or {}).get("job_name") or "") for k in req.job_ids)
                      if U2.is_u2bio(n)), "")
    U2.use(_u2_order)
    if _u2_order:
        req.company = ""

    # Population genomics: its own report, one run (the statistics are of the whole population)
    _pg_ids = [jid for jid in req.job_ids
               if str((jobs.get(jid) or {}).get("marker") or "").upper() == "POPGEN"
               or any(_out_of(jid).glob("Report_*_PopGen_report.html"))]
    if _pg_ids:
        if len(_pg_ids) != len(req.job_ids) or len(_pg_ids) > 1:
            return JSONResponse(status_code=400, content={
                "error": "A population-genomics report covers one run on its own"})
        jid = _pg_ids[0]
        try:
            pr = importlib.reload(importlib.import_module("popgen_report"))
            doc = pr.build_html(_out_of(jid), (jobs.get(jid) or {}).get("job_name") or jid,
                                title=req.title, subtitle=req.subtitle)
        except Exception as e:
            return JSONResponse(status_code=500, content={"error": f"population-genomics report failed: {e}"})
        stem = re.sub(r"[^A-Za-z0-9_.-]", "", "popgen_report_" + ((jobs.get(jid) or {}).get("job_name") or jid).replace(" ", "_"))[:70]
        if (req.format or "pdf").lower() in ("docx", "word"):
            return _report_docx(doc, stem, "popgen")
        doc = U2.brand(doc, "popgen")
        try:
            from weasyprint import HTML as _WH
            pdf_path = Path(tempfile.gettempdir()) / "amplicon_reports" / f"{stem}.pdf"
            pdf_path.parent.mkdir(exist_ok=True)
            _WH(string=doc, base_url=str(_out_of(jid))).write_pdf(str(pdf_path))
        except Exception as e:
            return JSONResponse(status_code=500, content={"error": f"PDF build failed: {e}"})
        return FileResponse(str(pdf_path), media_type="application/pdf", filename=pdf_path.name)

    # A metagenome is not another marker of the same samples: a shotgun run gets its own report.
    _mgx_ids = [jid for jid in req.job_ids
                if str((jobs.get(jid) or {}).get("marker") or "").upper() == "SHOTGUN"
                or _summary_pipeline(_out_of(jid)) == "shotgun"]
    if _mgx_ids and len(req.job_ids) > 1:
        return JSONResponse(status_code=400, content={
            "error": "A shotgun metagenome report covers one run on its own — untick the other runs"})

    _sg_ids = [jid for jid in req.job_ids if (_out_of(jid) / "sanger_results.json").exists()]
    if _sg_ids:
        if len(_sg_ids) != 1 or len(req.job_ids) != 1:
            return JSONResponse(status_code=400, content={"error": "A Sanger report covers one run on its own"})
        jid = _sg_ids[0]
        order = (jobs.get(jid) or {}).get("job_name") or ""
        try:
            sr = importlib.reload(importlib.import_module("sanger_report"))
        except Exception as e:
            return JSONResponse(status_code=500, content={"error": f"Sanger report failed: {e}"})
        if sr.is_u2bio(order):
            # U2Bio orders (U2BI…): the report sent to the customer is the lab's MOLECULAR IDENTIFICATION REPORT of
            # every chosen sample × locus (U2Bio logo), not the run report
            return _sanger_customer_report(sr, _out_of(jid), jid, order, picks.get(jid) or None, req.format)
        try:
            doc = sr.build_html(_out_of(jid), title=req.title, company=req.company or "",
                                subtitle=req.subtitle, samples=picks.get(jid) or None,
                                order_id=(jobs.get(jid) or {}).get("job_name") or "")
        except ValueError as e:
            return JSONResponse(status_code=400, content={"error": str(e)})
        except Exception as e:
            return JSONResponse(status_code=500, content={"error": f"Sanger report failed: {e}"})
        stem = re.sub(r"[^A-Za-z0-9_.-]", "", "sanger_report_" + ((jobs.get(jid) or {}).get("job_name") or jid).replace(" ", "_"))[:70]
        if (req.format or "pdf").lower() in ("docx", "word"):
            return _report_docx(doc, stem)
        try:
            from weasyprint import HTML as _WH
            pdf_path = Path(tempfile.gettempdir()) / "amplicon_reports" / f"{stem}.pdf"
            pdf_path.parent.mkdir(exist_ok=True)
            _WH(string=doc, base_url=str(_out_of(jid))).write_pdf(str(pdf_path))
        except Exception as e:
            return JSONResponse(status_code=500, content={"error": f"PDF build failed: {e}"})
        return FileResponse(str(pdf_path), media_type="application/pdf", filename=pdf_path.name)

    # ONT-WGS runs have their own report (genomes, not a taxonomy profile); several runs and a
    # choice of samples go into one report.
    _wgs_ids = [jid for jid in req.job_ids if (_out_of(jid) / "wgs_results.json").exists()]
    if _wgs_ids:
        if len(_wgs_ids) != len(req.job_ids):
            return JSONResponse(status_code=400, content={
                "error": "ONT-WGS runs cannot be combined with amplicon runs in one report"})
        try:
            wr = importlib.import_module("wgs_report")
            importlib.reload(wr)
            jid = _wgs_ids[0]
            out = _out_of(jid)
            app_name = "NextGen-Amplicon"
            try:
                app_name += " v" + json.loads((BASE_DIR.parent / "version.json").read_text())["version"]
            except Exception:
                pass
            more = [(_out_of(k), picks.get(k) or None, (jobs.get(k) or {}).get("job_name") or k)
                    for k in _wgs_ids[1:]]
            # one report per sample (the BI team's delivery): every chosen sample of every run
            each = []
            for k in _wgs_ids:
                try:
                    names = [r["sample"] for r in json.loads((_out_of(k) / "wgs_results.json").read_text())]
                except Exception:
                    names = []
                want = picks.get(k) or names
                each += [(k, x) for x in names if x in set(want)]
            if req.per_sample and len(each) > 1:
                return _wgs_reports_zip(wr, each, req, app_name, {k: _out_of(k) for k in _wgs_ids})
            doc = wr.build_html(out, title=req.title, company=req.company or "",
                                app=app_name, subtitle=req.subtitle,
                                samples=picks.get(jid) or None, more=more, genome_map=req.genome_map)
        except ValueError as e:
            return JSONResponse(status_code=400, content={"error": str(e)})
        except Exception as e:
            return JSONResponse(status_code=500, content={"error": f"WGS report failed: {e}"})
        stem = re.sub(r"[^A-Za-z0-9_.-]", "", "wgs_report_" + "_".join(
            ((jobs.get(k) or {}).get("job_name") or k) for k in _wgs_ids).replace(" ", "_"))[:70]
        if (req.format or "pdf").lower() in ("docx", "word"):
            return _report_docx(doc, stem, "wgs")
        doc = U2.brand(doc, "wgs")
        out_dir = Path(tempfile.gettempdir()) / "amplicon_reports"
        out_dir.mkdir(exist_ok=True)
        pdf_path = out_dir / f"{stem}.pdf"
        try:
            importlib.invalidate_caches()
            from weasyprint import HTML as _WH
            _WH(string=doc).write_pdf(str(pdf_path))
        except ImportError:
            html_path = out_dir / f"{stem}.html"
            html_path.write_text(doc, encoding="utf-8")
            return JSONResponse(status_code=501, content={
                "error": "weasyprint is not installed in the environment the backend runs in",
                "hint": f"{sys.executable} -m pip install weasyprint",
                "python": sys.executable, "html": str(html_path)})
        except Exception as e:
            return JSONResponse(status_code=500, content={"error": f"PDF build failed: {e}"})
        return FileResponse(str(pdf_path), media_type="application/pdf", filename=pdf_path.name)

    runs, missing = [], []
    for i, jid in enumerate(req.job_ids):
        j = jobs.get(jid) or {}
        out = j.get("output_dir") or str(RESULTS_DIR / jid)
        label = None
        if req.labels and i < len(req.labels) and req.labels[i]:
            label = req.labels[i]
        else:
            label = j.get("job_name") or jid
        try:
            only = None
            if picks.get(jid):
                only = list(picks[jid])
            if len(req.job_ids) == 1 and req.group_col and req.groups:
                in_groups = rb.samples_in_groups(Path(out), req.group_col, req.groups)
                if only:
                    ko = {rb._skey(x) for x in only}
                    only = [x for x in in_groups if rb._skey(x) in ko]
                else:
                    only = in_groups
                if not only:
                    return JSONResponse(status_code=400, content={
                        "error": f"No sample of the job is in the groups {', '.join(req.groups)} of "
                                 f"\u201c{req.group_col}\u201d (metadata.csv). Save the groups first."})
                label = f"{label} \u2014 {', '.join(req.groups)}"
            runs.append(rb.Run(Path(out), rb.KITOME, label, samples=only,
                               group_col=(req.group_col if len(req.job_ids) == 1 else None),
                               groups=(req.groups if len(req.job_ids) == 1 else None)))
        except Exception as e:
            missing.append(f"{label}: {e}")
    if not runs:
        return JSONResponse(status_code=400,
                            content={"error": "No readable results",
                                     "detail": missing})

    app_name = "NextGen-Amplicon"
    try:
        app_name += " v" + json.loads((BASE_DIR.parent / "version.json").read_text())["version"]
    except Exception:
        pass
    # One folder is the ordinary case and gets the result report.
    if len(runs) == 1 and not req.compare:
        doc = rb.build_profile_html(runs[0], title=req.title, subtitle=req.subtitle,
                                    app=app_name, company=req.company or "",
                                    top_asv=max(1, min(int(req.top_asv or 30), 500)),
                                    archaea=req.archaea)
    else:
        mm = None
        try:                          # runs of different markers (12S + 18S + COI of the same samples)
            mm = importlib.import_module("multimarker_report")
            importlib.reload(mm)
        except Exception:
            mm = None
        if mm is not None and mm.is_multimarker(runs):
            doc = mm.build_multimarker_html(runs, title=req.title, subtitle=req.subtitle,
                                            app=app_name, company=req.company or "")
        else:
            doc = rb.build_html(runs, title=req.title, subtitle=req.subtitle,
                                app=app_name, company=req.company or "")

    stem = "report_" + "_".join(r.label for r in runs)[:60].replace(" ", "_")
    stem = re.sub(r"[^A-Za-z0-9_.-]", "", stem) or "report"
    if (req.format or "pdf").lower() in ("docx", "word"):
        return _report_docx(doc, stem, "amplicon")
    doc = U2.brand(doc, "amplicon")
    out_dir = Path(tempfile.gettempdir()) / "amplicon_reports"
    out_dir.mkdir(exist_ok=True)
    pdf_path = out_dir / f"{stem}.pdf"
    try:
        # A package installed while this process was already running is invisible
        # until the import system re-reads site-packages.
        importlib.invalidate_caches()
        from weasyprint import HTML as _WH
        _WH(string=doc).write_pdf(str(pdf_path))
    except ImportError:
        # Hand back the HTML rather than nothing — it prints to PDF from a browser.
        html_path = out_dir / f"{stem}.html"
        html_path.write_text(doc, encoding="utf-8")
        # Name the interpreter. The backend runs from its own venv, so "pip install
        # weasyprint" typed at a conda or system prompt installs it somewhere this
        # process will never look, and the message repeats with the package already
        # "installed" as far as the user can tell.
        return JSONResponse(status_code=501, content={
            "error": "weasyprint is not installed in the environment the backend runs in",
            "hint": f"{sys.executable} -m pip install weasyprint",
            "python": sys.executable,
            "html": str(html_path)})
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"PDF build failed: {e}"})

    return FileResponse(str(pdf_path), media_type="application/pdf",
                        filename=pdf_path.name)


# ── 7. Replot with custom colours ─────────────────────────────────────────────
class ReplotBody(BaseModel):
    colors: dict   # {"Phylum": {"Bacillota": "#ff0000", ...}, "Class": {...}, ...}

@app.post("/replot/{job_id}")
def replot_job(job_id: str, body: ReplotBody):
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    j = jobs[job_id]
    if j.get("status") not in ("completed", "error"):
        return JSONResponse(status_code=400, content={"error": "Job not completed yet"})

    output_dir = j.get("output_dir", "")
    if not output_dir or not os.path.isdir(output_dir):
        return JSONResponse(status_code=400, content={"error": "Output directory not found"})

    # Save colours to a JSON file the R script will read
    colors_file = os.path.join(output_dir, "custom_colors.json")
    with open(colors_file, "w") as f:
        json.dump(body.colors, f)

    # Also save a copy of the metadata file path so replot.R can load it
    meta_path = j.get("metadata_path", "")

    # Build replot.R command
    replot_script = str(R_SCRIPTS_DIR / "replot.R")
    cmd = [
        "Rscript", replot_script,
        "--output",     output_dir,
        "--colorsFile", colors_file,
    ]
    if meta_path and os.path.isfile(meta_path):
        import shutil
        dest = os.path.join(output_dir, "metadata.csv")
        # Only copy if the source and destination are different files
        if os.path.abspath(meta_path) != os.path.abspath(dest):
            shutil.copy(meta_path, dest)

    try:
        result = subprocess.run(
            cmd, capture_output=True, text=True, timeout=300
        )
        if result.returncode != 0:
            return JSONResponse(status_code=500, content={
                "error": "Replot failed",
                "detail": result.stderr[-2000:] if result.stderr else ""
            })
        return {"ok": True, "message": "Plots regenerated with custom colours"}
    except subprocess.TimeoutExpired:
        return JSONResponse(status_code=504, content={"error": "Replot timed out (>5 min)"})
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": str(e)})

# ── helpers: delete files on disk for a job ──────────────────────────────────
def _job_disk_usage(job_id: str) -> dict:
    """What deleting this job would actually destroy.

    Callers show this to the user BEFORE they confirm. "Delete job" sounds like
    it removes a row from a list; it also removes the uploaded FASTQ files,
    which may be the only copy on this machine.
    """
    info = {"results_files": 0, "results_mb": 0.0,
            "upload_files": 0, "upload_mb": 0.0}
    for folder, nkey, mkey in ((job_out(job_id), "results_files", "results_mb"),
                               (job_in(job_id),  "upload_files",  "upload_mb")):
        if not folder.exists():
            continue
        n = 0
        b = 0
        for f in folder.rglob("*"):
            if f.is_symlink():
                continue          # imported from a local folder — not ours to delete
            if f.is_file():
                n += 1
                try:
                    b += f.stat().st_size
                except OSError:
                    pass
        info[nkey] = n
        info[mkey] = round(b / 1_048_576, 1)
    return info

def _delete_job_files(job_id: str):
    """Delete upload folder and results folder for a job (best-effort).

    An archived job's files are on the backup drive, so that is what has to go:
    deleting only the (empty) server folders would drop the row from the history
    and leave hundreds of GB on the backup drive under an id nobody can map back
    to a job."""
    import job_archive as _ja
    j = jobs.get(job_id) or {}
    bk = _ja.job_root(job_id, j)
    if bk and bk.is_dir():
        try:
            shutil.rmtree(bk)
            print(f"[delete] Removed the backup copy {bk}")
        except Exception as e:
            print(f"[delete] Could not remove the backup copy {bk}: {e}")
    for folder in (job_in(job_id), job_out(job_id), UPLOAD_DIR / job_id, RESULTS_DIR / job_id):
        if folder.exists():
            try:
                shutil.rmtree(folder)
                print(f"[delete] Removed {folder}")
            except Exception as e:
                print(f"[delete] Could not remove {folder}: {e}")

# ── 7c. Move a finished job's files to a backup drive ─────────────────────────
# The whole job (uploads and results) goes to archive_root/<job_id>/, the job
# keeps its row, and job_in()/job_out() point at the new place so a report can
# still be opened and rebuilt from there. One mover at a time: ticking ten jobs
# queues ten moves rather than starting ten copies across one drive.
# Design: docs/superpowers/specs/2026-12-24-job-archive-design.md
import job_archive as _ja

_ARCHIVE_Q: "queue.Queue[tuple[str, str]]" = queue.Queue()
_ARCHIVE_THREAD = None
_ARCHIVE_LOCK = threading.Lock()


def _archive_set(job_id: str, save: bool = True, **kw):
    """Update a job's archive record. save=False for progress: save_jobs()
    serialises the WHOLE history, and twice a second for the hours a 200 GB copy
    takes is tens of GB written to the disk this feature exists to empty, plus
    that much lock contention against every console poll."""
    with jobs_lock:
        j = jobs.get(job_id)
        if not j:
            return
        a = dict(j.get("archive") or {})
        a.update(kw)
        j["archive"] = a
        if save:
            save_jobs()


def _archive_worker():
    while True:
        job_id, what = _ARCHIVE_Q.get()
        try:
            j = jobs.get(job_id)
            if not j:
                continue
            last = [0.0, 0.0]

            def prog(done, total, files):
                # in memory twice a second (the console polls it), on disk once
                # a minute — enough that a crash does not lose the whole story,
                # cheap enough not to rewrite the history 60 times a minute
                now = time.time()
                if now - last[0] < 0.5 and done < total:
                    return
                to_disk = now - last[1] > 60 or done >= total
                if to_disk:
                    last[1] = now
                last[0] = now
                _archive_set(job_id, save=to_disk, moved_bytes=done, bytes=total, files=files)

            if what == "archive":
                _archive_set(job_id, state="moving", root=str(_ja.root() or ""),
                             moved_bytes=0, error="")
                res = _ja.move_job(job_id, j, job_in(job_id), job_out(job_id), progress=prog)
                with jobs_lock:
                    jobs[job_id]["input_dir"]  = res["uploads"]
                    jobs[job_id]["output_dir"] = res["results"]
                    jobs[job_id]["archive"] = {"state": "done", "root": str(_ja.root() or ""),
                                               "at": time.time(), "files": res["files"],
                                               "bytes": res["bytes"], "moved_bytes": res["bytes"]}
                    save_jobs()
                print(f"[archive] {job_id} moved to {res['results']}")
            else:
                _archive_set(job_id, state="restoring", error="")
                res = _ja.restore_job(job_id, j, UPLOAD_DIR / job_id, RESULTS_DIR / job_id,
                                      progress=prog)
                with jobs_lock:
                    jobs[job_id].pop("input_dir", None)
                    jobs[job_id].pop("output_dir", None)
                    jobs[job_id].pop("archive", None)
                    save_jobs()
                print(f"[archive] {job_id} restored to the server")
        except Exception as e:
            # Nothing was deleted: move_job/restore_job only delete after a
            # verified copy. Where the files are is decided by looking at the
            # disk, never by what the request was trying to do — a second
            # archive attempt that fails because the destination already exists
            # used to mark a finished archive "on the server" while its files
            # were only on the backup drive, which wedged the job for good.
            print(f"[archive] {job_id} failed: {e}")
            j = jobs.get(job_id) or {}
            bk = _ja.job_root(job_id, j, any_state=True)
            # "a folder exists over there" is not evidence that THIS job was
            # archived: a second attempt that fails because the destination
            # already exists would otherwise mark the job Backup while its
            # complete server copy is untouched, telling the user 200 GB was
            # freed when nothing was.
            whole = _ja.is_complete_archive(bk, job_id)
            server_has = any(d.is_dir() and any(d.iterdir())
                             for d in (UPLOAD_DIR / job_id, RESULTS_DIR / job_id))
            if what == "restore" and whole:
                # A restore that stopped part way: the backup copy is complete
                # (it is removed only as the last step), so the job stays
                # archived and whatever reached the server is swept up — it is
                # a duplicate, and leaving it would both waste the space the
                # restore was meant to use and block the next attempt.
                for d in (UPLOAD_DIR / job_id, RESULTS_DIR / job_id):
                    shutil.rmtree(d, ignore_errors=True)
                server_has = False
            still_there = whole and not server_has
            if still_there:
                with jobs_lock:
                    if job_id in jobs:
                        jobs[job_id]["input_dir"]  = str(bk / "uploads")
                        jobs[job_id]["output_dir"] = str(bk / "results")
                        save_jobs()
                _archive_set(job_id, state="done", error=str(e)[:300])
            else:
                # The files are on the server (or half of them are, after a
                # failed restore). Clear the pointers with the state, or the job
                # says "on the server" while input_dir/output_dir still name the
                # backup drive — readable, but un-archivable, un-restorable and
                # invisible to the orphan sweep.
                with jobs_lock:
                    if job_id in jobs:
                        jobs[job_id].pop("input_dir", None)
                        jobs[job_id].pop("output_dir", None)
                        save_jobs()
                _archive_set(job_id, state="", error=str(e)[:300])
        finally:
            _ARCHIVE_Q.task_done()


def _archive_start():
    global _ARCHIVE_THREAD
    with _ARCHIVE_LOCK:
        if _ARCHIVE_THREAD is None or not _ARCHIVE_THREAD.is_alive():
            _ARCHIVE_THREAD = threading.Thread(target=_archive_worker, daemon=True)
            _ARCHIVE_THREAD.start()


# A job worth archiving is one that has run. An "uploaded" job's only purpose is
# to be run, and the run reads the server's upload folder — archiving it would
# make it permanently unrunnable while the console still offers the run button.
_ARCHIVABLE_STATUSES = ("completed", "error", "cancelled")


def _archive_busy_block(job_id: str):
    """A JSONResponse when the job's files are being moved, else None. The guard
    the other way round: _job_task_running stops a move while work is in flight,
    and this stops work being started on a folder the mover is about to copy —
    a write that lands mid-copy fails verification and throws away the whole
    move, reported to the user as if the disk were faulty."""
    import job_archive as _ja
    if _ja.is_busy(jobs.get(job_id) or {}):
        return JSONResponse(status_code=409, content={"error":
            "This job's files are being moved to the backup drive right now. "
            "Try again when that has finished."})
    return None


def _archive_blocks_run(job_id: str):
    """A JSONResponse when this job must not be run, re-run or reset, else None.

    A job whose files are on the backup drive has its input_dir and output_dir
    pointing THERE. Running it would read an empty upload folder on the server,
    write its results to the server, and — through reset — delete the only copy
    of the old results. Every entry point has to ask: /run, /jobs/{id}/resume
    and /jobs/{id}/reset, not just the one that happened to be found first."""
    import job_archive as _ja
    j = jobs.get(job_id) or {}
    if _ja.is_archived(j):
        return JSONResponse(status_code=400, content={"error":
            "The files of this job are on the backup drive. Bring them back to the server "
            "first (the job page has the button) — running it from here would read an empty "
            "folder and could delete the only copy of its results."})
    if _ja.is_busy(j):
        return JSONResponse(status_code=400, content={"error":
            "This job's files are being moved right now. Wait for that to finish."})
    return None


def _same_disk(p: Path) -> bool:
    """A root on the same filesystem as the results folder frees nothing — and on
    WSL that is exactly what an unmounted drive looks like, so this is also what
    stops a job being 'archived' into an empty mount point on the server disk."""
    try:
        return p.stat().st_dev == RESULTS_DIR.stat().st_dev
    except OSError:
        return False


def _job_task_running(job_id: str) -> bool:
    """A package build or customer report in flight writes into the job's result
    folder. Moving it out from under that is how a half-written zip happens."""
    for tid, t in list(TASKS.items()):
        if str(tid).split("~")[0] == job_id and t.get("status") in ("running", "queued"):
            return True
    if (CUSTOM_REPORTS.get(job_id) or {}).get("status") == "running":
        return True
    # /results/{id}/render_r runs Rscript for minutes in a bare thread, writing
    # into the job's own result folder
    r = (R_RENDER.get(job_id) or {}) if isinstance(globals().get("R_RENDER"), dict) else {}
    return str(r.get("state") or r.get("status") or "") == "running"


class ArchiveRequest(BaseModel):
    job_ids: List[str]


class ArchiveRootRequest(BaseModel):
    path: str


@app.get("/archive/status")
def archive_status():
    """Is a backup drive set up, is it reachable, and how much room is on it."""
    st = _ja.status()
    st["busy"] = [jid for jid, j in jobs.items() if _ja.is_busy(j)]
    return st


@app.post("/archive/root")
def archive_set_root(req: ArchiveRootRequest):
    """Where archived jobs go. Empty turns the feature off (nothing moves back)."""
    path = (req.path or "").strip()
    if path:
        # resolve first and store the resolved path: a relative root is read
        # against whatever folder the backend happens to start in next time, and
        # it is copied into every archived job's record. Validate before
        # creating, so a refused path does not leave a folder behind.
        try:
            p = Path(path).expanduser()
            if not p.is_absolute():
                p = (Path.cwd() / p)
            p = p.resolve()
        except Exception as e:
            return JSONResponse(status_code=400,
                                content={"error": f"cannot use {path}: {e}"})
        # p.parent == p is only "/" here; a drive on this machine is /mnt/i,
        # whose parent is /mnt — and the whole drive is not ours to keep a
        # marker, a trash folder and a cleanup sweep in
        if p.parent == p or os.path.ismount(p) or p.parent == Path("/mnt"):
            return JSONResponse(status_code=400, content={"error":
                f"{p} is a whole drive — make a folder on it (for example "
                f"{p / 'Backup_result'}) and use that instead"})
        if p == BASE_DIR.resolve() or BASE_DIR.resolve() in p.parents:
            return JSONResponse(status_code=400, content={"error":
                f"{p} is inside the program's own folder — pick a folder on another drive"})
        probe = p
        while not probe.exists() and probe.parent != probe:
            probe = probe.parent
        if _same_disk(probe):
            return JSONResponse(status_code=400, content={"error":
                f"{p} is on the same disk as the results folder, so moving a job there would "
                "free nothing. If this is meant to be a separate drive, it is not mounted right "
                "now — mount it first, or the files would be written to the folder the mount "
                "point hides."})
        try:
            p.mkdir(parents=True, exist_ok=True)
        except Exception as e:
            return JSONResponse(status_code=400,
                                content={"error": f"cannot use {p}: {e}"})
        if not os.access(p, os.W_OK):
            return JSONResponse(status_code=400,
                                content={"error": f"{p} cannot be written to"})
        if _same_disk(p):
            return JSONResponse(status_code=400, content={"error":
                f"{p} is on the same disk as the results folder, so moving a job there would "
                "free nothing. If this is meant to be a separate drive, it is not mounted "
                "right now — mount it first."})
        path = str(p)
    _ja.set_root(path)
    return _ja.status()


@app.get("/archive/plan")
def archive_plan(job_ids: str = ""):
    """What ticking these jobs would move — files and GB, for the confirmation."""
    out, files, total = [], 0, 0
    skip = []
    for jid in [s for s in job_ids.split(",") if s]:
        j = jobs.get(jid)
        if not j:
            continue
        n, b = _ja.measure(job_in(jid), job_out(jid))
        # a job already on the backup drive frees nothing: measuring it there
        # and adding it to the total promised space that was never coming back
        done = _ja.is_archived(j) or _ja.is_busy(j)
        movable = j.get("status") in _ARCHIVABLE_STATUSES and j.get("status") not in _LIVE_STATUSES
        if done or not movable:
            skip.append({"job_id": jid, "job_name": j.get("job_name", ""),
                         "why": "already on the backup drive" if done
                                else "has not been run yet"})
            continue
        files += n
        total += b
        out.append({"job_id": jid, "job_name": j.get("job_name", ""), "files": n,
                    "gb": round(b / 1e9, 2), "archived": False,
                    "status": j.get("status")})
    return {"jobs": out, "skipped": skip, "files": files, "gb": round(total / 1e9, 2),
            "root": str(_ja.root() or ""), "reachable": _ja.reachable(),
            "why": "" if _ja.reachable() else _ja.why_unreachable()}


@app.post("/jobs/archive")
def archive_jobs(req: ArchiveRequest):
    """Queue these finished jobs to have their files moved to the backup drive."""
    if not _ja.root():
        return JSONResponse(status_code=400, content={
            "error": "No backup folder is set up. Settings → Backup folder."})
    if not _ja.reachable():
        return JSONResponse(status_code=400, content={
            "error": "Cannot move anything: " + _ja.why_unreachable()})
    queued, skipped = [], []
    # The check and the claim are one step, under the lock: two tabs (or a
    # double click) both passed the is_busy() test a moment apart, both queued,
    # and the second move then failed on a destination that already existed.
    for jid in req.job_ids:
        with jobs_lock:
            j = jobs.get(jid)
            why = None
            if not j:
                why = "not found"
            elif j.get("status") in _LIVE_STATUSES:
                why = "the job is still running"
            elif j.get("status") not in _ARCHIVABLE_STATUSES:
                why = "this job has not been run yet — there is nothing to archive"
            elif _ja.is_archived(j):
                why = "already on the backup drive"
            elif _ja.is_busy(j):
                why = "already being moved"
            elif _job_task_running(jid):
                why = "a report or package is being built for this job right now"
            if why:
                skipped.append({"job_id": jid, "why": why})
                continue
            a = dict(j.get("archive") or {})
            a.update({"state": "moving", "moved_bytes": 0, "error": "",
                      "root": str(_ja.root() or "")})
            j["archive"] = a
        _ARCHIVE_Q.put((jid, "archive"))
        queued.append(jid)
    if queued:
        with jobs_lock:
            save_jobs()                      # once for the batch, not once per job
        _archive_start()
    return {"queued": queued, "skipped": skipped}


@app.post("/jobs/{job_id}/restore")
def restore_job(job_id: str):
    """Bring an archived job's files back to the server."""
    j = jobs.get(job_id)
    if not j:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    if not _ja.is_archived(j):
        return JSONResponse(status_code=400, content={"error": "This job is already on the server"})
    if not _ja.reachable():
        return JSONResponse(status_code=400, content={
            "error": "Cannot bring it back: " + _ja.why_unreachable()})
    _archive_set(job_id, state="restoring", moved_bytes=0, error="")
    _ARCHIVE_Q.put((job_id, "restore"))
    _archive_start()
    return {"job_id": job_id, "state": "restoring"}


@app.get("/jobs/{job_id}/archive")
def job_archive_state(job_id: str):
    """Where this job's files are, for the badge and the progress line."""
    j = jobs.get(job_id)
    if not j:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    a = dict(j.get("archive") or {})
    a["where"] = "backup" if _ja.is_archived(j) else "server"
    a["reachable"] = _ja.reachable() if a["where"] == "backup" else True
    a["why"] = "" if a["reachable"] else _ja.why_unreachable()
    a["path"] = str(_ja.job_root(job_id, j, any_state=True) or "")
    return a


# ── 8. Delete single job from history ─────────────────────────────────────────
# Statuses where the job is still the executor's business. "running" was the
# only one refused, but a QUEUED job has a future waiting on it and a job paused
# at a checkpoint has a live R process polling for the signal file — deleting
# either removes the folder out from under a process that is about to use it.
_LIVE_STATUSES = ("running", "queued", "waiting_checkpoint")

@app.get("/history/{job_id}/usage")
def history_usage(job_id: str):
    """What deleting this job would destroy — for a confirmation prompt."""
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    st = jobs[job_id].get("status")
    info = _job_disk_usage(job_id)
    info["job_id"]    = job_id
    info["job_name"]  = jobs[job_id].get("job_name", "")
    info["status"]    = st
    info["deletable"] = st not in _LIVE_STATUSES
    # the counts above are of the backup drive for an archived job, so the
    # dialog has to say which disk "from disk" means
    import job_archive as _ja
    info["archived"] = _ja.is_archived(jobs[job_id])
    info["archive_path"] = str(_ja.job_root(job_id, jobs[job_id]) or "")
    return info

@app.delete("/history/{job_id}")
def delete_history(job_id: str):
    """Remove a finished job from history and delete its files on disk.

    This is permanent: shutil.rmtree on the results folder AND on the uploaded
    reads. There is no trash. The response says what went, so the caller can
    report something true rather than just "deleted".
    """
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    st = jobs[job_id].get("status")
    if st in _LIVE_STATUSES:
        return JSONResponse(status_code=400, content={
            "error": f"Cannot delete a job that is {st}",
            "message": "Cancel it first, then delete it.",
        })
    removed = _job_disk_usage(job_id)
    if _srv.server_on():                           # server mode: 15-day trash, not rmtree
        try:
            it = _srv.delete_job_to_trash(job_id, _srv_auth.current_user_name() or "")
        except Exception as e:
            # the message says what happened and that nothing was lost; raised,
            # it would reach the console as a 500 with no body to read
            return JSONResponse(status_code=400, content={"error": str(e)})
        return {"deleted": job_id, "removed": removed, "trash": it["id"], "purge_at": it["purge_at"]}
    _delete_job_files(job_id)
    with jobs_lock:
        del jobs[job_id]
        save_jobs()
    return {"deleted": job_id, "removed": removed}

# -- 9a. Clear all finished history ------------------------------------------
@app.delete("/history")
def clear_history():
    if _srv.server_on():                           # server mode: each job into the 15-day trash
        with jobs_lock:
            to_del = [jid for jid, j in jobs.items()
                      if j.get("status") in ("completed", "cancelled", "error", "uploaded")]
        done, failed = [], []
        for jid in to_del:
            try:
                _srv.delete_job_to_trash(jid, _srv_auth.current_user_name() or "")
                done.append(jid)
            except Exception as e:
                # one job that cannot be trashed (its backup drive is away) must
                # not abandon the rest half way through with a 500
                failed.append({"job_id": jid, "job_name": (jobs.get(jid) or {}).get("job_name", ""),
                               "why": str(e)})
        return {"cleared": len(done), "trash": True, "failed": failed}
    with jobs_lock:
        # Same rule as the single delete: anything the executor still owns is
        # left alone. Listing the safe statuses rather than excluding the live
        # ones means a status nobody has thought of yet is kept, not destroyed.
        to_del = [jid for jid, j in jobs.items()
                  if j.get("status") in ("completed", "cancelled", "error", "uploaded")]
        for jid in to_del:
            _delete_job_files(jid)
            del jobs[jid]
        save_jobs()
    return {"cleared": len(to_del)}

# -- 9b. Cleanup orphaned result folders on disk -------------------------------
@app.delete("/results/cleanup")
def cleanup_orphan_results():
    """Remove result/upload folders on disk that have no matching job in history."""
    known_ids = set(jobs.keys())
    removed = []
    errors = []
    for folder_root in (RESULTS_DIR, UPLOAD_DIR):
        if not folder_root.exists():
            continue
        for subfolder in folder_root.iterdir():
            if subfolder.is_dir() and subfolder.name not in known_ids:
                try:
                    shutil.rmtree(subfolder)
                    removed.append(subfolder.name)
                    print(f"[cleanup] Removed orphan: {subfolder}")
                except Exception as e:
                    errors.append(str(e))
                    print(f"[cleanup] Could not remove {subfolder}: {e}")
    # The backup drive collects orphans of its own: a job folder whose row is
    # gone, and the debris of a move that was interrupted. Nothing else ever
    # looks there, so they would sit on that drive for good.
    # The backup drive is a folder the USER chose, on a drive that holds their
    # other work. The old sweep deleted every folder there whose name was not a
    # job id, which on a drive root would take $RECYCLE.BIN and the lab's own
    # folders with it — permanently, behind a confirmation that says only
    # "result / upload folders". So: only what this app demonstrably wrote —
    # a folder carrying the job.json an archive always has, and the debris of
    # an interrupted move.
    import job_archive as _ja
    for d in _ja.orphans(known_ids):
        try:
            shutil.rmtree(d)
            removed.append(str(d))
            print(f"[cleanup] Removed orphan on the backup drive: {d}")
        except Exception as e:
            errors.append(str(e))
    return {"removed": len(removed), "paths": removed, "errors": errors}

# -- 9c. Database paths -------------------------------------------------------
@app.get("/qc/{job_id}")
def read_quality(job_id: str, primer_f: str = "", primer_r: str = "", expected_len: int = 0, single: int = 0):
    """Read quality of an upload, before any run: per-position quality, lengths,
    and a truncLen suggestion for paired amplicons (read_qc.py). Cached until
    the files or the primers change."""
    d = job_in(job_id)
    if not d.is_dir():
        return JSONResponse(status_code=404, content={"error": "upload not found"})
    try:
        import read_qc
        files = sorted(f for f in d.rglob("*") if f.is_file() and read_qc.FQ_RE.search(f.name))
        sig = json.dumps([primer_f, primer_r, expected_len, bool(single),
                          [(f.name, f.stat().st_size, int(f.stat().st_mtime)) for f in files]])
        cache = d / "_read_qc.json"
        if cache.exists():
            c = json.loads(cache.read_text())
            if c.get("_sig") == sig:
                return c
        res = read_qc.run(str(d), primer_f, primer_r, expected_len or None, n=10000, single=bool(single))
        res["_sig"] = sig
        cache.write_text(json.dumps(res))
        return res
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"read QC failed: {e}"})


class TruncAdviceRequest(BaseModel):
    settings: dict = {}                  # the form's primers, cutadapt, maxEE, trimLeft and orientation settings
    rows: Optional[List[dict]] = None    # the form's sample table [{sample, file1, file2}]
    truncLen_F: Optional[int] = None     # the values in the form, judged beside the advice
    truncLen_R: Optional[int] = None


_ADVICE_LOCKS: dict = {}


@app.post("/trunc_advice/{job_id}")
def trunc_advice_for(job_id: str, req: TruncAdviceRequest):
    """truncLen for the uploaded samples, before any run: a subsample of every sample goes through the run's own
    primer removal and filter (trunc_advice.py). Says what to set and how many reads each sample keeps, at the
    advice and at the values in the form. Nothing in the upload is changed."""
    if not _JOB_ID_RE.fullmatch(job_id) or job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "upload not found"})
    d = job_in(job_id)
    if not d.is_dir():
        return JSONResponse(status_code=404, content={"error": "upload not found"})
    import trunc_advice
    with _ADVICE_LOCKS.setdefault(job_id, threading.Lock()):       # one reading of the files at a time
        try:
            return trunc_advice.advise(d, req.settings, req.rows, req.truncLen_F, req.truncLen_R)
        except ValueError as e:
            return JSONResponse(status_code=400, content={"error": str(e)})
        except Exception as e:
            return JSONResponse(status_code=500, content={"error": f"the reads could not be checked: {e}"})


@app.get("/databases")
def get_databases():
    """Return available taxonomy databases and their paths."""
    db_dir = BASE_DIR / "databases"
    db_paths_file = db_dir / "db_paths.json"
    result = {"db_dir": str(db_dir), "databases": {}, "available": []}
    if db_paths_file.exists():
        try:
            import json as _json
            db_paths = _json.loads(db_paths_file.read_text())
            result["databases"] = db_paths
            result["available"] = [k for k, v in db_paths.items() if v and Path(v).exists()]
        except Exception as e:
            result["error"] = str(e)
    try:
        result["kraken2_indexes"] = _kraken2_indexes()      # the shotgun form's index picker
    except Exception:
        result["kraken2_indexes"] = []
    result["humann"] = _humann_status(result.get("databases") or {})
    return result


# ── Shotgun: the Kraken 2 indexes on this computer, and whether HUMAnN can run ──
def _kraken2_indexes() -> list:
    """Every Kraken 2 index this computer has: the one registered as kraken2_db, its neighbours
    (setup_shotgun.sh puts each release in its own folder beside it) and anything under
    databases/kraken2/. An index is a folder holding hash.k2d."""
    db_dir = BASE_DIR / "databases"
    reg = ""
    try:
        reg = json.loads((db_dir / "db_paths.json").read_text()).get("kraken2_db", "") or ""
    except Exception:
        pass
    roots = [db_dir / "kraken2"]
    if reg:
        roots += [Path(reg), Path(reg).parent]
    seen, out = set(), []
    for root in roots:
        try:
            cands = [root] + sorted(p for p in root.iterdir() if p.is_dir()) if root.is_dir() else []
        except Exception:
            cands = []
        for d in cands:
            try:
                if not (d / "hash.k2d").exists() or str(d) in seen:
                    continue
                seen.add(str(d))
                gb = round(sum(f.stat().st_size for f in d.glob("*.k2d")) / 1_073_741_824, 1)
                # Kraken 2 loads the .k2d files whole and little else: the index's own size is the
                # requirement, plus the per-thread buffers. The old hint added a third on top,
                # which told a machine with 85 GB free that a 71 GB index needed 96 GB and could
                # not be used — it can, and the index size is what the user has to compare.
                out.append({"path": str(d), "name": d.name, "size_gb": gb,
                            "registered": bool(reg) and str(d) == str(Path(reg)),
                            "ram_hint_gb": max(8, int(gb * 1.12 + 2))})
            except Exception:
                continue
    out.sort(key=lambda r: (not r["registered"], r["name"]))
    return out


@app.get("/shotgun/indexes")
def shotgun_indexes():
    """The Kraken 2 indexes the shotgun form can pick from."""
    return {"indexes": _kraken2_indexes()}


def _humann_status(dbp: dict | None = None) -> dict:
    """Whether the HUMAnN function profile can run on this computer, and why not when it cannot.
    Read by the shotgun form, by /databases and by the queue (a function run holds the machine,
    so it only claims the machine when it can really do the work)."""
    try:
        import shotgun_func as _SF
        import shotgun_pipeline as _SP
        if dbp is None:
            try:
                dbp = json.loads((BASE_DIR / "databases" / "db_paths.json").read_text())
            except Exception:
                dbp = {}
        why = _SF.missing_reason(dbp, _SP.conda_bases())
        return {"ready": not why, "reason": why, "db_dir": dbp.get("humann_db", "")}
    except Exception as e:
        return {"ready": False, "reason": f"the function step is not installed: {e}", "db_dir": ""}


@app.get("/shotgun/humann_status")
def shotgun_humann_status():
    return _humann_status()


# -- 9b2. Database file browser -----------------------------------------------
@app.get("/databases/browse")
def browse_databases():
    """List all database files inside the databases/ folder for the browser picker."""
    db_dir = BASE_DIR / "databases"
    db_dir.mkdir(parents=True, exist_ok=True)

    DB_EXTS = {".gz", ".fasta", ".fa", ".fastq"}
    # release label + checksum status written by download_databases.sh
    try:
        _man = json.loads((db_dir / "db_manifest.json").read_text())
    except Exception:
        _man = {}
    files = []
    for f in sorted(db_dir.rglob("*")):
        if f.is_file() and f.suffix in DB_EXTS and not f.name.endswith(".part"):
            rel = f.relative_to(db_dir)
            ent = _man.get(str(f), {})
            row = {
                "name":     f.name,
                "path":     str(f),
                "rel_path": str(rel),
                "size_mb":  round(f.stat().st_size / 1_048_576, 1),
            }
            if ent.get("label"):
                row["label"] = ent["label"]
            if ent.get("md5_expected") and ent.get("md5"):
                row["md5_ok"] = ent["md5_expected"] == ent["md5"]
            files.append(row)

    return {
        "db_dir": str(db_dir),
        "files":  files,
    }

# -- 9c0. Offline type-strain genomes (ONT-WGS) ------------------------------
# wgs_typestrain_db.py fills ~/.ngamp_wgs_refs with every NCBI type-strain genome
# so the type-strain comparison runs offline. The app shows its age, reminds at
# 3 months (6 = overdue) and can start a refresh, which only downloads what is new.
_TS_CACHE = Path.home() / ".ngamp_wgs_refs"


def _ts_build_running() -> bool:
    try:
        import wgs_typestrain_db as _tsdb
        if _tsdb.summary(_TS_CACHE).get("running"):
            return True
    except Exception:
        pass
    try:   # a build started from a terminal by an older script writes no pid file
        return subprocess.run(["pgrep", "-f", "wgs_typestrain_db.py build"],
                              capture_output=True).returncode == 0
    except Exception:
        return False


@app.get("/wgs/typestrains")
def typestrain_db_status():
    try:
        import wgs_typestrain_db as _tsdb
        st = _tsdb.summary(_TS_CACHE)
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"status unavailable: {e}"})
    st["running"] = st.get("running") or _ts_build_running()
    st["free_gb"] = round(shutil.disk_usage(_TS_CACHE if _TS_CACHE.exists() else Path.home()).free / 1e9, 1)
    try:
        lines = (_TS_CACHE / "build.log").read_text(errors="replace").splitlines()
        st["log_tail"] = lines[-6:]
    except Exception:
        st["log_tail"] = []
    return st


@app.post("/wgs/typestrains/update")
def typestrain_db_update():
    if _ts_build_running():
        return JSONResponse(status_code=409, content={"error": "A download is already running."})
    _TS_CACHE.mkdir(parents=True, exist_ok=True)
    first = not (_TS_CACHE / "offline_db.json").exists()
    need = 40 if first else 5
    free = shutil.disk_usage(_TS_CACHE).free / 1e9
    if free < need:
        return JSONResponse(status_code=400, content={
            "error": f"Only {free:.0f} GB free in {_TS_CACHE}; about {need} GB is needed."})
    tool = BASE_DIR / "wgs_typestrain_db.py"
    log = open(_TS_CACHE / "build.log", "a")
    log.write(f"\n=== update started from the app {time.strftime('%Y-%m-%d %H:%M')} ===\n")
    log.flush()
    # own session: the download carries on if the backend is restarted
    subprocess.Popen([sys.executable, str(tool), "build", "--cache", str(_TS_CACHE)],
                     stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                     cwd=str(BASE_DIR), start_new_session=True)
    return {"started": True, "first_build": first}


# -- 9c. Worker config --------------------------------------------------------
@app.get("/config")
def get_config():
    return {"max_workers": MAX_WORKERS, "pause_minutes": _QCFG["pause_minutes"]}

@app.post("/config")
def set_config(cfg: WorkerConfig):
    """Jobs at once and the pause between jobs; saved, so a restart keeps them. Running
    jobs are never stopped; waiting jobs follow the new numbers at once."""
    global MAX_WORKERS
    MAX_WORKERS = max(1, min(cfg.max_workers, 16))
    _QCFG["max_workers"] = MAX_WORKERS
    if cfg.pause_minutes is not None:
        _QCFG["pause_minutes"] = max(0.0, min(float(cfg.pause_minutes), 120.0))
    GATE.configure(slots=MAX_WORKERS, pause=60 * _QCFG["pause_minutes"])
    _save_queue_cfg(_QCFG)
    return get_config()


def _job_row(jid: str) -> dict:
    j = jobs.get(jid) or TASKS.get(jid) or {}
    return {"job_id": jid, "job_name": j.get("job_name") or jid, "marker": j.get("marker", ""),
            "status": j.get("status", ""), "step_label": j.get("step_label", ""), "run_at": j.get("run_at"),
            "started_at": j.get("started_at"), "progress": j.get("progress", 0)}


@app.get("/queue")
def get_queue():
    """What runs, the pause, and the waiting jobs in the order they will run."""
    snap = GATE.snapshot()
    waiting = [dict(_job_row(jid), pos=i, exclusive=jid in snap["exclusive"])
               for i, jid in enumerate([w for w in snap["waiting"] if _visible_job(jobs.get(w) or {})], 1)]
    return {"slots": snap["slots"], "pause_minutes": _QCFG["pause_minutes"], "pause_left": snap["pause_left"],
            "running": [_job_row(jid) for jid in snap["active"]], "waiting": waiting}


@app.post("/queue/move")
def queue_move(req: QueueMove):
    """Change a waiting job's place (1 = next to run); the order is saved for a restart."""
    if not GATE.move(req.job_id, req.to):
        return JSONResponse(status_code=400, content={"error": "this job is not waiting in the queue"})
    with jobs_lock:
        for jid, sq in GATE.seqs().items():
            if jid in jobs:
                jobs[jid]["queue_seq"] = sq
        save_jobs()
    return get_queue()

# -- 10. Download ZIP ---------------------------------------------------------
@app.get("/download/{job_id}")
def download_zip(job_id: str):
    """Every result file of the job. Written to disk (results/<job>/packages/) and reused while
    nothing in the results changed — a big job no longer has to fit in memory."""
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    busy = _archive_busy_block(job_id)      # it writes the zip into the folder
    if busy:
        return busy
    output_dir = job_out(job_id)
    if not output_dir.exists():
        return JSONResponse(status_code=404, content={"error": "Results not found"})
    import importlib
    pk = importlib.reload(importlib.import_module("packages"))
    marker = jobs[job_id].get("marker", "")
    safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", jobs[job_id].get("job_name") or job_id)
    filename = f"{safe_name}_{marker}_results.zip"
    z = output_dir / "packages" / "whole_job.zip"
    with _ZIP_LOCKS.setdefault(job_id, threading.Lock()):     # a double click builds it once
        newest = 0.0
        for dp, dns, fns in os.walk(output_dir):
            dns[:] = [d for d in dns if not d.startswith(".")]
            if Path(dp) == output_dir:
                dns[:] = [d for d in dns if d not in pk.WHOLE_JOB_SKIP]
            for fn in [""] + fns:              # "" = the folder itself: a deleted file changes its mtime
                try:
                    newest = max(newest, os.stat(os.path.join(dp, fn)).st_mtime)
                except OSError:
                    pass
        if not z.exists() or z.stat().st_mtime < newest:
            pk.zip_whole_job(output_dir, z)
    return FileResponse(z, filename=filename, media_type="application/zip")

# -- 12. Taxonomy for colour picker -------------------------------------------
@app.get("/taxonomy/{job_id}")
def get_taxonomy(job_id: str, level: str = "Phylum"):
    if job_id not in jobs:
        return JSONResponse(status_code=404, content={"error": "Job not found"})
    output_dir = jobs[job_id].get("output_dir", "")
    tax_file = Path(output_dir) / "taxonomy_table.csv" if output_dir else None
    if not tax_file or not tax_file.exists():
        tax_file = job_out(job_id) / "taxonomy_table.csv"
    if not tax_file or not tax_file.exists():
        return JSONResponse(status_code=404, content={"error": "taxonomy_table.csv not found"})
    import csv
    taxa = set()
    with open(tax_file) as f:
        reader = csv.DictReader(f)
        for row in reader:
            val = row.get(level, "").strip()
            if val and val not in ("NA", ""):
                # Strip SILVA/UNITE prefixes like p__, c__, etc.
                val = val.lstrip("dpcofgs").lstrip("_").strip()
                if val:
                    taxa.add(val)
    return {"level": level, "taxa": sorted(taxa)}

# -- 13. System stats ---------------------------------------------------------
@app.get("/system-stats")
def system_stats():
    stats: dict = {}
    if HAS_PSUTIL:
        vm = psutil.virtual_memory()
        stats["cpu_pct"]    = psutil.cpu_percent(interval=0.2)
        stats["ram_used_mb"]  = round(vm.used / 1024**2)
        stats["ram_total_mb"] = round(vm.total / 1024**2)
        stats["ram_pct"]      = vm.percent
    stats["active_jobs"] = sum(1 for j in jobs.values() if j.get("status") == "running")
    stats["queued_jobs"] = sum(1 for j in jobs.values() if j.get("status") == "queued")
    return stats

# -- 13b. The desktop program hands out its own newest exe ----------------------
# desktop/release/ (built with `bash desktop/build.sh release`, comes with git / update.sh): every
# NextGen-Amplicon.exe asks the backend it talks to at start-up and updates itself when this one is newer.
_DESKTOP_RELEASE = BASE_DIR.parent / "desktop" / "release"


@app.get("/desktop/launcher.json")
def desktop_launcher_info():
    """Only a release whose exe is really here, at its size: a launcher.json that arrived without its exe (or with
    another one) is not offered, so no notebook is asked to update to a file it cannot get."""
    try:
        info = json.loads((_DESKTOP_RELEASE / "launcher.json").read_text(encoding="utf-8"))
        if (_DESKTOP_RELEASE / "NextGen-Amplicon.exe").stat().st_size != int(info.get("size") or -1):
            raise ValueError("exe does not match launcher.json")
        return info
    except Exception:
        return JSONResponse(status_code=404, content={"error": "no desktop release on this machine"})


@app.get("/desktop/NextGen-Amplicon.exe")
def desktop_launcher_exe():
    f = _DESKTOP_RELEASE / "NextGen-Amplicon.exe"
    if not f.is_file():
        return JSONResponse(status_code=404, content={"error": "no desktop release on this machine"})
    return FileResponse(f, media_type="application/octet-stream", filename="NextGen-Amplicon.exe")

# -- 14. Update endpoints -----------------------------------------------------
try:
    from updater import check_update, apply_update, save_token, get_token

    @app.get("/update/check")
    def update_check():
        return check_update()

    @app.post("/update/apply")
    def update_apply():
        if _srv.server_on():                 # a LAN server updates through Admin → อัปเดต server (holds the queue, restarts)
            return JSONResponse(status_code=409, content={"error": "server mode: use Admin → อัปเดต server"})
        return apply_update()

    @app.post("/update/save-token")
    def update_save_token(body: dict):
        token = body.get("token", "")
        if not token:
            return JSONResponse(status_code=400, content={"error": "token required"})
        save_token(token)
        return {"ok": True}

    @app.get("/update/token-status")
    def update_token_status():
        tok = get_token()
        return {"has_token": bool(tok), "configured": bool(tok)}

except ImportError:
    pass

# -- 15a. QIIME2 pipeline router -----------------------------------------------
try:
    from qiime2_pipeline import router as _q2_router, set_shared_stores as _q2_set_stores
    _q2_set_stores(jobs, log_queues)
    app.include_router(_q2_router)
    print("[qiime2] QIIME2 pipeline router registered at /qiime2/*")
except ImportError as _q2_err:
    print(f"[qiime2] qiime2_pipeline.py not found — QIIME2 endpoints disabled: {_q2_err}")
except Exception as _q2_err:
    print(f"[qiime2] Failed to load qiime2_pipeline: {_q2_err}")

# -- 14b. Result Preview endpoints -------------------------------------------
import re as _re
from fastapi import HTTPException
from fastapi.responses import Response

@app.get("/results/{job_id}/tables")
def preview_tables(job_id: str):
    """List available CSVs and PDFs for a job.
    Priority: r_tables/ and r_plots/ subdirs first (viz_pipeline output).
    Fallback: scan root dir for DADA2-generated taxonomy_*.csv and related files.
    """
    job_dir      = job_out(job_id)
    tables_dir   = job_dir / "r_tables"
    plots_dir    = job_dir / "r_plots"
    summary_file = job_dir / "summary.json"

    tables = sorted([f.name for f in tables_dir.glob("*.csv")]) if tables_dir.exists() else []
    plots  = sorted([f.name for f in plots_dir.glob("*.pdf")])  if plots_dir.exists()  else []

    if (job_dir / "sanger_results.json").exists():
        return {"tables": sorted(f.name for f in job_dir.glob("*.csv")), "plots": [],
                "summary": None, "sanger": True}
    # ONT-WGS writes its tables at the job root and has no taxonomy plots.
    if (job_dir / "wgs_results.json").exists():
        return {
            "tables":  sorted(f.name for f in job_dir.glob("*.csv")),
            "plots":   [],
            "summary": json.loads(summary_file.read_text()) if summary_file.exists() else None,
            "wgs":     True,
        }

    # ── DADA2 fallback: root-level CSVs (taxonomy_*.csv, alpha_diversity.csv, etc.) ──
    # dada2_pipeline.R writes directly to job root; expose them as if they're in r_tables/
    if not tables and job_dir.exists():
        _dada2_csv_patterns = (
            "taxonomy_phylum.csv", "taxonomy_class.csv", "taxonomy_order.csv",
            "taxonomy_family.csv", "taxonomy_genus.csv", "taxonomy_species.csv",
            "alpha_diversity.csv", "bray_curtis_distance_matrix.csv",
            "read_tracking.csv",
            "rarefaction.csv", "shannon_rarefaction.csv", "rank_abundance.csv",
            "specaccum.csv", "faiths_pd.csv", "pca_scores.csv",
            "nmds_bray.csv", "nmds_jaccard.csv", "beta_heatmap.csv",
            "jaccard_heatmap.csv", "pca_scree.csv",
            # extra viz CSVs (generated by dada2_extra_viz.R)
            "asv_lengths.csv",
        )
        tables = [p for p in _dada2_csv_patterns if (job_dir / p).exists()]

    # ── DADA2 fallback: root-level PDFs for r_plots ──────────────────────────
    if not plots and job_dir.exists():
        _dada2_pdf_patterns = (
            # viz_pipeline.R naming (r_plots-style)
            "05_beta_UPGMA.pdf", "12_upgma_jaccard.pdf",
            # DADA2 root naming (dada2_pipeline.R direct output)
            "alpha_diversity.pdf", "observed_asvs.pdf",
            "asv_length_distribution.pdf", "rarefaction_curves.pdf",
            "prevalence_abundance.pdf", "qc_readcount_boxplot.pdf",
            "read_tracking_plot.pdf",
            "beta_pcoa.pdf", "beta_upgma.pdf",
            "beta_heatmap.pdf", "beta_heatmap_jaccard.pdf",
            "beta_nmds_jaccard.pdf",
            "taxonomy_heatmap_phylum.pdf", "taxonomy_heatmap_family.pdf",
            "taxonomy_heatmap_genus.pdf",
        )
        plots = [p for p in _dada2_pdf_patterns if (job_dir / p).exists()]

    return {
        "tables":  tables,
        "plots":   plots,
        "summary": json.loads(summary_file.read_text()) if summary_file.exists() else None,
    }

@app.get("/results/{job_id}/wgs_report")
def wgs_report_html(job_id: str, sample: str = "", genome_map: str = "both"):
    """The ONT-WGS report as a page (rebuilt from the run's JSON each time, so a
    report_builder / wgs_report fix shows up without re-running anything)."""
    from fastapi.responses import HTMLResponse
    out = job_out(job_id)
    if not (out / "wgs_results.json").exists():
        return JSONResponse(status_code=404, content={"error": "Not an ONT-WGS result"})
    try:
        import importlib
        wr = importlib.import_module("wgs_report")
        importlib.reload(wr)
        U2 = importlib.import_module("u2bio")
        order = (jobs.get(job_id) or {}).get("job_name") or ""       # U2BI…: on U2Bio's letterhead, as the PDF is
        return HTMLResponse(U2.brand(wr.build_html(
            out, company="" if U2.is_u2bio(order) else "NextGen Network Corporation Company Limited",
            samples=[sample] if sample else None, genome_map=genome_map), "wgs", order))
    except Exception as e:
        f = out / "wgs_report.html"
        if f.exists():
            return HTMLResponse(f.read_text(encoding="utf-8"))
        return JSONResponse(status_code=500, content={"error": f"report failed: {e}"})


def _sanger_out(job_id: str):
    out = job_out(job_id)
    return out if (out / "sanger_results.json").exists() else None


@app.get("/results/{job_id}/sanger")
def sanger_results(job_id: str):
    """The run's summary for the job page: one row per sample × locus, the trees."""
    out = _sanger_out(job_id)
    if not out:
        return JSONResponse(status_code=404, content={"error": "Not a Sanger result"})
    D = json.loads((out / "sanger_results.json").read_text())
    rows = []
    for r in D["samples"]:
        idn = r.get("identification") or {}
        top = idn.get("top") or {}
        rows.append({"id": r["id"], "sample": r["sample"], "locus": r["locus"], "qc": r.get("qc_status"),
                     "assembly": r.get("assembly_status"), "length": r.get("consensus_length"),
                     "level": idn.get("level", ""), "call": idn.get("call", ""),
                     "identity": top.get("pident"), "coverage": top.get("query_coverage"),
                     "accession": top.get("accession", ""), "tree": r.get("tree", ""),
                     "warnings": r.get("warnings", [])})
    trees = []
    for k, v in (D.get("trees") or {}).items():
        d = re.sub(r"[^A-Za-z0-9.-]+", "_", k).strip("_")
        img = "tree.png" if (out / "Tree" / d / "tree.png").exists() else "tree.svg"
        trees.append({"name": k, "status": v.get("status"), "model": v.get("model", ""),
                      "n_references": v.get("n_references", 0), "dir": d, "img": img})
    return {"samples": rows, "trees": trees, "blast": (D["summary"].get("blast") or {}),
            "warnings": D["summary"].get("warnings", [])}


@app.get("/results/{job_id}/sanger_report")
def sanger_report_html(job_id: str, sample: str = ""):
    """The whole-run report, or one sample's customer report (?sample=<id>), as a page."""
    from fastapi.responses import HTMLResponse
    out = _sanger_out(job_id)
    if not out:
        return JSONResponse(status_code=404, content={"error": "Not a Sanger result"})
    try:
        import importlib
        sr = importlib.reload(importlib.import_module("sanger_report"))
        order = (jobs.get(job_id) or {}).get("job_name") or ""
        co = "" if sr.is_u2bio(order) else "NextGen Network Corporation Company Limited"
        html = (sr.build_sample_html(out, sample, company=co, order_id=order) if sample else
                sr.U2.brand(sr.build_html(out, company=co, order_id=order), "sanger_run", order))
        return HTMLResponse(html)
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"report failed: {e}"})


@app.get("/results/{job_id}/sanger_sample/{sid}.pdf")
def sanger_sample_pdf(job_id: str, sid: str):
    out = _sanger_out(job_id)
    if not out:
        return JSONResponse(status_code=404, content={"error": "Not a Sanger result"})
    try:
        import importlib
        sr = importlib.reload(importlib.import_module("sanger_report"))
        html = sr.build_sample_html(out, sid, company="NextGen Network Corporation Company Limited",
                                    order_id=(jobs.get(job_id) or {}).get("job_name") or "")
        from weasyprint import HTML as _WH
        pdf = out / "reports" / f"MOLECULAR_IDENTIFICATION_REPORT_{re.sub(r'[^A-Za-z0-9_.-]', '_', sid)}.pdf"
        pdf.parent.mkdir(exist_ok=True)
        _WH(string=html, base_url=str(out)).write_pdf(str(pdf))
        return FileResponse(str(pdf), media_type="application/pdf", filename=pdf.name)
    except ImportError:
        return JSONResponse(status_code=501, content={"error": "weasyprint is not installed in the backend environment"})
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"PDF failed: {e}"})


# -- ONT long-PCR (v2.69): summary, report, delivery zip --------------------------
@app.get("/results/{job_id}/longpcr")
def longpcr_results(job_id: str):
    if not _JOB_ID_RE.fullmatch(job_id):
        return JSONResponse(status_code=400, content={"error": "bad job id"})
    out = _job_out(job_id)
    f = out / "longpcr_results.json"
    if not f.exists():
        return JSONResponse(status_code=404, content={"error": "no long-PCR result in this job"})
    d = json.loads(f.read_text())
    dl = out / "Final_Report_All_Sets"
    d["files"] = sorted(str(p.relative_to(dl)) for p in dl.rglob("*") if p.is_file()) if dl.is_dir() else []
    return d


@app.get("/results/{job_id}/longpcr_report")
def longpcr_report(job_id: str):
    if not _JOB_ID_RE.fullmatch(job_id):
        return JSONResponse(status_code=400, content={"error": "bad job id"})
    f = _job_out(job_id) / "longpcr_report.html"
    if not f.exists():
        return JSONResponse(status_code=404, content={"error": "no long-PCR report"})
    import u2bio
    return HTMLResponse(u2bio.for_screen(f.read_text(encoding="utf-8")))


@app.get("/results/{job_id}/longpcr_file")
def longpcr_file(job_id: str, path: str):
    """One file of the delivery folder (Final_Report_All_Sets/<path>)."""
    if not _JOB_ID_RE.fullmatch(job_id):
        return JSONResponse(status_code=400, content={"error": "bad job id"})
    base = (_job_out(job_id) / "Final_Report_All_Sets").resolve()
    p = (base / path).resolve()
    if base not in p.parents or not p.is_file():
        return JSONResponse(status_code=404, content={"error": "file not found"})
    if p.name == "LongPCR_Report.html":
        import u2bio
        u2bio.refresh_file(p)
    return FileResponse(p, filename=p.name)


@app.get("/results/{job_id}/longpcr_package")
def longpcr_package(job_id: str):
    """The customer delivery: Final_Report_All_Sets as one zip (built once, rebuilt when it changed)."""
    if not _JOB_ID_RE.fullmatch(job_id):
        return JSONResponse(status_code=400, content={"error": "bad job id"})
    out = _job_out(job_id)
    src = out / "Final_Report_All_Sets"
    if not src.is_dir():
        return JSONResponse(status_code=404, content={"error": "no delivery folder in this job"})
    import zipfile as _zf
    import u2bio
    u2bio.refresh_file(src / "LongPCR_Report.html")     # a report written before v2.86.3; a changed file rebuilds the zip
    name = re.sub(r"[^A-Za-z0-9_.-]+", "_", (jobs.get(job_id) or {}).get("job_name") or job_id)
    z = out / "packages" / f"{name}_LongPCR_Final_Report.zip"
    newest = max((p.stat().st_mtime for p in src.rglob("*") if p.is_file()), default=0)
    with _ZIP_LOCKS.setdefault(job_id + "~lpcr", threading.Lock()):
        if not z.exists() or z.stat().st_mtime < newest:
            z.parent.mkdir(parents=True, exist_ok=True)
            tmp = z.with_suffix(".part")
            with _zf.ZipFile(tmp, "w", _zf.ZIP_DEFLATED) as zf:
                for p in sorted(src.rglob("*")):
                    if p.is_file():
                        zf.write(p, f"Final_Report_All_Sets/{p.relative_to(src)}",
                                 compress_type=_zf.ZIP_STORED if p.suffix == ".gz" else _zf.ZIP_DEFLATED)
            tmp.replace(z)
    return FileResponse(z, filename=z.name, media_type="application/zip")


# Sanger delivery package: built once in a background thread (a customer PDF per sample takes a
# few seconds each), kept in results/<job>/packages/ and served at once while nothing changed.
_SG_PKG: dict = {}          # job_id -> {"state": building|ready|error, "done", "n", "label", "error"}


def _sg_pkg_paths(job_id: str, out: Path):
    name = re.sub(r"[^A-Za-z0-9_.-]", "_", (jobs.get(job_id) or {}).get("job_name") or job_id)
    return name, out / "packages" / f"{name}.zip"


def _sg_pkg_fresh(out: Path, zpath: Path) -> bool:
    """The cached zip is newer than the results and the report code that made it."""
    if not zpath.exists():
        return False
    # main.py too: a new package layout must not be hidden by a zip cached before the update
    deps = [out / "sanger_results.json", Path(__file__).with_name("sanger_report.py"), Path(__file__)]
    newest = max((d.stat().st_mtime for d in deps if d.exists()), default=0)
    return zpath.stat().st_mtime >= newest


SG_PREFIX = "U2Bio_Sanger_QC_Merge_Results"     # file names of the lab's customer delivery


def _sg_csv(path: Path) -> list:
    import csv as _csv
    if not path.exists():
        return []
    with open(path, newline="", encoding="utf-8") as fh:
        return list(_csv.DictReader(fh))


def _sg_pkg_build(job_id: str, out: Path, st: dict):
    """The lab's customer delivery (Example_result/U2BI-180): <order>/ holding, per sample × locus,
    Alignment-Descriptions.csv, MOLECULAR IDENTIFICATION REPORT.pdf, U2Bio_Sanger_QC_Merge_Results.xlsx,
    U2Bio_Sanger_QC_Merge_Results_consensus.fasta and Tree/ — a folder <order>/<sample>_<locus>/ for every
    sample × locus (one sample too, as U2BI-195 was delivered), plus the whole order's workbook and FASTA in
    <order>/. Beside <order>/: Report/ with the order's summary and full reports and every customer report.
    Tree/ holds every file of the sample's tree (tree.png / .svg, tree_ids.nwk, mafft.log …) and the lab's
    names for the figure and tree (tree_unrooted_ufboot.png / .nwk, or tree_rooted_… with an outgroup)."""
    import importlib
    import zipfile as _zf
    from collections import OrderedDict
    sr = importlib.reload(importlib.import_module("sanger_report"))
    sp = importlib.import_module("sanger_pipeline")
    D = json.loads((out / "sanger_results.json").read_text())
    S = D.get("summary") or {}
    name, zpath = _sg_pkg_paths(job_id, out)
    zpath.parent.mkdir(parents=True, exist_ok=True)
    tmp = zpath.with_suffix(".part")
    work = zpath.parent / "_sg_tmp"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    co = "NextGen Network Corporation Company Limited"
    order = (jobs.get(job_id) or {}).get("job_name") or ""
    try:
        from weasyprint import HTML as _WH
    except ImportError:
        _WH = None
    summ, reads = _sg_csv(out / "sample_summary.csv"), _sg_csv(out / "read_qc.csv")
    hits, refs = _sg_csv(out / "blast_hits.csv"), _sg_csv(out / "tree_references.csv")
    params = [{"Parameter": k, "Value": v} for k, v in (S.get("parameters") or {}).items()]
    params.append({"Parameter": "BLAST", "Value": (S.get("blast") or {}).get("label", (S.get("blast") or {}).get("mode", ""))})
    samples = D["samples"]
    used = {f for r in samples for f in (r.get("F_file"), r.get("R_file")) if f}

    def fname_errors(rs):
        rows = [{"file": f, "problem": "not assigned to a sample (name not in the request form)"}
                for f in (S.get("unassigned_files") or [])] if rs is samples else []
        for r in rs:
            for d, k in (("forward", "F_file"), ("reverse", "R_file")):
                if not r.get(k):
                    rows.append({"file": "", "sample": r["sample"], "target": r["locus"],
                                 "problem": f"no {d} read found for this sample"})
        return rows

    def workbook(dest: Path, rs):
        keys = {(r["sample"], r["locus"]) for r in rs}
        trees_ = {r.get("tree") for r in rs if r.get("tree")}
        sel = (lambda rows: [x for x in rows if (x.get("sample"), x.get("target")) in keys])
        sp.write_xlsx(dest, OrderedDict([
            ("Sample_Summary", sel(summ)), ("Read_QC", sel(reads)), ("BLAST_Hits", sel(hits)),
            ("Tree_References", [x for x in refs if x.get("tree") in trees_]),
            ("Filename_Errors", fname_errors(rs)), ("Parameters", params)]))

    def fasta(rs):
        return "".join(f">{r['id']} {r['locus']} {r.get('assembly_status', '')}\n"
                       + "\n".join(r["consensus"][i:i + 60] for i in range(0, len(r["consensus"]), 60)) + "\n"
                       for r in rs if r.get("consensus"))

    st["n"] = len(samples) + 2
    with _zf.ZipFile(tmp, "w", _zf.ZIP_DEFLATED) as z:
        workbook(work / "all.xlsx", samples)
        z.write(work / "all.xlsx", f"{name}/{SG_PREFIX}.xlsx")
        z.writestr(f"{name}/{SG_PREFIX}_consensus.fasta", fasta(samples))
        # Report/ beside the order folder: the whole order's summary report and every customer
        # report of the order in one place (the same PDFs as in the sample folders)
        st["label"] = "summary report"
        try:
            full = sr.U2.brand(sr.build_html(out, company="" if sr.is_u2bio(order) else co, order_id=order,
                                             detail=False), "sanger_run", order)
            if _WH:
                z.writestr("Report/Sanger_Summary_Report.pdf", _WH(string=full, base_url=str(out)).write_pdf())
            else:
                z.writestr("Report/Sanger_Summary_Report.html", full)
        except Exception as e:
            z.writestr("Report/REPORT_ERROR.txt", str(e))
        st["done"] = 1
        # and the full one (every sample's chromatograms, QC, consensus and BLAST table) — the same
        # report as Report (PDF / Word) on the job page, so it need not be built separately
        st["label"] = "full report"
        try:
            full = sr.U2.brand(sr.build_html(out, company="" if sr.is_u2bio(order) else co, order_id=order,
                                             detail=True), "sanger_run", order)
            if _WH:
                z.writestr("Report/Sanger_Full_Report.pdf", _WH(string=full, base_url=str(out)).write_pdf())
            else:
                z.writestr("Report/Sanger_Full_Report.html", full)
        except Exception as e:
            z.writestr("Report/FULL_REPORT_ERROR.txt", str(e))
        st["done"] = 2
        for i, r in enumerate(samples):
            st["label"] = r["id"]
            base = f"{name}/{r['id']}"
            sd = out / "samples" / r["id"]
            if (sd / "Alignment-Descriptions.csv").exists():
                z.write(sd / "Alignment-Descriptions.csv", f"{base}/Alignment-Descriptions.csv")
            try:
                html = sr.build_sample_html(out, r["id"], company=co, order_id=order)
                if _WH:
                    pdf = _WH(string=html, base_url=str(out)).write_pdf()
                    z.writestr(f"{base}/MOLECULAR IDENTIFICATION REPORT.pdf", pdf)
                    z.writestr(f"Report/{r['id']}_MOLECULAR IDENTIFICATION REPORT.pdf", pdf)
                else:
                    z.writestr(f"{base}/MOLECULAR IDENTIFICATION REPORT.html", html)
                    z.writestr(f"Report/{r['id']}_MOLECULAR IDENTIFICATION REPORT.html", html)
            except Exception as e:
                z.writestr(f"{base}/REPORT_ERROR.txt", str(e))
            wb = work / f"s{i}.xlsx"
            workbook(wb, [r])
            z.write(wb, f"{base}/{SG_PREFIX}.xlsx")
            if r.get("consensus"):
                z.writestr(f"{base}/{SG_PREFIX}_consensus.fasta", fasta([r]))
            t = r.get("tree")
            td = out / "Tree" / re.sub(r"[^A-Za-z0-9.-]+", "_", t or "").strip("_") if t else None
            if td and td.is_dir():
                # every file of the tree (as U2BI-195 was delivered), plus the lab's names for the figure and
                # the tree (Example_result/U2BI-180/Tree): tree_unrooted_ufboot.png / .nwk
                rooted = (td / "tree_rooted_ufboot.nwk").exists()
                also = {"tree.png": f"tree_{'rooted' if rooted else 'unrooted'}_ufboot.png",
                        "tree_midpoint_ufboot.nwk": "tree_unrooted_ufboot.nwk"}
                have = {f.name for f in td.iterdir() if f.is_file()}
                for f in sorted(td.iterdir()):
                    if f.is_file() and not f.name.startswith("round"):
                        z.write(f, f"{base}/Tree/{f.name}")
                        if f.name in also and also[f.name] not in have:
                            z.write(f, f"{base}/Tree/{also[f.name]}")
            st["done"] = i + 3
    shutil.rmtree(work, ignore_errors=True)
    os.replace(tmp, zpath)
    return zpath


def _sg_pkg_view(job_id: str, out: Path) -> dict:
    name, zpath = _sg_pkg_paths(job_id, out)
    st = _SG_PKG.get(job_id) or {}
    if st.get("state") == "building":
        return {"state": "building", "done": st.get("done", 0), "n": st.get("n", 0), "label": st.get("label", "")}
    if _sg_pkg_fresh(out, zpath):
        return {"state": "ready", "file": zpath.name, "size": zpath.stat().st_size}
    if st.get("state") == "error":
        return {"state": "error", "error": st.get("error", "")}
    return {"state": "none"}


@app.get("/results/{job_id}/sanger_package")
def sanger_package_status(job_id: str):
    out = _sanger_out(job_id)
    if not out:
        return JSONResponse(status_code=404, content={"error": "Not a Sanger result"})
    return _sg_pkg_view(job_id, out)


@app.post("/results/{job_id}/sanger_package")
def sanger_package_start(job_id: str):
    """Start building the delivery package (nothing to do when the cached one is current)."""
    out = _sanger_out(job_id)
    if not out:
        return JSONResponse(status_code=404, content={"error": "Not a Sanger result"})
    with _ZIP_LOCKS.setdefault("sg~" + job_id, threading.Lock()):
        v = _sg_pkg_view(job_id, out)
        if v["state"] in ("building", "ready"):
            return v
        st = _SG_PKG[job_id] = {"state": "building", "done": 0, "n": 0, "label": "starting"}

    def _run():
        try:
            import importlib
            importlib.import_module("u2bio").use((jobs.get(job_id) or {}).get("job_name") or "")
            _sg_pkg_build(job_id, out, st)
            st["state"] = "ready"
        except Exception as e:
            st.update(state="error", error=f"{type(e).__name__}: {e}")
    threading.Thread(target=_run, daemon=True).start()
    return _sg_pkg_view(job_id, out)


@app.get("/results/{job_id}/sanger_package.zip")
def sanger_package(job_id: str):
    """Delivery: one folder per sample (customer PDF, consensus, BLAST table, chromatograms, its
    tree) + the run-level workbook, FASTA and full report. Served from the cache; built here
    (slow) only when the page did not build it first."""
    out = _sanger_out(job_id)
    if not out:
        return JSONResponse(status_code=404, content={"error": "Not a Sanger result"})
    name, zpath = _sg_pkg_paths(job_id, out)
    with _ZIP_LOCKS.setdefault("sg~" + job_id, threading.Lock()):
        if (_SG_PKG.get(job_id) or {}).get("state") == "building":
            return JSONResponse(status_code=409, content={"error": "the package is still being built"})
        if not _sg_pkg_fresh(out, zpath):
            _sg_pkg_build(job_id, out, _SG_PKG.setdefault(job_id, {}))
    return FileResponse(str(zpath), media_type="application/zip", filename=zpath.name)


@app.get("/results/{job_id}/wgs_files")
def wgs_files(job_id: str):
    """Deliverable files of an ONT-WGS run, per sample."""
    out = job_out(job_id)
    if not (out / "wgs_results.json").exists():
        return JSONResponse(status_code=404, content={"error": "Not an ONT-WGS result"})
    res = {"root": sorted(f.name for f in out.iterdir() if f.is_file()), "samples": {}}
    sd = out / "samples"
    if sd.exists():
        for d in sorted(sd.iterdir()):
            if d.is_dir():
                res["samples"][d.name] = sorted(
                    str(f.relative_to(out)) for f in d.rglob("*")
                    if f.is_file() and not f.name.startswith("log_"))
    return res


@app.get("/results/{job_id}/wgs_file/{relpath:path}")
def wgs_file(job_id: str, relpath: str):
    out = job_out(job_id).resolve()
    f = (out / relpath).resolve()
    if out not in f.parents or not f.is_file():
        return JSONResponse(status_code=404, content={"error": "File not found"})
    return FileResponse(str(f), filename=f.name)


@app.get("/results/{job_id}/table/{filename}")
def preview_table(job_id: str, filename: str):
    """Serve a single CSV table as text/csv.
    Looks in r_tables/ first, then falls back to job root (DADA2 output).
    """
    if not _re.match(r'^[\w\-]+\.csv$', filename):
        raise HTTPException(status_code=400, detail="Invalid filename")
    job_dir = job_out(job_id)
    # Try r_tables/ first, then root
    for search_dir in (job_dir / "r_tables", job_dir):
        path = search_dir / filename
        if path.exists():
            return Response(content=path.read_text(encoding="utf-8"), media_type="text/csv")
    raise HTTPException(status_code=404, detail="Table not found")

@app.get("/results/{job_id}/plot/{filename}")
def preview_plot_pdf(job_id: str, filename: str):
    """Serve a pre-generated PDF from r_plots/ or job root."""
    if not _re.match(r'^[\w\-\.]+\.pdf$', filename):
        raise HTTPException(status_code=400, detail="Invalid filename")
    job_dir = job_out(job_id)
    # Try r_plots/ first, then root
    for search_dir in (job_dir / "r_plots", job_dir):
        path = search_dir / filename
        if path.exists():
            return FileResponse(str(path), media_type="application/pdf",
                                headers={"Content-Disposition": f'inline; filename="{filename}"'})
    raise HTTPException(status_code=404, detail="Plot not found")

@app.get("/results/{job_id}/settings")
def get_preview_settings(job_id: str):
    """Return saved preview customization settings — legacy endpoint (checks both locations)."""
    # Try new edit_charts/ location first, then legacy root
    for candidate in (
        job_out(job_id) / "edit_charts" / "settings.json",
        job_out(job_id) / "preview_settings.json",
    ):
        if candidate.exists():
            try:
                return json.loads(candidate.read_text(encoding="utf-8"))
            except Exception:
                pass
    return {}

@app.post("/results/{job_id}/settings")
async def save_preview_settings(job_id: str, request: Request):
    """Legacy save — redirects to edit_charts/settings.json."""
    busy = _archive_busy_block(job_id)
    if busy:
        return busy
    body = await request.json()
    ec_dir = job_out(job_id) / "edit_charts"
    ec_dir.mkdir(parents=True, exist_ok=True)
    (ec_dir / "settings.json").write_text(json.dumps(body, ensure_ascii=False, indent=2), encoding="utf-8")
    return {"ok": True}

# ── Re-render the R figures with the chart editor's settings ──────────────────
#
# The chart editor draws in a browser. Those figures are good for working, but
# the report figures are the ones R makes, and that is what a customer gets.
# This re-runs viz_pipeline.R over the SAME result folder with the colours and
# Top-N chosen in the editor, writing PNGs into edit_charts/r_png/ — a separate
# folder, so the originals in r_plots/ are still there to compare against and a
# re-render can never destroy the delivered figures.

R_RENDER: dict = {}          # job_id -> {"state", "started", "log", "n"}
R_RENDER_LOCK = threading.Lock()

def _r_png_dir(job_id: str) -> Path:
    return job_out(job_id) / "edit_charts" / "r_png"

def _r_warnings(text: str) -> list:
    """The lines where viz_pipeline.R says a figure was skipped or failed."""
    out = []
    for ln in (text or "").splitlines():
        t = ln.strip()
        if "[WARN]" in t or t.startswith("✗") or "Skipped" in t:
            out.append(t[:300])
    return out[:60]

def _r_refresh_old(out_dir: Path, marker: str, meta: Path) -> bool:
    """r_tables/ and r_plots/ of a job drawn before v2.86.7 (no pca_clr_scores.csv) are drawn again as the run draws
    them, with no chart settings: their PCoA table was the PCA, their distances by group were "NA", and a render into
    edit_charts/ does not touch them. If R fails, the old ones are put back."""
    rt, rp = out_dir / "r_tables", out_dir / "r_plots"
    if not (rt / "pca_scores.csv").is_file() or (rt / "pca_clr_scores.csv").exists():
        return False
    keep = out_dir / "edit_charts" / "_before_refresh"
    shutil.rmtree(keep, ignore_errors=True)
    for d in (rt, rp):
        if d.is_dir():
            shutil.copytree(d, keep / d.name)
    cmd = [shutil.which("Rscript") or "Rscript", str(R_SCRIPTS_DIR / "viz_pipeline.R"),
           "--output_dir", str(out_dir), "--marker", marker]
    if meta.exists():
        cmd += ["--metadata", str(meta)]
    try:
        # not the console's grouping: R leaves out samples without a value in it, and these are every sample's tables
        sm = json.loads((out_dir / "run_params.json").read_text(encoding="utf-8"))
        kind = str(json.loads((out_dir / "summary.json").read_text(encoding="utf-8")).get("pipeline") or "")
        if ("emu" in kind.lower() or "vsearch" in kind.lower()) and int(sm.get("topN") or 0) > 0:
            cmd += ["--topN", str(int(sm["topN"]))]
    except (OSError, ValueError, TypeError, AttributeError):
        pass
    (rt / "pca_scores.csv").unlink()            # so that a PCoA R could not draw does not leave the PCA in its place
    try:
        ok = subprocess.run(cmd, capture_output=True, text=True, timeout=1800).returncode == 0 \
            and (rt / "pca_clr_scores.csv").exists() and (rt / "pca_scores.csv").exists()
    except (OSError, subprocess.SubprocessError):
        ok = False
    if not ok:
        for d in (rt, rp):
            if (keep / d.name).is_dir():
                shutil.rmtree(d, ignore_errors=True)
                shutil.copytree(keep / d.name, d)
    shutil.rmtree(keep, ignore_errors=True)
    return ok

def _run_r_render(job_id: str, group_col: str) -> None:
    out_dir = job_out(job_id)
    png_dir = _r_png_dir(job_id)
    try:
        if png_dir.exists():
            shutil.rmtree(png_dir)
        png_dir.mkdir(parents=True, exist_ok=True)
        script = R_SCRIPTS_DIR / "viz_pipeline.R"
        if not script.exists():
            raise FileNotFoundError("viz_pipeline.R not found")
        params_file = out_dir / "run_params.json"
        marker = "16S"
        try:
            marker = json.loads(params_file.read_text(encoding="utf-8")).get("marker") or "16S"
        except Exception:
            pass
        cmd = [
            shutil.which("Rscript") or "Rscript", str(script),
            "--output_dir", str(out_dir),
            "--plots_dir",  str(png_dir),
            "--device",     "png",
            "--dpi",        "200",
            "--marker",     marker,
        ]
        settings = out_dir / "edit_charts" / "settings.json"
        if settings.exists():
            cmd += ["--settings", str(settings)]
        meta = out_dir / "metadata.csv"
        if meta.exists():
            cmd += ["--metadata", str(meta)]
        if group_col:
            cmd += ["--group_col", group_col]

        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        n = len(list(png_dir.glob("*.png")))
        refreshed = _r_refresh_old(out_dir, marker, meta)
        # The whole log goes to disk. A render that "worked" can still have
        # skipped figures (a [WARN] line per figure), and those lines were only
        # ever in memory, so nobody could see which figure was missing or why.
        full = (proc.stdout or "") + ("\n--- stderr ---\n" + proc.stderr if proc.stderr else "")
        try:
            (out_dir / "edit_charts" / "r_render.log").write_text(full, encoding="utf-8")
        except Exception as e:
            print(f"[render_r] could not write r_render.log: {e}")
        with R_RENDER_LOCK:
            R_RENDER[job_id] = {
                "state": "done" if n else "failed",
                "n": n,
                "refreshed": refreshed,
                "warnings": _r_warnings(full),
                # The tail is what a failure actually looks like; without it the
                # only thing the user could be told is "it did not work".
                "log": (proc.stdout or "")[-4000:] + (("\n--- stderr ---\n" + proc.stderr[-2000:])
                                                     if proc.returncode != 0 and proc.stderr else ""),
                "returncode": proc.returncode,
            }
    except Exception as e:
        with R_RENDER_LOCK:
            R_RENDER[job_id] = {"state": "failed", "n": 0, "log": str(e), "returncode": -1}

@app.post("/results/{job_id}/render_r")
async def start_r_render(job_id: str, request: Request):
    if not (job_out(job_id)).is_dir():
        raise HTTPException(status_code=404, detail="No such job")
    busy = _archive_busy_block(job_id)
    if busy:
        return busy
    body = {}
    try:
        body = await request.json()
    except Exception:
        pass
    group_col = str(body.get("group_col") or "").strip()
    with R_RENDER_LOCK:
        cur = R_RENDER.get(job_id)
        if cur and cur.get("state") == "running":
            return {"state": "running", "already": True}
        R_RENDER[job_id] = {"state": "running", "n": 0, "log": "", "returncode": None}
    threading.Thread(target=_run_r_render, args=(job_id, group_col), daemon=True).start()
    return {"state": "running"}

@app.get("/results/{job_id}/render_r")
def r_render_status(job_id: str):
    with R_RENDER_LOCK:
        st = dict(R_RENDER.get(job_id) or {})
    png_dir = _r_png_dir(job_id)
    files = sorted(f.name for f in png_dir.glob("*.png")) if png_dir.is_dir() else []
    if not st:
        # Nothing running, but a previous render may still be on disk.
        st = {"state": "done" if files else "idle", "n": len(files), "log": ""}
        lf = job_out(job_id) / "edit_charts" / "r_render.log"
        if lf.is_file():
            try:
                st["warnings"] = _r_warnings(lf.read_text(encoding="utf-8", errors="replace"))
            except Exception:
                pass
    st["files"] = files
    return st

@app.get("/results/{job_id}/render_r/{filename}")
def r_render_file(job_id: str, filename: str):
    if not _re.match(r'^[\w\-. ]+\.png$', filename):
        raise HTTPException(status_code=400, detail="Invalid filename")
    path = _r_png_dir(job_id) / filename
    if not path.exists():
        raise HTTPException(status_code=404, detail="Not found")
    return FileResponse(str(path), media_type="image/png")

# ── Chart presets ─────────────────────────────────────────────────────────────
#
# A job's edit_charts/settings.json belongs to that job. A preset is the same
# shape of settings stored OUTSIDE any job, so a look worked out once — palette,
# fonts, how many taxa, group means on or off — can be applied to every job that
# goes out to the same customer. Without it the only way to make two deliveries
# match is to redo the styling by hand and hope.
#
# One flat file, because that is the whole data model: a name to a settings
# object. It is written atomically (temp file then replace) so an interrupted
# save cannot leave a half-written JSON file that loses every preset at once.

PRESETS_PATH = BASE_DIR / "chart_presets.json"

def _read_presets() -> dict:
    if not PRESETS_PATH.exists():
        return {}
    try:
        data = json.loads(PRESETS_PATH.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except Exception as e:
        # Say it out loud. Returning {} quietly would look exactly like "no
        # presets saved yet", and the next save would then overwrite the file
        # that could not be parsed, losing every preset in it.
        print(f"[presets] chart_presets.json is unreadable: {e}")
        return {}

def _write_presets(data: dict) -> None:
    tmp = PRESETS_PATH.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    tmp.replace(PRESETS_PATH)

@app.get("/chart_presets")
def list_chart_presets():
    """Every saved preset, newest-named first is NOT assumed — order is the
    file's own, so the list does not reshuffle between visits."""
    return {"presets": _read_presets()}

@app.post("/chart_presets")
async def save_chart_preset(request: Request):
    body = await request.json()
    name = str(body.get("name", "")).strip()
    if not name:
        raise HTTPException(status_code=400, detail="A preset needs a name")
    if len(name) > 80:
        raise HTTPException(status_code=400, detail="Preset names are limited to 80 characters")
    settings = body.get("settings")
    if not isinstance(settings, dict):
        raise HTTPException(status_code=400, detail="settings must be an object")
    data = _read_presets()
    data[name] = settings
    _write_presets(data)
    return {"ok": True, "name": name, "count": len(data)}

@app.delete("/chart_presets/{name}")
def delete_chart_preset(name: str):
    data = _read_presets()
    if name not in data:
        raise HTTPException(status_code=404, detail="No preset by that name")
    del data[name]
    _write_presets(data)
    return {"ok": True, "count": len(data)}

# ── Edit Charts folder endpoints ──────────────────────────────────────────────

@app.get("/results/{job_id}/edit_charts/settings")
def get_edit_charts_settings(job_id: str):
    """Return saved Edit Charts settings from edit_charts/settings.json."""
    path = job_out(job_id) / "edit_charts" / "settings.json"
    if not path.exists():
        # Fall back to legacy location
        legacy = job_out(job_id) / "preview_settings.json"
        if legacy.exists():
            try:
                return json.loads(legacy.read_text(encoding="utf-8"))
            except Exception:
                pass
        return {}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return {}

@app.post("/results/{job_id}/edit_charts/settings")
async def save_edit_charts_settings(job_id: str, request: Request):
    """Save Edit Charts customization to edit_charts/settings.json (included in ZIP export)."""
    busy = _archive_busy_block(job_id)
    if busy:
        return busy
    body = await request.json()
    ec_dir = job_out(job_id) / "edit_charts"
    ec_dir.mkdir(parents=True, exist_ok=True)
    (ec_dir / "settings.json").write_text(json.dumps(body, ensure_ascii=False, indent=2), encoding="utf-8")
    return {"ok": True}

@app.post("/results/{job_id}/edit_charts/png")
async def save_edit_charts_png(job_id: str, request: Request):
    """Save a chart PNG to edit_charts/{tab_id}.png (included in ZIP export)."""
    import base64 as _b64
    body = await request.json()
    tab_id = _re.sub(r'[^\w\-]', '_', body.get("tab_id", "chart"))
    b64    = body.get("b64", "")
    if not b64:
        raise HTTPException(status_code=400, detail="Missing b64 image data")
    ec_dir = job_out(job_id) / "edit_charts"
    ec_dir.mkdir(parents=True, exist_ok=True)
    png_bytes = _b64.b64decode(b64)
    (ec_dir / f"{tab_id}.png").write_bytes(png_bytes)
    return {"ok": True, "path": f"edit_charts/{tab_id}.png"}

# ── Metadata endpoints ────────────────────────────────────────────────────────

@app.get("/results/{job_id}/metadata")
def get_metadata(job_id: str):
    """Return metadata.csv for a job as JSON array of {SampleID, Group, ...}."""
    path = job_out(job_id) / "metadata.csv"
    if not path.exists():
        return {"rows": [], "columns": []}
    try:
        import csv as _csv
        with open(path, newline="", encoding="utf-8") as f:
            reader = _csv.DictReader(f)
            rows   = list(reader)
            cols   = reader.fieldnames or []
        return {"rows": rows, "columns": list(cols)}
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

@app.post("/results/{job_id}/metadata")
async def save_metadata(job_id: str, request: Request):
    """Save metadata.csv (CSV text) to the job results directory."""
    busy = _archive_busy_block(job_id)
    if busy:
        return busy
    job_dir = job_out(job_id)
    if not job_dir.exists():
        raise HTTPException(status_code=404, detail="Job not found")
    body = await request.body()
    # Accept both JSON {"csv": "..."} and raw CSV text
    try:
        parsed = json.loads(body)
        csv_text = parsed.get("csv", "")
    except Exception:
        csv_text = body.decode("utf-8", errors="replace")
    if not csv_text.strip():
        raise HTTPException(status_code=400, detail="Empty metadata")
    (job_dir / "metadata.csv").write_text(csv_text, encoding="utf-8")
    return {"ok": True, "path": "metadata.csv"}

@app.post("/results/{job_id}/metadata/upload")
async def upload_metadata(job_id: str, file: UploadFile = File(...)):
    """Metadata prepared outside the app (CSV / TSV / Excel) becomes the job's metadata.csv. The
    sample column is found by its values and matched to the job's names ignoring case and
    punctuation; the old file is kept as metadata.csv.bak-<time>. Answers what matched."""
    import metadata_upload as MU
    job_dir = job_out(job_id)
    if not job_dir.is_dir():
        raise HTTPException(status_code=404, detail="Job not found")
    raw = await file.read()
    if len(raw) > MU.MAX_BYTES:
        return JSONResponse(status_code=400, content={"error": "File larger than 5 MB."})
    try:
        rows = MU.read_table(raw, file.filename or "")
    except Exception as ex:
        return JSONResponse(status_code=400, content={"error": f"Could not read the file: {ex}"})
    samples = MU.job_samples(job_dir)
    if not samples:
        return JSONResponse(status_code=400, content={"error": "This job has no sample table (asv_table.csv)."})
    res = MU.check(rows, samples)
    if res.get("error"):
        return JSONResponse(status_code=400, content={"error": res["error"]})
    old = job_dir / "metadata.csv"
    if old.exists():
        old.replace(job_dir / f"metadata.csv.bak-{time.strftime('%Y%m%d-%H%M%S')}")
    old.write_text(res.pop("csv"), encoding="utf-8")
    return res

@app.post("/results/{job_id}/metadata/json")
async def save_metadata_json(job_id: str, request: Request):
    """Save metadata from JSON array [{SampleID, Group, ...}] → metadata.csv."""
    import csv as _csv, io as _io
    job_dir = job_out(job_id)
    if not job_dir.exists():
        raise HTTPException(status_code=404, detail="Job not found")
    body = await request.json()
    rows = body.get("rows", [])
    if not rows:
        raise HTTPException(status_code=400, detail="No rows provided")
    cols = list(rows[0].keys())
    buf  = _io.StringIO()
    w    = _csv.DictWriter(buf, fieldnames=cols)
    w.writeheader()
    w.writerows(rows)
    (job_dir / "metadata.csv").write_text(buf.getvalue(), encoding="utf-8")
    return {"ok": True, "rows": len(rows)}

@app.post("/results/{job_id}/rerun-viz")
def rerun_visualization(job_id: str):
    """Re-run viz_pipeline.R on an existing job's data to generate r_tables/ and r_plots/."""
    busy = _archive_busy_block(job_id)
    if busy:
        return busy
    import subprocess as _sp
    job_dir = job_out(job_id)
    if not job_dir.exists():
        raise HTTPException(status_code=404, detail="Job not found")

    # Read job summary to get marker
    summary_file = job_dir / "summary.json"
    marker = "16S"
    if summary_file.exists():
        try:
            marker = json.loads(summary_file.read_text()).get("marker", "16S")
        except Exception:
            pass

    rscript = shutil.which("Rscript") or "Rscript"
    viz_script = _BACKEND_DIR / "r_scripts" / "viz_pipeline.R"
    cmd = [rscript, str(viz_script),
           "--output_dir", str(job_dir),
           "--marker", marker,
           "--threads", "4"]

    try:
        result = _sp.run(cmd, capture_output=True, text=True, timeout=300)
    except _sp.TimeoutExpired:
        raise HTTPException(status_code=504, detail="Visualization timed out (>5 min)")
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

    # ── Also run dada2_extra_viz.R directly for any job with asv_table.csv ──
    # This generates rarefaction.csv, pca_scores.csv, etc. for DADA2 16S jobs
    # even if viz_pipeline.R exited early (no QIIME2 artifacts present).
    extra_viz_script = _BACKEND_DIR / "r_scripts" / "run_extra_viz.R"
    asv_table        = job_dir / "asv_table.csv"
    if extra_viz_script.exists() and asv_table.exists():
        try:
            _sp.run(
                [rscript, str(extra_viz_script), str(job_dir)],
                capture_output=True, text=True, timeout=180
            )
        except Exception:
            pass  # non-fatal — extra viz is best-effort

    # ── Run advanced visualizations (clustering heatmap, Venn, phylo tree) ──
    adv_viz_script = _BACKEND_DIR / "r_scripts" / "run_advanced_viz.R"
    if adv_viz_script.exists():
        try:
            _sp.run(
                [rscript, str(adv_viz_script), str(job_dir)],
                capture_output=True, text=True, timeout=300
            )
        except Exception:
            pass  # non-fatal

    return {"ok": True, "stdout": result.stdout[-3000:], "stderr": result.stderr[-2000:]}

@app.post("/results/{job_id}/preview-charts")
async def save_preview_charts(job_id: str, request: Request):
    """Receive rendered PNG charts from frontend and save into job directory."""
    import base64 as _b64
    busy = _archive_busy_block(job_id)
    if busy:
        return busy
    job_dir = job_out(job_id)
    if not job_dir.exists():
        raise HTTPException(status_code=404, detail="Results not found")
    charts_dir = job_dir / "preview_charts"
    charts_dir.mkdir(exist_ok=True)
    body = await request.json()
    saved = 0
    for chart in body.get("charts", []):
        name = chart.get("name", "")
        b64  = chart.get("b64", "")
        if not name or not b64:
            continue
        # Sanitise filename — allow only safe characters
        safe_name = _re.sub(r'[^\w\-\.]', '_', name)
        (charts_dir / safe_name).write_bytes(_b64.b64decode(b64))
        saved += 1
    return {"saved": saved}


@app.get("/results/{job_id}/log")
def results_log(job_id: str, tail: int = 2000):
    """Serve pipeline.log from the job folder.

    /progress/{job_id} returns the log from the in-memory job dict, which is
    capped at 500 lines and does not survive a backend restart. A finished job
    whose process has long exited therefore shows an EMPTY log — which reads as
    "this run produced no output" rather than "the copy I was holding is gone",
    on exactly the run someone is most likely to be looking back at.

    The full log is on disk the whole time. Serve it.
    """
    log_file = job_out(job_id) / "pipeline.log"
    if not log_file.exists():
        return JSONResponse(status_code=404, content={
            "error": "No pipeline.log for this job",
            "expected": str(log_file),
        })
    try:
        lines = log_file.read_text(encoding="utf-8", errors="replace").splitlines()
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f"Could not read the log: {e}"})
    total = len(lines)
    if tail and tail > 0 and total > tail:
        lines = lines[-tail:]
    return {"job_id": job_id, "lines": lines, "total_lines": total,
            "truncated": total > len(lines)}

@app.get("/results/{job_id}/download")
def download_results(job_id: str):
    """Zip entire results directory and serve — all files included.
    Pre-compressed formats (gz, pdf, png …) use ZIP_STORED to avoid
    slow recompression; text files use ZIP_DEFLATED.
    """
    import zipfile, io as _io
    job_dir = job_out(job_id)
    if not job_dir.exists():
        raise HTTPException(status_code=404, detail="Results not found")

    # Store (no re-compression) for already-compressed formats
    store_exts = {
        ".gz", ".bz2", ".zip", ".qza", ".qzv", ".biom",
        ".fastq", ".fq", ".pdf", ".png", ".jpg", ".jpeg",
        ".bam", ".cram",
    }
    # Skip only true temp/lock files
    skip_exts = {".tmp", ".lock", ".part"}

    buf = _io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        for f in sorted(job_dir.rglob("*")):
            if not f.is_file():
                continue
            rel = f.relative_to(job_dir)
            ext = f.suffix.lower()
            if ext in skip_exts:
                continue
            compress = zipfile.ZIP_STORED if ext in store_exts else zipfile.ZIP_DEFLATED
            zf.write(f, rel, compress_type=compress)

    buf.seek(0)
    safe_id = _re.sub(r'[^\w\-]', '_', job_id)
    return Response(
        content=buf.read(),
        media_type="application/zip",
        headers={"Content-Disposition": f'attachment; filename="{safe_id}_results.zip"'},
    )

# -- 14b. App version ---------------------------------------------------------
@app.get("/version")
def app_version():
    """Read version.json so a front end can show the running version.

    Registered here, above the SPA catch-all, for the reason set out below:
    anything declared after that route is unreachable.
    """
    vf = BASE_DIR.parent / "version.json"
    try:
        data = json.loads(vf.read_text())
        return {
            "version":      data.get("version", ""),
            "release_date": data.get("release_date", ""),
            # CPUs this backend sees (WSL: the processors Windows gives it): the forms' default CPU threads
            "cpus":         os.cpu_count() or 0,
            # RAM, for the Kraken 2 index picker: an index bigger than this machine has must be said so
            # before the run, not an hour in
            "ram_total_mb": (round(psutil.virtual_memory().total / 1024**2) if HAS_PSUTIL else 0),
        }
    except Exception as e:
        return JSONResponse(status_code=503, content={"error": f"version.json unreadable: {e}"})

# -- 15. Serve frontend static files (SPA) ------------------------------------
# Looks for dist/ next to the backend/ directory (i.e. ~/r16s-app/frontend/dist)
from fastapi.staticfiles import StaticFiles

_FRONTEND_DIRS = [
    BASE_DIR.parent / "frontend" / "dist",   # Vite build output
    BASE_DIR.parent / "frontend" / "build",  # CRA build output (legacy)
]
_FRONTEND_DIR = next((d for d in _FRONTEND_DIRS if d.is_dir()), None)

# ── Beta front end, served at /beta ──────────────────────────────────────────
# A second, separate UI against the same backend, the same job store and the
# same licence. It exists so UI work can continue while the production console
# at / keeps running customer jobs: nothing below touches the production routes,
# and frontend-beta/ has no build step, so a mistake in it cannot break the
# Vite bundle or stop a deploy.
#
# ORDER MATTERS. Starlette matches routes in registration order and the SPA
# catch-all below claims "/{full_path:path}", i.e. every path there is. Mount
# /beta after it and /beta silently returns the production index.html instead —
# which looks like the beta UI simply not updating.
_BETA_DIR   = BASE_DIR.parent / "frontend-beta"
_BETA_INDEX = _BETA_DIR / "index.html"

if _BETA_INDEX.exists():
    # TWO explicit routes, then the mount. The explicit ones are not belt and
    # braces, they are the fix.
    #
    # Starlette compiles Mount("/beta") to the regex ^/beta/(?P<path>.*)$ — note
    # the mandatory slash. A request for a bare "/beta" therefore does NOT match
    # the mount. Normally Starlette would then redirect to "/beta/", but that
    # only happens when NOTHING matched, and the SPA catch-all below matches
    # every path there is. So "/beta" was answered with the PRODUCTION console,
    # served from a /beta URL, which presents as "the beta build never updates"
    # — the app quietly serving something else instead of saying it could not
    # serve what was asked for.
    #
    # "/beta/" is spelled out too because StaticFiles(html=True) has to resolve
    # an empty remaining path to index.html, and how it does that has moved
    # between Starlette versions. Naming the file is one line and cannot drift.
    @app.get("/beta",  include_in_schema=False)
    @app.get("/beta/", include_in_schema=False)
    def serve_beta_index():
        return FileResponse(str(_BETA_INDEX))

    # Still mounted, for any file the beta console gains later.
    app.mount("/beta", StaticFiles(directory=_BETA_DIR, html=True), name="beta")
    print(f"[beta] Beta console mounted at /beta  ({_BETA_DIR})")
else:
    print(f"[beta] No beta console at {_BETA_INDEX} — /beta will answer 404")

if _FRONTEND_DIR:
    # Mount static assets (JS/CSS chunks) — must come before the catch-all
    app.mount("/assets", StaticFiles(directory=_FRONTEND_DIR / "assets"), name="assets")

    @app.get("/{full_path:path}", include_in_schema=False)
    def serve_spa(full_path: str):
        """Return index.html for any unknown path so React Router works."""
        # ...but never for a /beta URL. Answering those with the production
        # console is what hid a missing beta mount for an entire deploy cycle:
        # the page loaded, it just was not the page that was asked for. If the
        # beta front end is not installed, say that instead of substituting a
        # different application for it.
        if full_path == "beta" or full_path.startswith("beta/"):
            return JSONResponse(status_code=404, content={
                "error":    "The beta console is not installed on this machine.",
                "expected": str(_BETA_INDEX),
                "hint":     "Run deploy_dev.sh on this machine, or update.sh to pull it.",
            })
        index = _FRONTEND_DIR / "index.html"
        if index.exists():
            return FileResponse(str(index))
        return JSONResponse(status_code=404, content={"error": "Frontend not built"})

# -- 15. License endpoints ----------------------------------------------------
class ActivateLicenseRequest(BaseModel):
    license_key: str

try:
    from license import check_license, activate_license, deactivate_license

    @app.get("/license/status")
    def license_status():
        return _drop_removed(check_license())

    @app.post("/license/activate")
    def license_activate(req: ActivateLicenseRequest):
        return _drop_removed(activate_license(req.license_key))

    @app.delete("/license/deactivate")
    def license_deactivate():
        return deactivate_license()

    @app.post("/license/deactivate")
    def license_deactivate_post():
        return deactivate_license()

    from license import get_machine_id as _get_mid
    @app.get("/license/machine-id")
    def license_machine_id():
        return {"machine_id": _get_mid()}

except Exception as _lic_err:
    print(f"[license] Could not load license module: {_lic_err}")
    import traceback; traceback.print_exc()
