"""Detect from the reads themselves whether barcodes/adapters were trimmed.

Untrimmed Nanopore reads still start with the ligated adapter, the constant
native-barcode flank and the barcode, all within the first ~150 bp of almost
every read; after Dorado or MinKNOW trimming they are gone. The constant flank
covers every native barcode (NB01-NB96); the 96 barcode sequences are a second
check. File headers cannot settle this: a BAM
records only the last Dorado command, and MinKNOW FASTQ headers record no
trimming at all. The same read-level test therefore serves FASTQ and BAM input.

Detection decides only when the evidence is clear; otherwise it returns no
status and the caller asks the user (GUI) or requires --trim-status (CLI).
"""
from __future__ import annotations

from contextlib import closing
from dataclasses import dataclass
import gzip
import re
import subprocess
import zlib
import time
from telotale.infrastructure.external_tools.probes import probe_executor
from telotale.infrastructure.system.cancellation import WorkflowCancelled
from pathlib import Path

# Constant sequence before every native barcode: the end of the ligation
# adapter followed by the native-barcode flank (identical for NB01-NB96), and
# the short flank after it. Read from untrimmed reads of four runs (barcodes
# 01, 06, 17) and absent after Dorado trimming.
NATIVE_LEFT_FLANK = "TCAGTTACGTATTGCTTGCTCCGTGCATCTCCAAGGTTAA"
NATIVE_RIGHT_FLANK = "CAGCACCT"  # 8 bp: too short to search on its own; kept for reference

# Native barcodes NB01-NB96 (SQK-NBD114-24/-96 and earlier native kits), in
# order. Taken from Dorado 1.4.0's kit tables and confirmed by Dorado demux
# (SQK-NBD114-96) assigning each to its number; NB01-24 also match the BC tags
# Dorado writes to BAM @RG headers. Used alongside the flanks.
NATIVE_BARCODES = (
    "CACAAAGACACCGACAACTTTCTT", "ACAGACGACTACAAACGGAATCGA", "CCTGGTAACTGGGACACAAGACTC",
    "TAGGGAAACACGATAGAATCCGAA", "AAGGTTACACAAACCCTGGACAAG", "GACTACTTTCTGCCTTTGCGAGAA",
    "AAGGATTCATTCCCACGGTAACAC", "ACGTAACTTGGTTTGTTCCCTGAA", "AACCAAGACTCGCTGTGCCTAGTT",
    "GAGAGGACAAAGGTTTCAACGCTT", "TCCATTCCCTCCGATAGATGAAAC", "TCCGATTCTGCTTCTTTCTACCTG",
    "AGAACGACTTCCATACTCGTGTGA", "AACGAGTCTCTTGGGACCCATAGA", "AGGTCTACCTCGCTAACACCACTG",
    "CGTCAACTGACAGTGGTTCGTACT", "ACCCTCCAGGAAAGTACCTCTGAT", "CCAAACCCAACAACCTAGATAGGC",
    "GTTCCTCGTGCAGTGTCAAGAGAT", "TTGCGTCCTGTTACGAGAACTCAT", "GAGCCTCTCATTGTCCGTTCTCTA",
    "ACCACTGCCATGTATCAAAGTACG", "CTTACTACCCAGTGAACCTCCTCG", "GCATAGTTCTGCATGATGGGTTAG",
    "GTAAGTTGGGTATGCAACGCAATG", "CATACAGCGACTACGCATTCTCAT", "CGACGGTTAGATTCACCTCTTACA",
    "TGAAACCTAAGAAGGCACCGTATC", "CTAGACACCTTGGGTTGACAGACC", "TCAGTGAGGATCTACTTCGACCCA",
    "TGCGTACAGCAATCAGTTACATTG", "CCAGTAGAAGTCCGACAACGTCAT", "CAGACTTGGTACGGTTGGGTAACT",
    "GGACGAAGAACTCAAGTCAAAGGC", "CTACTTACGAAGCTGAGGGACTGC", "ATGTCCCAGTTAGAGGAGGAAACA",
    "GCTTGCGATTGATGCTTAGTATCA", "ACCACAGGAGGACGATACAGAGAA", "CCACAGTGTCAACTAGAGCCTCTC",
    "TAGTTTGGATGACCAAGGATAGCC", "GGAGTTCGTCCAGAGAAGTACACG", "CTACGTGTAAGGCATACCTGCCAG",
    "CTTTCGTTGTTGACTCGACGGTAG", "AGTAGAAAGGGTTCCTTCCCACTC", "GATCCAACAGAGATGCCTTCAGTG",
    "GCTGTGTTCCACTTCATTCTCCTG", "GTGCAACTTTCCCACAGGTAGTTC", "CATCTGGAACGTGGTACACCTGTA",
    "ACTGGTGCAGCTTTGAACATCTAG", "ATGGACTTTGGTAACTTCCTGCGT", "GTTGAATGAGCCTACTGGGTCCTC",
    "TGAGAGACAAGATTGTTCGTGGAC", "AGATTCAGACCGTCTCATGCAAAG", "CAAGAGCTTTGACTAAGGAGCATG",
    "TGGAAGATGAGACCCTGATCTACG", "TCACTACTCAACAGGTGGCATGAA", "GCTAGGTCAATCTCCTTCGGAAGT",
    "CAGGTTACTCCTCCGTGAGTCTGA", "TCAATCAAGAAGGGAAAGCAAGGT", "CATGTTCAACCAAGGCTTCTATGG",
    "AGAGGGTACTATGTGCCTCAGCAC", "CACCCACACTTACTTCAGGACGTA", "TTCTGAAGTTCCTGGGTCTTGAAC",
    "GACAGACACCGTTCATCGACTTTC", "TTCTCAGTCTTCCTCCAGACAAGG", "CCGATCCTTGTGGCTTCTAACTTC",
    "GTTTGTCATACTCGTGTGCTCACC", "GAATCTAAGCAAACACGAAGGTGG", "TACAGTCCGAGCCTCATGTGATCT",
    "ACCGAGATCCTACGAATGGAGTGT", "CCTGGGAGCATCAGGTAGTAACAG", "TAGCTGACTGTCTTCCATACCGAC",
    "AAGAAACAGGATGACAGAACCCTC", "TACAAGCATCCCAACACTTCCACT", "GACCATTGTGATGAACCCTGTTGT",
    "ATGCTTGTTACATCAACCCTGGAC", "CGACCTGTTTCTCAGGGATACAAC", "AACAACCGAACCTTTGAATCAGAA",
    "TCTCGGAGATAGTTCTCACTGCTG", "CGGATGAACATAGGATAGCGATTC", "CCTCATCTTGTGAAGTTGTTTCGG",
    "ACGGTATGTCGAGTTCCAGGACTA", "TGGCTTGATCTAGGTAAGGTCGAA", "GTAGTGGACCTAGAACCTGTGCCA",
    "AACGGAGGAGTTAGTTGGATGATC", "AGGTGATCCCAACAAGCGTAAGTA", "TACATGCTCCTGTTGTTAGGGAGG",
    "TCTTCTACTACCGATCCGAAGCAG", "ACAGCATCAATGTTTGGCTAGTTG", "GATGTAGAGGGTACGGTTTGAGGC",
    "GGCTCCATAGGAACTCACGCTACT", "TTGTGAGTGGAAAGATACAGGACC", "AGTTTCCATCACTTCAGACTTGGG",
    "GATTGTCCTCAAACTGCCACCTAC", "CCTGTCTGGAAGAAGAATGGACTT", "CTGAACGGTCATAGAGTCCACCAT",
)

END_WINDOW = 150          # bp searched at each read end
MIN_READ_LENGTH = 500     # shorter reads say little about either end
UNTRIMMED_FRACTION = 0.70
TRIMMED_FRACTION = 0.10
TARGET_TELOMERIC = 200    # stop sampling once this many telomeric reads are seen
MIN_TELOMERIC = 30        # enough telomeric reads to decide on them alone
MIN_READS = 200           # otherwise decide on all sampled reads
MAX_READS = 20000

_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def _reverse_complement(sequence):
    return sequence.translate(_COMPLEMENT)[::-1]


@dataclass
class TrimDetection:
    status: str | None      # "trimmed", "untrimmed" or None when unclear
    fraction: float | None  # reads with a barcode at an end, on the basis below
    reads: int
    telomeric: int
    basis: str              # "telomeric reads", "all reads" or "none"

    @property
    def message(self):
        if self.basis == "none":
            return f"Trimming could not be detected: only {self.reads} usable reads were sampled."
        share = f"adapter/barcode at a read end in {self.fraction:.0%} of {self.basis}"
        counts = f"{self.reads} reads sampled, {self.telomeric} telomeric"
        if self.status is None:
            return f"Trimming state unclear ({share}; {counts})."
        return f"Detected {self.status} reads ({share}; {counts})."


def _seeds(barcodes):
    """Exact 12-mer halves of each barcode on both strands tolerate read errors cheaply."""
    seeds = set()
    for barcode in barcodes:
        for sequence in (barcode, _reverse_complement(barcode)):
            half = len(sequence) // 2
            seeds.update((sequence[:half], sequence[half:]))
    return seeds


def _flank_seeds(flank=NATIVE_LEFT_FLANK, size=12, step=4):
    """Overlapping 12-mers along the constant flank, on both strands."""
    seeds = set()
    for sequence in (flank, _reverse_complement(flank)):
        seeds.update(sequence[i:i + size] for i in range(0, len(sequence) - size + 1, step))
    return seeds


def _bam_header_barcodes(path, executor=None, check_cancelled=None):
    with probe_executor(executor, check_cancelled=check_cancelled) as runner:
        try:
            result = runner.run_process(['samtools', 'view', '-H', str(path)],
                                        capture_output=True, text=True, check=True, timeout=30)
        except subprocess.CalledProcessError as error:
            # Keep the CLI's existing OSError fallback for unavailable inspection.
            raise OSError(f'samtools could not read BAM header {path}: {error.stderr}') from error
        # Headers may exceed the bounded diagnostic capture; stream their full log.
        with result.stdout_log_path.open(encoding=result.output_encoding) as header:
            barcodes = set()
            for line in header:
                runner.check_cancelled()
                barcodes.update(re.findall(r"^@RG\t.*\tBC:([ACGTN]+)", line))
            return barcodes


def _input_files(path, check_cancelled=None):
    from telotale.storage.inputs import input_files
    path = Path(path)
    if path.is_file():
        return [path]
    patterns = ("*.bam", "*.fastq", "*.fq", "*.fastq.gz", "*.fq.gz")
    # Unclassified reads may lack a recognisable barcode whatever the trimming state.
    # Hidden files include macOS "._" AppleDouble companions, which are not reads.
    files = [f for f in input_files(path, patterns, check_cancelled=check_cancelled)
             if not f.name.startswith(".")
             and not any(part.lower() == "unclassified" for part in f.parts)]
    return sorted(files, key=lambda f: str(f))


def _bam_sequences(path, executor=None, check_cancelled=None):
    """Sample primary records in original orientation through the shared owner."""
    with probe_executor(executor, check_cancelled=check_cancelled, timeout=60) as runner:
        with runner.managed_process(['samtools', 'view', '-F', '0x900', str(path)],
                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) as process:
            for line in process.stdout:
                runner.check_cancelled()
                fields = line.split("\t", 10)
                if len(fields) < 10:
                    continue
                sequence = fields[9]
                if int(fields[1]) & 16:
                    sequence = _reverse_complement(sequence)
                yield sequence
            runner.check_cancelled()
            if process.wait():
                raise OSError(f'samtools could not sample {path}: {runner.stderr_tail(process)}')


def _fastq_sequences(path, check_cancelled=None, warning=None):
    """Read sequences; a truncated or corrupt file contributes the reads before the damage.

    MinKNOW may still be writing a .fastq.gz, or a copy may be incomplete:
    gzip then raises EOFError or zlib.error, which must not stop detection.
    """
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    try:
        with opener(path, "rt") as handle:
            for index, line in enumerate(handle):
                if check_cancelled is not None:
                    check_cancelled()
                if index % 4 == 1:
                    yield line.strip()
    except (WorkflowCancelled, TimeoutError):
        raise
    except (EOFError, zlib.error, OSError, UnicodeDecodeError) as error:
        if warning is not None:
            warning(f'Incomplete or unreadable FASTQ sample {path}: {error}')
        if isinstance(error, PermissionError):
            raise
        return


def detect_trim_status(input_path, telomere_repeat="CCCTAA", max_reads=MAX_READS, *,
                       executor=None, check_cancelled=None, warning=None, timeout=60):
    """Sample reads from a BAM/FASTQ file or folder and classify their trimming state."""
    deadline = time.monotonic() + timeout
    def check():
        if check_cancelled is not None:
            check_cancelled()
        if time.monotonic() >= deadline:
            raise TimeoutError('Trimming detection timed out')
    check()
    files = _input_files(input_path, check)
    barcodes = set(NATIVE_BARCODES)
    for path in files:
        if path.suffix.lower() == ".bam":
            barcodes |= _bam_header_barcodes(path, executor, check)
    seeds = _seeds(barcodes) | _flank_seeds()
    repeat = telomere_repeat.upper() * 3
    repeat_rc = _reverse_complement(repeat)

    reads = with_barcode = telomeric = telomeric_with_barcode = 0
    for path in files:
        check()
        sequences = (_bam_sequences(path, executor, check) if path.suffix.lower() == ".bam"
                     else _fastq_sequences(path, check, warning))
        with closing(sequences):
            for sequence in sequences:
                check()
                if len(sequence) < MIN_READ_LENGTH:
                    continue
                reads += 1
                head, tail = sequence[:END_WINDOW], sequence[-END_WINDOW:]
                barcoded = any(seed in head or seed in tail for seed in seeds)
                with_barcode += barcoded
                if repeat in sequence[:400] or repeat_rc in sequence[-400:]:
                    telomeric += 1
                    telomeric_with_barcode += barcoded
                if telomeric >= TARGET_TELOMERIC or reads >= max_reads:
                    break
        if telomeric >= TARGET_TELOMERIC or reads >= max_reads:
            break

    check()
    if telomeric >= MIN_TELOMERIC:
        fraction, basis = telomeric_with_barcode / telomeric, "telomeric reads"
    elif reads >= MIN_READS:
        fraction, basis = with_barcode / reads, "all reads"
    else:
        return TrimDetection(None, None, reads, telomeric, "none")
    if fraction >= UNTRIMMED_FRACTION:
        status = "untrimmed"
    elif fraction <= TRIMMED_FRACTION:
        status = "trimmed"
    else:
        status = None
    return TrimDetection(status, fraction, reads, telomeric, basis)
