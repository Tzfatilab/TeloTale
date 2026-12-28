"""Fixed-seed saved-report fixtures made exclusively from synthetic NanoTel reads.

Templates deliberately repeat to make large, reproducible IO workloads feasible.
Every template's calls/windows/hits come from the real detector, not invented
measurements. This is report-scale testing, not 130,000 independent detections
or a reconstruction of any production run.
"""
from __future__ import annotations

from collections.abc import Iterable
from contextlib import redirect_stdout
import csv
import gzip
import hashlib
import json
from pathlib import Path
import random
import re
from statistics import median
import time
import zipfile

from telotale.analysis.nanotel.nanotel import (
    Settings, ReportDetails, SUMMARY_COLUMNS, analyze_read, write_csv,
)
from telotale.analysis.post_analysis import filtering
from tests.make_synthetic_reads import mutate

SCENARIOS = {'A': (24, 130_000, 2026122801), 'B': (11, 11_000, 2026122802)}
FILTERS = dict(min_read_length=2000, density_threshold=.75,
               max_telomere_start=50, max_edge_distance=50,
               short_telomere_threshold_bp=2000, max_mismatch=1,
               tvr_patterns=[], include_km=False, summary_only=False)


def file_digest(path: Path) -> str:
    """Hash a file/member incrementally without loading a large export."""
    digest = hashlib.sha256()
    archive = zipfile.ZipFile(path.archive) if hasattr(path, 'archive') else None
    try:
        stream = archive.open(path.member) if archive is not None else path.open('rb')
        with stream:
            for block in iter(lambda: stream.read(1024 * 1024), b''):
                digest.update(block)
    finally:
        if archive is not None:
            archive.close()
    return digest.hexdigest()


def id_digest(values: Iterable[str]) -> str:
    """Order-independent selected original read IDs, not parameter values."""
    return hashlib.sha256('\n'.join(sorted(values)).encode()).hexdigest()


def _templates(root: Path, scenario: str, seed: int, count: int, full_tracks: bool = False) -> list[dict]:
    rng = random.Random(seed)
    settings = Settings('CCCTAA', .75, 1, False, ('AACCGC', 'CCCTAAG') if full_tracks else ())
    templates = []
    index = 0
    while len(templates) < count:
        # Two telomere-length regimes, barcode-removal offsets, substitution/
        # indel errors and internal genomic gaps give varied filter outcomes.
        repeats = rng.randint(55, 260) if index % 3 else rng.randint(300, 850)
        head = ''.join(rng.choices('ACGT', k=rng.choice([0, 3, 12, 40, 90, 160])))
        telomere = mutate('CCCTAA' * repeats, rng.choice([0, .005, .02, .05, .12]), rng)
        if index % 9 == 0:
            middle = len(telomere) // 2
            telomere = telomere[:middle] + ''.join(rng.choices('ACGT', k=75)) + telomere[middle:]
        tail_length = int(min(180_000 if scenario == 'B' else 55_000,
            max(50, rng.lognormvariate(11.05 if scenario == 'B' else 8.55, .65))))
        if full_tracks and index % 4 == 0:
            telomere += 'CCCTAAG'*12 + 'AACCGC'*6
        sequence = head + telomere + ''.join(rng.choices('ACGT', k=tail_length))
        result = analyze_read((f'template-{index}', sequence, settings))
        index += 1
        if result is None:
            continue
        row, details = result
        folder = root / f'template-{len(templates):03d}'
        writer = ReportDetails(folder, 'barcode99')
        writer.add(1, 'template', details)
        writer.close()
        blocks = {}
        headers = {}
        for kind in ('density', 'motifs'):
            with gzip.open(folder / f'barcode99_reads_{kind}.csv.gz', 'rt') as stream:
                headers[kind] = stream.readline()
                blocks[kind] = stream.read()
        wrapped = ''.join(sequence[i:i+80] + '\n' for i in range(0, len(sequence), 80))
        templates.append(dict(row=row, blocks=blocks, headers=headers,
            sequence_gzip=gzip.compress(wrapped.encode('ascii'), compresslevel=1, mtime=0),
            length=len(sequence), sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest()))
        if len(templates) % 16 == 0:
            print(f'Synthetic {scenario}: analyzed {len(templates)}/{count} templates', flush=True)
    return templates


def generate_fixture(destination: Path, scenario: str, *, records: int | None = None,
                     template_count: int = 96, barcode_count: int | None = None,
                     full_tracks: bool = False) -> dict[str, object]:
    """Write native-format per-read sources and run the unchanged real filtering.

    A retains density and complete per-read sequences, but omits optional motif
    coordinate tracks. B also includes full motif tracks for larger payloads.
    Both retain every detected read, including records rejected by filtering.
    Explicit barcode_count uses a global template/read-ID order independent of
    barcode partitioning. full_tracks adds searched TVRs and preserves native
    motif tracks while keeping the chosen scenario's read-length distribution.
    """
    if destination.exists():
        raise FileExistsError(f'Refusing to replace synthetic fixture: {destination}')
    barcodes, default_records, seed = SCENARIOS[scenario]
    controlled_order = barcode_count is not None
    barcodes = barcodes if barcode_count is None else barcode_count
    records = default_records if records is None else records
    if barcodes < 1 or records < barcodes or template_count < 4:
        raise ValueError('Use at least one read per barcode and four templates.')
    started = time.perf_counter()
    destination.mkdir(parents=True)
    results = destination / 'results'
    nanotel = results / 'nanotel'
    nanotel.mkdir(parents=True)
    library = destination / 'synthetic_templates'
    templates = _templates(library, scenario, seed, template_count, full_tracks)
    reports = results / 'reports'
    reports.mkdir()
    settings = dict(FILTERS, input_dir=str(nanotel), output_dir=str(nanotel), flat_output=True)
    if full_tracks:
        settings['tvr_patterns'] = ['AACCGC', 'CCCTAAG']
    (reports / 'post_analysis_config.json').write_text(json.dumps(dict(
        organism='human', run_mapping_analysis=False, run_methylation_analysis=False,
        nanotel_analysis=settings)), encoding='utf-8')
    counts = []
    ordinal = 0
    for barcode_index in range(barcodes):
        barcode = f'barcode{barcode_index+1:02d}'
        folder = nanotel / barcode
        details = folder / 'report_details'
        reads = folder / 'reads'
        details.mkdir(parents=True)
        reads.mkdir()
        size = records // barcodes + int(barcode_index < records % barcodes)
        rows, lengths = [], []
        with gzip.open(details / f'{barcode}_reads_density.csv.gz', 'wt', compresslevel=1) as density, \
             gzip.open(details / f'{barcode}_reads_index.csv.gz', 'wt', compresslevel=1) as identities, \
             gzip.open(details / f'{barcode}_reads_motifs.csv.gz', 'wt', compresslevel=1) as motifs:
            density.write(templates[0]['headers']['density'])
            motifs.write(templates[0]['headers']['motifs'])
            identities.write('"read_key","read_id","schema_version"\n')
            for serial in range(1, size + 1):
                template_index = ordinal*37 if controlled_order else serial*37+barcode_index*17
                template = templates[template_index % len(templates)]
                ordinal += 1
                name = (f'synthetic-{scenario}-global-{ordinal:09d}' if controlled_order else
                        f'synthetic-{scenario}-{barcode}-{serial:06d}')
                rows.append(dict(template['row'], Serial=serial, sequence_ID=name))
                lengths.append(template['length'])
                identities.write(f'"{serial}","{name}",2\n')
                for kind, stream in (('density', density), ('motifs', motifs)):
                    if kind == 'motifs' and scenario == 'A' and not full_tracks:
                        continue
                    # Native ReportDetails wrote the method aliases, coordinates
                    # and values. Only the synthetic row key changes here.
                    block = re.sub(r'(?m)^"1",', f'"{serial}",', template['blocks'][kind])
                    stream.write(block)
                header = gzip.compress(('>' + name + '\n').encode(), compresslevel=1, mtime=0)
                (reads / f'{barcode}_read{serial}.fasta.gz').write_bytes(header + template['sequence_gzip'])
        if scenario == 'A' and not full_tracks:
            (details / f'{barcode}_reads_motifs.csv.gz').unlink()
        write_csv(folder / f'{barcode}_summary.csv', SUMMARY_COLUMNS, rows)
        (folder / f'nanotel_{barcode}.log').write_text(
            f'Total reads in sample: {size}\nNumber of reads which identified as Telomeric: {size}\n'
            'Summary statistics of the sample reads length:\nMin. 1st Qu. Median Mean 3rd Qu. Max.\n'
            f'{min(lengths)} {min(lengths)} {median(lengths)} {sum(lengths)/size} {max(lengths)} {max(lengths)}\n'
            'Work ended at: synthetic fixed-seed fixture\n', encoding='utf-8')
        counts.append(dict(barcode=barcode, records=size))
        print(f'Synthetic {scenario}: wrote {barcode}, {size} reads', flush=True)
    filter_started = time.perf_counter()
    with (destination / 'filtering.log').open('w') as log, redirect_stdout(log):
        processed = filtering.run(settings)
    filter_seconds = time.perf_counter() - filter_started
    for record in counts:
        barcode = record['barcode']
        selected = processed[barcode][1]
        record.update(selected=len(selected), selected_sha256=id_digest(row['read_id'] for row in selected),
            summary_sha256=file_digest(nanotel / barcode / f'{barcode}_summary.csv'),
            filtered_sha256=file_digest(nanotel / f'filtered_summary{barcode.upper()}.csv'))
    with (destination / 'expected.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(counts[0]))
        writer.writeheader()
        writer.writerows(counts)
    template_lengths = [template['length'] for template in templates]
    info = dict(scenario=scenario, seed=seed, barcodes=barcodes, records=records,
        templates=len(templates), minimum_read_bp=min(template_lengths),
        median_read_bp=median(template_lengths), maximum_read_bp=max(template_lengths),
        selected=sum(record['selected'] for record in counts),
        filtering_seconds=filter_seconds, fixture_seconds=time.perf_counter()-started,
        motif_tracks=scenario == 'B' or full_tracks, controlled_order=controlled_order)
    with (destination / 'fixture.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(info)); writer.writeheader(); writer.writerow(info)
    return info
