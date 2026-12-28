"""Resume post-analysis from immutable NanoTel sources in an existing project."""
from contextlib import closing
import csv
import json
import re
from dataclasses import dataclass
from pathlib import Path
from openpyxl import load_workbook, Workbook
from openpyxl.cell import WriteOnlyCell
from telotale.storage.saved_sources import ArchivedDetail
from telotale.storage.links import link_source
from telotale.contracts.alignment import BamMetadata
from telotale.workflow.alignment_policy import plan_alignment
from telotale.infrastructure.configuration.snapshots import saved_pipeline_config
from telotale.storage.discovery import source_files
from telotale.storage.saved_sources import source_folders, MANIFEST


@dataclass
class ProjectSources:
    root: Path
    results: Path
    summaries: dict
    workbook: object
    settings: dict
    organism: str

    @classmethod
    def inspect(cls, directory, *, check_cancelled=None):
        """Discover original populations and settings, preferring native CSVs.

        Previously filtered tables are not sources. Original detection settings
        are required to keep recalculation compatible with saved measurements.
        """
        check = check_cancelled or (lambda: None)
        check()
        root, results = cls._project_paths(directory)
        summaries = cls._native_summaries(results, check)
        workbook = cls._source_workbook(results, check)
        settings, organism = cls._saved_settings(results, check)
        if workbook:
            workbook_summaries, metadata = cls._workbook_sources(workbook, check)
            settings = settings or metadata.get('settings') or {}
            organism = organism or metadata.get('organism')
            for label, source in workbook_summaries.items():
                summaries.setdefault(label, source)
        if not summaries:
            raise ValueError("No original before-filter NanoTel summaries were found. A dashboard or presentation-only Excel file is insufficient.")
        params = settings.get('nanotel_analysis', settings)
        if not isinstance(params, dict) or not {'max_mismatch', 'tvr_patterns', 'telomere_pattern'}.issubset(params):
            raise ValueError("Original NanoTel settings are missing. Select the complete project, including its saved configuration or source workbook.")
        organism = cls._resolve_organism(results, organism, check)
        check()
        return cls(root, results, summaries, workbook, settings, organism)

    @staticmethod
    def _project_paths(directory):
        """Accept either a project directory or its results directory."""
        root = Path(directory).expanduser().resolve()
        results = root / 'results' if (root / 'results').is_dir() else root
        if not results.is_dir():
            raise ValueError("Choose an existing project folder or its results folder.")
        root = results.parent if results.name == 'results' else root
        return root, results

    @staticmethod
    def _native_summaries(results, check=lambda: None):
        """Locate original CSV populations and reject duplicate barcode sources."""
        summaries = {}
        for path in source_files(results / 'nanotel', 'barcode*_summary.csv', check_cancelled=check):
            if re.fullmatch(r'barcode\d+_summary.csv', path.name):
                label = path.name[:-12]
                if label in summaries:
                    raise ValueError('Duplicate NanoTel source summaries: ' + label)
                summaries[label] = path
        return summaries

    @staticmethod
    def _source_workbook(results, check=lambda: None):
        """Prefer a workbook containing original rows over presentation-only reports."""
        from telotale.storage.output_paths import report_workbook_candidates

        candidates = [results / 'reports/post_analysis_sources/nanotel_summary.xlsx',
                      *report_workbook_candidates(results)]
        existing = list(dict.fromkeys(path for path in candidates if path.is_file()))
        for candidate in existing:
            check()
            book = load_workbook(candidate, read_only=True, data_only=True)
            try:
                has_sources = False
                for sheet in book:
                    check()
                    if re.fullmatch(r'(?:_source_)?barcode[0-9]+', sheet.title):
                        with closing(sheet.values) as rows:
                            has_sources = 'sequence_ID' in next(rows, ())
                        if has_sources:
                            break
            finally:
                book.close()
            if has_sources:
                return candidate
        return existing[0] if existing else None

    @staticmethod
    def _saved_settings(results, check=lambda: None):
        """Read the pipeline configuration, falling back to the detection snapshot."""
        settings, organism = {}, None
        config = saved_pipeline_config(results)
        snapshot = results / 'reports' / 'nanotel_source_settings.json'
        if config.is_file():
            check()
            settings = json.loads(config.read_text(encoding='utf-8-sig'))
            organism = settings.get('organism')
        if snapshot.is_file():
            check()
            saved = json.loads(snapshot.read_text(encoding='utf-8-sig'))
            settings = settings or {'nanotel_analysis': saved['nanotel_analysis']}
            organism = organism or saved.get('organism')
        return settings, organism

    @staticmethod
    def _workbook_sources(workbook, check=lambda: None):
        """Read chunked metadata and original barcode sheets from current or legacy Excel."""
        check()
        book = load_workbook(workbook, read_only=True, data_only=True)
        try:
            metadata = next((book[name] for name in ('_source_Run metadata', 'Run metadata')
                             if name in book.sheetnames), None)
            decoded = {}
            if metadata:
                parts = {}
                with closing(metadata.values) as rows:
                    next(rows, None)
                    for key, part, value in rows:
                        check()
                        parts.setdefault(key, []).append((part, value))
                decoded = {key: json.loads(''.join(value for _, value in sorted(chunks)))
                           for key, chunks in parts.items()}
            summaries = {}
            for name in book.sheetnames:
                check()
                if re.fullmatch(r'_source_barcode\d+', name):
                    summaries.setdefault(name[8:], name)
                elif re.fullmatch(r'barcode\d+', name) and '_source_Run metadata' not in book.sheetnames:
                    with closing(book[name].values) as rows:
                        headers = next(rows, ())
                    if 'sequence_ID' in headers:
                        summaries.setdefault(name, name)
            return summaries, decoded
        finally:
            book.close()

    @staticmethod
    def _resolve_organism(results, organism, check=lambda: None):
        """Normalize the saved organism, using logs only when their record is unambiguous."""
        def normalize(value):
            label = str(value).strip().lower() if isinstance(value, str) else ''
            return 'zebrafish' if label in {'fish', 'zabra fish', 'zebra fish'} else label

        if not organism:
            recorded = set()
            for path in source_files(results / 'logs', '*.log', check_cancelled=check):
                if path.name.startswith('nanotel_'):
                    continue
                with path.open(encoding='utf-8', errors='replace') as stream:
                    for line in stream:
                        check()
                        match = re.search(r' - INFO - Organism: ([A-Za-z ]+)\s*$', line)
                        if match:
                            recorded.add(normalize(match.group(1)))
            if len(recorded) == 1:
                organism = recorded.pop()
        organism = normalize(organism)
        if organism and organism not in {'human', 'mouse', 'zebrafish'} and not re.fullmatch(r'reference_[a-z0-9_]+', organism):
            raise ValueError('The original run records an unsupported organism: ' + organism)
        return organism

    @property
    def params(self):
        """Params.

        Inputs:
            None; uses instance state.

        Returns:
            Selected stored value, or the supplied fallback when absent.
        """
        return self.settings.get("nanotel_analysis", self.settings)

    @property
    def includes_km(self):
        """Reuse KM only when explicitly requested in the original settings.

        Legacy tables can contain automatically generated or empty KM exports;
        their existence does not establish that the user requested KM.
        """
        return self.params.get("include_km") is True

    def restore(self, context, check_cancelled):
        """Stage original inputs and provenance for post-analysis with new filters.

        Previously filtered results and aggregate figures are omitted. Both
        workbooks are closed on success, failure or cooperative cancellation.
        """
        from telotale.storage.workbooks import close_streaming_workbook

        target = context.path_manager.get_nanotel_output_dir_path()
        target.mkdir(parents=True, exist_ok=True)
        reuse_km = self.includes_km
        if not reuse_km:
            context.logger.info("KM disabled for refiltering; saved KM tables are not copied.")
        book = load_workbook(self.workbook, read_only=True, data_only=True) if self.workbook else None
        evidence = None
        try:
            self._restore_summaries(target, book, check_cancelled)
            self._restore_supporting_files(context, target, reuse_km, check_cancelled)
            evidence = Workbook(write_only=True)
            self._restore_provenance(evidence, book, reuse_km, check_cancelled)
            self._write_run_metadata(evidence, context)
            self._save_source_workbook(evidence, context, check_cancelled)
        finally:
            if evidence is not None:
                close_streaming_workbook(evidence)
            if book:
                book.close()

    def _restore_summaries(self, target, book, check_cancelled):
        """Stage original populations and reference read details without copying them."""
        referenced_folders = {}
        original_nanotel = self.results / 'nanotel'
        for label, source in self.summaries.items():
            check_cancelled()
            output = target / (label + '_summary.csv')
            if isinstance(source, (Path, ArchivedDetail)):
                if isinstance(source, ArchivedDetail):
                    with source.open('rb') as src, output.open('wb') as dest:
                        for block in iter(lambda: src.read(1024 * 1024), b''):
                            check_cancelled()
                            dest.write(block)
                else:
                    link_source(source, output)
                inherited = source_folders(original_nanotel)
                fallback = source.parent if source.parent.name == label else source.parent / label
                detail_folder = inherited.get(label, fallback)
                if detail_folder.name == label and detail_folder.is_dir():
                    referenced_folders[label] = str(detail_folder.resolve())
                self._restore_analysis_file(source, label, target)
            else:
                with output.open('w', newline='', encoding='utf-8') as stream:
                    csv.writer(stream).writerows(book[source].values)
                detail_folder = source_folders(original_nanotel).get(label, original_nanotel / label)
                if detail_folder.is_dir():
                    referenced_folders[label] = str(detail_folder.resolve())
        (target / MANIFEST).write_text(json.dumps(referenced_folders, indent=2), encoding='utf-8')

    @staticmethod
    def _restore_analysis_file(source, label, target):
        """Retain an optional native or archived analysis record beside its summary."""
        import shutil

        analysis = source.with_name(label + '_analysis.json')
        if not analysis.is_file() or (isinstance(analysis, ArchivedDetail) and not analysis.exists()):
            return
        if isinstance(analysis, ArchivedDetail):
            with analysis.open('rb') as src, (target / analysis.name).open('wb') as dest:
                shutil.copyfileobj(src, dest, 1024 * 1024)
        else:
            link_source(analysis, target / analysis.name)

    def _restore_supporting_files(self, context, target, reuse_km, check_cancelled):
        """Retain detector input counts and explicitly requested KM tables."""
        # Logs also recover original counts when a run failed before its first workbook.
        logs = context.path_manager.get_results_dir_path() / 'logs'
        for path in source_files(self.results, 'nanotel_barcode*.log'):
            check_cancelled()
            logs.mkdir(parents=True, exist_ok=True)
            destination = logs / path.name
            if destination.exists():
                raise ValueError('Ambiguous NanoTel source logs: ' + path.name)
            link_source(path, destination)
        for name in ('km_barcode_statistics.csv', 'km_run_statistics.csv'):
            path = self.results / 'nanotel' / name
            if reuse_km and path.is_file():
                link_source(path, target / name)

    def _restore_provenance(self, evidence, book, reuse_km, check_cancelled):
        """Copy original motifs, coverage and counts, excluding filtered results."""
        from telotale.contracts.kaplan_meier import is_km_field

        source_rows_written = 0

        def source_row(sheet, row):
            # Check across all source sheets and preserve strings as literal text.
            nonlocal source_rows_written
            source_rows_written += 1
            if source_rows_written % 256 == 0:
                check_cancelled()
            cells = []
            for value in row:
                cell = WriteOnlyCell(sheet, value=value)
                if isinstance(value, str):
                    cell.data_type = 's'
                cells.append(cell)
            sheet.append(cells)

        sheet_names = {'Read motifs', 'Read repeat summaries', 'Barcode source counts',
                       'NanoTel analysis facts'}
        if reuse_km:
            sheet_names.update({'KM by barcode', 'KM run statistics'})
        if book:
            for sheet in book:
                name = sheet.title.removeprefix('_source_')
                if name in sheet_names or (reuse_km and re.fullmatch(r'km_barcode\d+', name)):
                    destination = evidence.create_sheet('_source_' + name)
                    for row in sheet.values:
                        if not reuse_km and name == 'NanoTel analysis facts' and is_km_field(row[1]):
                            continue
                        source_row(destination, row)
        self._restore_analysis_facts(evidence, reuse_km, source_row)

    def _restore_analysis_facts(self, evidence, reuse_km, source_row):
        """Recover analysis fields from report workbooks when no source sheet was copied."""
        from telotale.contracts.kaplan_meier import is_km_field
        from telotale.storage.analysis_metadata import analysis_rows, HEADERS

        analysis = analysis_rows(self.results, include_native=False)
        if analysis and '_source_NanoTel analysis facts' not in evidence.sheetnames:
            retained = evidence.create_sheet('_source_NanoTel analysis facts')
            retained.append(HEADERS)
            for row, _, _ in analysis:
                if not reuse_km and is_km_field(row['Source field']):
                    continue
                source_row(retained, [row[key] for key in HEADERS])

    def _write_run_metadata(self, evidence, context):
        """Record current filters with original settings and organism for later reuse."""
        metadata = evidence.create_sheet('_source_Run metadata')
        metadata.append(['Field', 'Part', 'Value'])
        updated_settings = dict(self.settings)
        updated_settings['nanotel_analysis'] = context.config_manager.get_nanotel_params()
        values = {'settings': updated_settings,
                  'organism': self.organism or context.config_manager.get_current_organism()}
        for key, value in values.items():
            encoded = json.dumps(value, ensure_ascii=True)
            # Split JSON to stay below Excel's 32,767-character cell limit.
            chunk_size = 30000
            for offset in range(0, len(encoded), chunk_size):
                metadata.append([key, offset // chunk_size + 1, encoded[offset:offset + chunk_size]])

    @staticmethod
    def _save_source_workbook(evidence, context, check_cancelled):
        """Publish hidden source sheets atomically, cleaning partial saves on failure."""
        import os
        from telotale.storage.workbooks import save_cancellable

        # Keep a visible placeholder until the real report workbook replaces it.
        evidence.create_sheet('Post-analysis source')
        for sheet in evidence:
            if sheet.title.startswith('_source_'):
                sheet.sheet_state = 'hidden'
        results = context.path_manager.get_post_analysis_dir_path()
        destination = results / 'reports' / 'post_analysis_sources' / 'nanotel_summary.xlsx'
        destination.parent.mkdir(parents=True, exist_ok=True)
        temporary = destination.with_suffix('.tmp.xlsx')
        try:
            with temporary.open('w+b') as stream:
                save_cancellable(evidence, stream, check_cancelled)
            check_cancelled()
            os.replace(temporary, destination)
        finally:
            temporary.unlink(missing_ok=True)

    def prepare_mapping(self, operator, check_cancelled):
        """Stage complete saved alignments for refiltering without realignment.

        Only original aligned inputs are eligible; filtered BAMs and mapping
        results cannot recover reads excluded by previous thresholds.
        """
        check_cancelled()
        required_barcodes = self._mapping_barcodes(check_cancelled)
        folder, inputs, summary = self._find_saved_mapping(required_barcodes, check_cancelled)
        # Saved source discovery validates provenance/completeness; the same
        # policy explicitly forbids realignment in Refilter mode.
        plan = plan_alignment(input_type='bam', mode='refilter',
                              bams=tuple(BamMetadata(path, '') for path in inputs))
        inputs = [decision.metadata.path for decision in plan.bams]
        target = operator.context.path_manager.get_aligned_dir_path()
        target.mkdir(parents=True, exist_ok=True)
        self._stage_mapping_inputs(folder, inputs, summary, target, check_cancelled)
        operator.context.logger.info(
            f'Reusing {len(inputs)} saved alignment BAMs and {summary.name}; '
            'applying current NanoTel and mapping filters without rerunning Dorado/minimap2.'
        )

    def _mapping_source_folders(self):
        """Prefer the project's aligned folder, then its recorded aligned location."""
        candidates = [self.root / 'processing/aligned']
        recorded = self.settings.get('mapping_analysis', {}).get('bam_dir')
        if recorded and Path(recorded).name == 'aligned':
            candidates.append(Path(recorded))
        return dict.fromkeys(path.resolve() for path in candidates)

    def _find_saved_mapping(self, required_barcodes, check_cancelled):
        """Select the first complete alignment set, retaining rejection reasons."""
        from telotale.storage.labels import barcode_from_summary_filename

        problems = []
        for folder in self._mapping_source_folders():
            check_cancelled()
            if not folder.is_dir():
                continue
            inputs = [path for path in sorted(folder.rglob('*.bam'))
                      if not path.name.lower().startswith('filtered_')]
            available_barcodes = {barcode_from_summary_filename(path.name) or
                                 barcode_from_summary_filename(path.parent.name) for path in inputs}
            missing = required_barcodes - available_barcodes
            if missing:
                problems.append(f"{folder}: missing {', '.join(sorted(missing))}")
                continue
            summary = next((path for path in (folder / 'alignment_summary.txt',
                                              folder / 'sequencing_summary.txt') if path.is_file()), None)
            if not inputs or summary is None:
                problems.append(f'{folder}: original alignment BAMs/summary are missing')
                continue
            if not self._has_mapping_columns(summary):
                problems.append(f'{summary}: required alignment/MAPQ columns are missing')
                continue
            return folder, inputs, summary
        raise ValueError(
            'Mapping refiltering requires the original unfiltered BAMs and alignment summary '
            'under processing/aligned. Filtered mapping outputs and Excel alone are insufficient. '
            'No alignment was rerun. ' + '; '.join(problems)
        )

    @staticmethod
    def _has_mapping_columns(summary):
        """Require alignment coordinates and one of the supported MAPQ columns."""
        with summary.open(encoding='utf-8-sig', newline='') as stream:
            headers = next(csv.reader(stream, delimiter='\t'), [])
        required = {'read_id', 'alignment_direction', 'alignment_genome',
                    'alignment_genome_start', 'alignment_genome_end'}
        mapq = {'alignment_mapq', 'mapq', 'mapping_quality', 'alignment_mapping_quality'}
        return required.issubset(headers) and bool(mapq.intersection(headers))

    @staticmethod
    def _stage_mapping_inputs(folder, inputs, summary, target, check_cancelled):
        """Check every destination before linking the summary, BAMs and their indexes."""
        # Mapping reads these immutable inputs and writes new filtered outputs
        # separately in results/mapping.
        sources = [(summary, target / summary.name)]
        for path in inputs:
            sources.append((path, target / path.relative_to(folder)))
            index = Path(str(path) + '.bai')
            if index.is_file():
                sources.append((index, target / index.relative_to(folder)))
        for _, destination in sources:
            if destination.exists() or destination.is_symlink():
                raise FileExistsError(f'Mapping input destination already exists: {destination}')
        for path, destination in sources:
            check_cancelled()
            link_source(path, destination)

    def _mapping_barcodes(self, check_cancelled):
        """Identify nonempty source populations that require sequence inputs.

        Args:
            check_cancelled: Callback raising when cancellation is requested.

        Returns:
            Set of barcode labels with at least one original NanoTel record.
        """
        required = set()
        workbook = None
        try:
            for barcode, source in self.summaries.items():
                check_cancelled()
                if isinstance(source, (Path, ArchivedDetail)):
                    with source.open(newline="", encoding="utf-8-sig") as stream:
                        rows = csv.reader(stream)
                        next(rows, None)
                        if any(any(value not in (None, "") for value in row) for row in rows):
                            required.add(barcode)
                else:
                    if workbook is None:
                        workbook = load_workbook(self.workbook, read_only=True, data_only=True)
                    rows = iter(workbook[source].values)
                    next(rows, None)
                    if any(any(value not in (None, "") for value in row) for row in rows):
                        required.add(barcode)
        finally:
            if workbook is not None:
                workbook.close()
        return required
