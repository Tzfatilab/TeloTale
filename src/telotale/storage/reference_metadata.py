"""Resolve report reference coordinates from explicit, reference-bound metadata.

A sibling <reference>.metadata.json can declare assembly_accession and explicit
segments. Never infer a full-chromosome offset from Head/Tail or a species name.
"""
import gzip
import hashlib
import re
import json
from pathlib import Path
import struct

from telotale.infrastructure.external_tools.ncbi_metadata import ASSEMBLY, retrieve_assembly
from telotale.storage.layout import atomic_text

BUNDLED_METADATA = Path(__file__).parents[1] / 'resources/reference_metadata'


def bam_dictionary(path):
    """Read only the BAM header through BGZF, without decoding alignment records."""
    with gzip.open(path, 'rb') as stream:
        if stream.read(4) != b'BAM\x01':
            raise ValueError('Invalid BAM header')
        size = struct.unpack('<i', stream.read(4))[0]
        if not 0 <= size <= 16*1024*1024:
            raise ValueError('Invalid BAM header length')
        text = stream.read(size).decode('utf-8')
    result = {}
    for line in text.splitlines():
        if line.startswith('@SQ\t'):
            fields = dict(v.split(':', 1) for v in line.split('\t')[1:] if ':' in v)
            name, length = fields.get('SN'), int(fields.get('LN', 0))
            if not name or name in result or length <= 0:
                raise ValueError('Invalid BAM sequence dictionary')
            result[name] = length
    return result


def local_dictionary(reference, check_cancelled=None):
    """Read local FAI lengths or stream the selected FASTA once, without writing it."""
    reference = Path(reference)
    index = Path(str(reference)+'.fai')
    if index.is_file():
        records = [line.split('\t') for line in index.read_text(encoding='utf-8').splitlines()]
        result = {r[0]: int(r[1]) for r in records}
        if len(result) != len(records) or any(n <= 0 for n in result.values()):
            raise ValueError('Invalid FASTA index')
        return result
    from telotale.infrastructure.external_tools.reference_identity import fasta_dictionary
    return {name: length for name, (length, _) in fasta_dictionary(reference, check_cancelled).items()}


def resolve_sequences(local, assembly, segments=None, *, reference_bound=False):
    """Bind exact aliases and lengths, or explicitly declared reference segments.

    Segments use 0-based half-open chromosome coordinates and must have exactly
    the length of the aligned local sequence. No scaling or inferred offsets.
    Ambiguous aliases and incompatible lengths retain a local-only track.
    """
    result = {}
    for name, length in local.items():
        item = dict(name=name, length=length, source='Local reference', offset=0,
                    reverse=False, accession=None, bands=[])
        candidates = [s for s in assembly.get('sequences', {}).values() if name in s['aliases']]
        segment = (segments or {}).get(name)
        if segments is not None and segment is None:
            result[name] = item
            continue
        if segment:
            candidates = [s for s in assembly.get('sequences', {}).values()
                          if segment.get('accession') == s['accession']]
        versioned_name = bool(re.fullmatch(r'[A-Za-z_]+[0-9]+\.[0-9]+', name))
        if len(candidates) == 1 and (reference_bound or versioned_name):
            target = candidates[0]
            start, end = (segment.get('start'), segment.get('end')) if segment else (0, length)
            reverse = segment.get('reverse', False) if segment else False
            if (type(start) is int and type(end) is int and type(reverse) is bool
                    and 0 <= start < end <= target['length'] and end-start == length
                    and (segment is not None or length == target['length'])):
                item.update(target, local_length=length, offset=start, reverse=reverse,
                            source='NCBI; local sequence length validated')
        result[name] = item
    return result


def reference_metadata(settings, results_root=None, *, allow_network=True, check_cancelled=None):
    """Prepare one shared offline metadata payload per report, never per read.

    An explicit assembly version is required for NCBI access. Persist a validated
    report snapshot so moved/offline projects need neither FASTA nor network.
    Cached assembly data is keyed by the exact version. Failure falls back to
    local lengths; warnings state why biological annotations are unavailable.
    """
    settings = settings.value if getattr(settings, 'status', None) == 'available' else settings
    settings = settings if isinstance(settings, dict) else {}
    params = settings.get('mapping_analysis', {})
    params = params if isinstance(params, dict) else {}
    check = check_cancelled or (lambda: None)
    root = Path(results_root) if results_root is not None else None
    snapshot = root / 'reports/reference_metadata.json' if root else None
    verified = params.get('reference_verified')
    path = params.get('reference_path') if verified is not False else None
    reference = Path(path).expanduser() if path else None
    if reference is not None and not reference.is_absolute():
        reference = (root.parent if root and root.name == 'results' else root or Path.cwd()) / reference
    result = dict(assembly={}, sequences={}, warnings=[])
    if verified is False:
        result['warnings'].append('Selected FASTA identity is unverified; using original BAM coordinates without NCBI annotations.')
    if reference is None or not reference.is_file():
        if verified is not False and snapshot and snapshot.is_file():
            try:
                cached = json.loads(snapshot.read_text(encoding='utf-8'))
                if (isinstance(cached, dict) and cached.get('reference_path') == path
                        and isinstance(cached.get('sequences'), dict)
                        and isinstance(cached.get('assembly'), dict)
                        and (not params.get('assembly_accession')
                             or cached['assembly'].get('accession') == params['assembly_accession'])):
                    return cached
            except (OSError, ValueError):
                pass
        # BAM lengths are still exact local coordinates, even without an assembly.
        if root:
            local, conflicts, headers = {}, set(), []
            directories = (root/'alignment', root/'aligned', root.parent/'raw_data/aligned',
                           root.parent/'processing/aligned', root.parent/'processing/alignment')
            for bam in sorted({bam for directory in directories for bam in directory.rglob('*.bam')}):
                check()
                try:
                    dictionary = bam_dictionary(bam)
                    headers.append(bam.name)
                    for name, length in dictionary.items():
                        if name in local and local[name] != length:
                            conflicts.add(name)
                        local[name] = length
                except (OSError, ValueError, EOFError, struct.error):
                    continue
            for name in conflicts:
                local.pop(name, None)
            if headers:
                result['sequences'] = resolve_sequences(local, {})
                result['local_source'] = 'BAM headers: '+', '.join(headers)
                if conflicts:
                    result['warnings'].append('Conflicting BAM sequence lengths; affected reference scales are unavailable.')
                return result
        result['warnings'].append('Reference sequence lengths are unavailable; no chromosome scale is inferred.')
        return result
    check()
    try:
        local = local_dictionary(reference, check_cancelled)
        result.update(sequences=resolve_sequences(local, {}), local_source='FASTA: '+reference.name)
        manifest_path = Path(str(reference)+'.metadata.json')
        manifest = json.loads(manifest_path.read_text(encoding='utf-8-sig')) if manifest_path.is_file() else {}
        # A complete FASTA checksum selects validated bundled transforms; names,
        # species presets and matching sequence lengths cannot establish identity.
        # Git checks text files out with CRLF on Windows and LF elsewhere, so the
        # same FASTA has two byte-level checksums. Identity is the content with
        # CR bytes removed; the exact-bytes checksum is still accepted for manifests.
        digest = raw_digest = None
        catalog_path = BUNDLED_METADATA / 'references.json'
        if manifest.get('reference_sha256') or (not manifest and catalog_path.is_file()):
            checksum, raw = hashlib.sha256(), hashlib.sha256()
            with reference.open('rb') as stream:
                while chunk := stream.read(1024*1024):
                    check()
                    raw.update(chunk)
                    checksum.update(chunk.replace(b'\r', b''))
            digest, raw_digest = checksum.hexdigest(), raw.hexdigest()
        if not manifest and catalog_path.is_file():
            catalog = json.loads(catalog_path.read_text(encoding='utf-8'))
            manifest = catalog.get(digest) or catalog.get(raw_digest, {})
        accession = manifest.get('assembly_accession') or params.get('assembly_accession')
        assembly = {}
        reference_bound = False
        expected_digest = manifest.get('reference_sha256')
        if expected_digest:
            reference_bound = expected_digest in {digest, raw_digest}
            if not reference_bound:
                result['warnings'].append('Reference manifest checksum mismatch; NCBI annotations disabled.')
                accession = None
        if accession and ASSEMBLY.fullmatch(accession):
            cache = (root/'reports/reference_cache' if root else reference.parent/'.telotale_reference_cache') / (accession+'.json')
            if cache.is_file():
                assembly = json.loads(cache.read_text(encoding='utf-8'))
                if assembly.get('accession') != accession:
                    raise ValueError('Cached assembly version mismatch')
            elif (BUNDLED_METADATA / (accession+'.json')).is_file():
                assembly = json.loads((BUNDLED_METADATA / (accession+'.json')).read_text(encoding='utf-8'))
                if assembly.get('accession') != accession:
                    raise ValueError('Bundled assembly version mismatch')
            elif allow_network:
                try:
                    assembly = retrieve_assembly(accession, check_cancelled=check_cancelled)
                    atomic_text(cache, json.dumps(assembly), check_cancelled)
                except (OSError, ValueError):
                    result['warnings'].append('NCBI metadata unavailable; using local reference coordinates.')
        elif accession:
            result['warnings'].append('A versioned assembly accession is required; using local coordinates.')
        result.update(assembly={k: v for k, v in assembly.items() if k != 'sequences'},
                      sequences=resolve_sequences(local, assembly, manifest.get('segments'), reference_bound=reference_bound),
                      local_source='FASTA: '+reference.name, reference_path=path)
        for name, annotation in manifest.get('local_sequences', {}).items():
            binding = result['sequences'].get(name)
            if (binding and not binding.get('accession') and annotation.get('length') == local[name]
                    and annotation.get('topology') in {'linear', 'circular'}):
                binding['topology'] = annotation['topology']
                binding['role'] = annotation.get('role')
        result['chromosomes'] = {}
        for binding in result['sequences'].values():
            accession = binding.get('accession')
            if accession:
                result['chromosomes'][accession] = assembly['sequences'][accession]
                binding['sequence_key'] = accession
                binding.pop('bands', None)
                binding.pop('aliases', None)
        if snapshot:
            atomic_text(snapshot, json.dumps(result), check_cancelled)
    except (OSError, ValueError, TypeError, KeyError, AttributeError):
        result['warnings'].append('Reference metadata could not be validated; chromosome annotations are unavailable.')
    return result
