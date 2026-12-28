"""Bounded retrieval of exact NCBI assembly metadata, never genome sequences."""
import csv
import io
import json
import re
from urllib.parse import urlencode
from urllib.request import Request, urlopen

ASSEMBLY = re.compile(r"GC[AF]_\d+\.\d+\Z")
GDP = 'https://ftp.ncbi.nlm.nih.gov/pub/gdp/'
API = 'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'
MAX_BYTES = 16 * 1024 * 1024


def fetch_text(url):
    """Read one official NCBI resource with a timeout and a bounded response."""
    if not url.startswith((API, GDP)):
        raise ValueError('Only official NCBI metadata endpoints are supported')
    with urlopen(Request(url, headers={'User-Agent': 'TeloTale reference metadata'}), timeout=8) as stream:
        content = stream.read(MAX_BYTES + 1)
    if len(content) > MAX_BYTES:
        raise ValueError('NCBI metadata exceeds the supported response size')
    return content.decode('utf-8')


def parse_cytobands(text, warnings=None):
    """Convert NCBI GDP 1-based inclusive bands to 0-based half-open intervals.

    ISCN columns are deliberately ignored: they are not genomic coordinates.
    Reject an affected sequence's bands when boundaries are invalid or overlap;
    valid chromosomes remain usable. No coordinates are repaired or approximated.
    """
    lines = text.splitlines()
    if not lines or lines[0].lstrip('#').split('\t')[:3] != ['chromosome', 'arm', 'band']:
        raise ValueError('Unsupported NCBI ideogram header')
    result = {}
    invalid = set()
    for row in csv.reader(lines[1:], delimiter='\t'):
        if not row or row[0].startswith('#'):
            continue
        if len(row) < 8:
            raise ValueError('Incomplete NCBI ideogram row')
        start, end = int(row[5])-1, int(row[6])
        if not 0 <= start < end:
            invalid.add(row[0])
            continue
        stain = row[7]
        if stain == 'gpos':
            density = int(row[8]) if len(row) > 8 and row[8] else 100
            if not 0 <= density <= 100:
                raise ValueError('Invalid band staining density')
            stain += str(density)
        band = dict(start=start, end=end, name=row[1]+row[2], arm=row[1], stain=stain)
        result.setdefault(row[0], []).append(band)
    for name, bands in result.items():
        bands.sort(key=lambda b: b['start'])
        if any(a['end'] > b['start'] for a, b in zip(bands, bands[1:])):
            invalid.add(name)
    for name in invalid:
        result.pop(name, None)
        if warnings is not None:
            warnings.append('NCBI cytobands rejected for '+name+': invalid or overlapping genomic boundaries.')
    return result


def retrieve_assembly(accession, *, fetch=fetch_text, check_cancelled=None):
    """Retrieve only the requested version; never follow current/paired assemblies.

    Sequence reports are paginated and include aliases, role and length. GDP
    bands are attached only when their filename names this exact accession.
    An absent exact GDP file means no bands, not permission to reuse another build.
    """
    if not ASSEMBLY.fullmatch(accession):
        raise ValueError('A versioned assembly accession is required')
    check = check_cancelled or (lambda: None)
    check()
    payload = json.loads(fetch(API+accession+'/dataset_report'))
    reports = [r for r in payload.get('reports', []) if r.get('accession') == accession]
    if len(reports) != 1:
        raise ValueError('NCBI did not return the requested assembly version')
    report = reports[0]
    organism = report.get('organism', {})
    result = dict(accession=accession, name=report.get('assembly_info', {}).get('assembly_name'),
                  organism=organism.get('organism_name'), taxonomy_id=organism.get('tax_id'),
                  sequences={}, source=API+accession+'/dataset_report', cytoband_source=None, warnings=[])
    token, seen = '', set()
    while True:
        check()
        query = urlencode(dict(page_size=1000, **({'page_token': token} if token else {})))
        page = json.loads(fetch(API+accession+'/sequence_reports?'+query))
        for row in page.get('reports', []):
            if row.get('assembly_accession') != accession:
                raise ValueError('Sequence report belongs to another assembly')
            key = row.get('refseq_accession') or row.get('genbank_accession')
            if not key or key in result['sequences'] or int(row['length']) <= 0:
                raise ValueError('Invalid or duplicated NCBI sequence')
            aliases = sorted({str(row[k]) for k in ('refseq_accession', 'genbank_accession',
                'chr_name', 'ucsc_style_name', 'sequence_name') if row.get(k)})
            result['sequences'][key] = dict(accession=key, length=int(row['length']),
                name=row.get('ucsc_style_name') or row.get('sequence_name') or key,
                aliases=aliases, role=row.get('role'), topology=row.get('topology'),
                bands=[])
        token = page.get('next_page_token')
        if not token:
            break
        if token in seen or len(seen) >= 100:
            raise ValueError('Invalid NCBI pagination')
        seen.add(token)
    try:
        check()
        listing = fetch(GDP)
        pattern = r'href="(ideogram_\d+_'+re.escape(accession)+r'_[A-Za-z0-9_.]+)"'
        files = sorted(set(re.findall(pattern, listing)))
        if files:
            # Choose the highest supplied numeric resolution, within this build.
            filename = max(files, key=lambda v: tuple(int(n) for n in re.findall(r'\d+', v.split(accession)[1])))
            bands = parse_cytobands(fetch(GDP+filename), result['warnings'])
            for sequence in result['sequences'].values():
                candidates = [bands[a] for a in sequence['aliases'] if a in bands]
                if len(candidates) == 1 and all(b['end'] <= sequence['length'] for b in candidates[0]):
                    sequence['bands'] = candidates[0]
            result['cytoband_source'] = GDP+filename
    except (OSError, ValueError, KeyError):
        # Assembly metadata remains useful when optional bands are unavailable.
        pass
    return result
