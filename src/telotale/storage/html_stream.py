"""Spool full-read plot payloads while rendering the lightweight dashboard shell."""
import json
import os
from pathlib import Path
import re
import tempfile
from html import escape


def compact_track_payload(data: dict) -> dict:
    """Intern equal nonempty arrays within one offline read payload.

    Native facts stay unchanged. Small payloads keep the legacy plain format;
    repeated large arrays use local references, never cross-read identities.
    """
    arrays, duplicates = [], []
    encodings = {}
    def encoded(value):
        key = id(value)
        if key not in encodings:
            encodings[key] = json.dumps(value, ensure_ascii=True, separators=(',', ':'))
        return encodings[key]
    def reference(value):
        if not isinstance(value, list) or not value:
            return value
        for index, previous in enumerate(arrays):
            # Python equality conflates True, 1 and 1.0. Only identical JSON
            # values may share storage; cache encodings within this read only.
            if value is previous or (value == previous and encoded(value) == encoded(previous)):
                duplicates.append(value)
                return {'$track_array': index}
        arrays.append(value)
        return {'$track_array': len(arrays)-1}
    packed = dict(data)
    for key in ('density', 'motifs_by_method'):
        if isinstance(data.get(key), dict):
            packed[key] = {method: reference(values) for method, values in data[key].items()}
    if 'motifs' in data:
        packed['motifs'] = reference(data['motifs'])
    # Stop sizing once a duplicate exceeds conservative reference-table overhead.
    overhead = 128 + 64 * (len(arrays) + len(duplicates))
    saved = 0
    for value in duplicates:
        saved += len(encoded(value))
        if saved > overhead:
            packed['_track_payload_version'] = 1
            packed['_track_arrays'] = arrays
            return packed
    return data


def expand_track_payload(data: dict) -> dict:
    """Decode the standalone wire format without changing scientific values."""
    if '_track_payload_version' not in data:
        return data
    if type(data['_track_payload_version']) is not int or data['_track_payload_version'] != 1 or not isinstance(data.get('_track_arrays'), list):
        raise ValueError('Unsupported read-track payload')
    arrays = data['_track_arrays']
    def resolve(value):
        if not isinstance(value, dict) or set(value) != {'$track_array'}:
            return value
        index = value['$track_array']
        if type(index) is not int or not 0 <= index < len(arrays) or not isinstance(arrays[index], list):
            raise ValueError('Invalid read-track array reference')
        return arrays[index]
    expanded = {key: value for key, value in data.items()
                if key not in {'_track_payload_version', '_track_arrays'}}
    for key in ('density', 'motifs_by_method'):
        if isinstance(expanded.get(key), dict):
            expanded[key] = {method: resolve(value) for method, value in expanded[key].items()}
    if 'motifs' in expanded:
        expanded['motifs'] = resolve(expanded['motifs'])
    return expanded


class TrackSpool:
    def __init__(self, check_cancelled=None, *, directory):
        self.check_cancelled = check_cancelled or (lambda: None)
        self.stream = tempfile.TemporaryFile('w+b', dir=directory)
        self.ranges = []

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.stream.close()

    def add(self, read_id, data):
        self.check_cancelled()
        start = self.stream.tell()
        encoded = json.dumps(compact_track_payload(data), ensure_ascii=True, separators=(',', ':')).replace('<', chr(92)+'u003c')
        self.stream.write(('<script type="application/json" id="read-tracks-'+escape(read_id, quote=True)+'">').encode('utf-8'))
        self.stream.write(encoded.encode('utf-8'))
        self.stream.write(b'</script>')
        self.ranges.append((start, self.stream.tell()-start))
        return '<!--nanotel-track:'+str(len(self.ranges)-1)+'-->'

    def publish(self, destination, page):
        """Interleave the spool and HTML shell atomically, using bounded copies."""
        destination = Path(destination)
        destination.parent.mkdir(parents=True, exist_ok=True)
        fd, name = tempfile.mkstemp(prefix=destination.name+'.', suffix='.tmp', dir=destination.parent)
        seen = set()
        try:
            with os.fdopen(fd,'wb') as out:
                position = 0
                for marker in re.finditer(r'<!--nanotel-track:([0-9]+)-->',page):
                    self.check_cancelled()
                    out.write(page[position:marker.start()].encode('utf-8'))
                    number = int(marker[1])
                    if number in seen or number >= len(self.ranges):
                        raise ValueError('Invalid read-track spool reference')
                    seen.add(number)
                    start, remaining = self.ranges[number]
                    self.stream.seek(start)
                    while remaining:
                        self.check_cancelled()
                        block = self.stream.read(min(remaining,1024*1024))
                        if not block: raise ValueError('Incomplete read-track spool')
                        out.write(block);remaining-=len(block)
                    position = marker.end()
                out.write(page[position:].encode('utf-8'))
            if len(seen) != len(self.ranges):
                raise ValueError('Unused read-track spool records')
            self.check_cancelled();os.replace(name,destination)
        finally:
            Path(name).unlink(missing_ok=True)
