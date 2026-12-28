"""Bounded diagnostics backed by complete, append-only command output files."""
import codecs
import io
from pathlib import Path


class OutputTail:
    """Retain at most max_bytes, returning at most max_lines of decoded output."""
    def __init__(self, max_bytes, max_lines, encoding='utf-8'):
        self.max_bytes = max_bytes
        self.max_lines = max_lines
        self.encoding = encoding
        self.data = bytearray()
        self.total = 0

    def append(self, data):
        self.total += len(data)
        self.data.extend(data)
        if len(self.data) > self.max_bytes:
            del self.data[:-self.max_bytes]

    def bytes(self):
        return b''.join(bytes(self.data).splitlines(keepends=True)[-self.max_lines:])

    def text(self):
        text = bytes(self.data).decode(self.encoding, errors='replace')
        text = text.replace('\r\n', '\n').replace('\r', '\n')
        return ''.join(text.splitlines(keepends=True)[-self.max_lines:])

    @property
    def truncated(self):
        return self.total > len(self.data) or len(bytes(self.data).decode(
            self.encoding, errors='replace').splitlines()) > self.max_lines


class OutputFile:
    """A child writes to disk; the owner reads fixed chunks without pipe blocking.

    Live callbacks receive logical lines. An exceptionally long unterminated
    line is relayed in bounded fragments; the disk log retains the exact bytes.
    """
    CHUNK_BYTES = 8192

    def __init__(self, path, stack, max_bytes, max_lines, *, encoding, errors,
                 relay=None, combined_tail=None, raw_relay=None):
        self.path = Path(path)
        self.writer = stack.enter_context(self.path.open('wb', buffering=0))
        self.reader = stack.enter_context(self.path.open('rb', buffering=0))
        self.tail = OutputTail(max_bytes, max_lines, encoding)
        self.decoder = io.IncrementalNewlineDecoder(
            codecs.getincrementaldecoder(encoding)(errors=errors), translate=True)
        self.raw_relay = raw_relay
        self.relay = relay
        self.combined_tail = combined_tail
        self.pending = ''

    def drain(self):
        data = self.reader.read(self.CHUNK_BYTES)
        if not data:
            return False
        self.tail.append(data)
        if self.combined_tail is not None:
            self.combined_tail.append(data)
        if self.raw_relay is not None:
            self.raw_relay(data)
        self._relay(self.decoder.decode(data))
        return True

    def _relay(self, text):
        if self.relay is None:
            return
        self.pending += text
        while self.pending:
            end = self.pending.find('\n', 0, self.CHUNK_BYTES)
            if end >= 0:
                line, self.pending = self.pending[:end], self.pending[end + 1:]
                self.relay(line)
            elif len(self.pending) >= self.CHUNK_BYTES:
                line, self.pending = self.pending[:self.CHUNK_BYTES], self.pending[self.CHUNK_BYTES:]
                self.relay(line)
            else:
                break

    def finish(self):
        self._relay(self.decoder.decode(b'', final=True))
        if self.pending and self.relay is not None:
            self.relay(self.pending)
            self.pending = ''
