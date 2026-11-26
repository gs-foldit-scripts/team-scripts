"""Protein fragment search and full pairwise comparison. Launch this .pyw directly."""
from __future__ import annotations

import sys
sys.dont_write_bytecode = True

from dataclasses import dataclass
from functools import lru_cache
import os
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
import threading
import time
from typing import Callable
from zipfile import ZipFile

import numpy as np
from numba import njit
from Bio.Align import PairwiseAligner, substitution_matrices

VERSION = "1.1.2"
MAX_QUERY = 5000
DEFAULT_DATABASE = "ss_clean.txt"
DATABASE_SUFFIXES = {".txt", ".fasta", ".fa", ".faa"}
Progress = Callable[[str, int], None]


class Cancelled(Exception):
    pass


def check_cancel(cancel: threading.Event | None) -> None:
    if cancel is not None and cancel.is_set():
        raise Cancelled()


def normalize_query(text: str) -> str:
    """Accept one FASTA record, lowercase, whitespace and residue numbering."""
    headers = 0
    parts = []
    for line in text.splitlines():
        if line.lstrip().startswith(">"):
            headers += 1
            if headers > 1 or parts:
                raise ValueError("Enter a single sequence or FASTA record.")
            continue
        line = re.sub(r"[\s\d]", "", line).upper()
        if line:
            parts.append(line)
    sequence = "".join(parts)
    if not sequence:
        raise ValueError("Enter an amino acid sequence.")
    invalid = sorted(set(sequence) - set("ACDEFGHIKLMNPQRSTVWYBXZJUO"))
    if invalid:
        raise ValueError(f"Invalid characters: {' '.join(invalid)}. Use one-letter amino acid codes.")
    if len(sequence) > MAX_QUERY:
        raise ValueError(f"The query can contain up to {MAX_QUERY} residues.")
    return sequence


@dataclass
class Record:
    key: str
    sequence: str
    secondary: str = ""


@dataclass
class Database:
    path: Path
    signature: tuple[int, int]
    records: list[Record]
    codes: np.ndarray
    starts: np.ndarray


def file_signature(path: Path) -> tuple[int, int]:
    stat = path.stat()
    return stat.st_size, stat.st_mtime_ns


def unpack_database(path: Path, progress: Progress, cancel: threading.Event) -> Path:
    """Return the reusable text database for a ZIP, extracting it if needed."""
    if path.suffix.lower() != ".zip":
        return path
    check_cancel(cancel)
    with ZipFile(path) as archive:
        members = [entry for entry in archive.infolist()
                   if not entry.is_dir() and Path(entry.filename).suffix.lower() in DATABASE_SUFFIXES]
        if len(members) != 1:
            raise ValueError("The ZIP must contain exactly one .txt, .fasta, .fa, or .faa database file.")

        member = members[0]
        output = path.with_suffix(Path(member.filename).suffix.lower())
        if output.is_file():
            return output

        progress(f"Extracting database: {output.name}…", 0)
        with archive.open(member) as source:
            temporary = NamedTemporaryFile(dir=output.parent, prefix=f".{output.name}.",
                                           suffix=".tmp", delete=False)
            temporary_path = Path(temporary.name)
            try:
                with temporary:
                    while chunk := source.read(1024 * 1024):
                        check_cancel(cancel)
                        temporary.write(chunk)
                check_cancel(cancel)
                # Publish the completed file without overwriting one from another instance.
                if os.name == "nt":
                    temporary_path.rename(output)
                else:
                    os.link(temporary_path, output)
            except FileExistsError:
                if not output.is_file():
                    raise
            finally:
                temporary_path.unlink(missing_ok=True)
        return output


def load_database(path: Path, progress: Progress = lambda *_: None,
                  cancel: threading.Event | None = None) -> Database:
    path = Path(path).resolve()
    signature = file_signature(path)
    records: list[Record] = []
    header = ""
    parts: list[str] = []
    processed = 0

    def finish_block() -> None:
        if not header:
            return
        if header.endswith(":secstr"):
            key = header[:-7]
            if records and records[-1].key == key:
                records[-1].secondary = "".join(parts)
        else:
            key = header[:-9] if header.endswith(":sequence") else header.split()[0]
            seq = "".join("".join(parts).split()).upper()
            if seq:
                if not seq.isascii() or not seq.isalpha():
                    raise ValueError(f"Invalid sequence in record {key}.")
                records.append(Record(key, seq))

    with path.open("r", encoding="utf-8-sig", newline="") as source:
        for lineno, line in enumerate(source):
            processed += len(line)
            if lineno % 8192 == 0:
                check_cancel(cancel)
                progress(f"Reading database: {len(records):,} records", min(95, int(processed * 95 / max(1, signature[0]))))
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                finish_block()
                header, parts = line[1:].strip(), []
            elif header:
                parts.append(line)
        finish_block()
    if not records:
        raise ValueError("No FASTA or ss_clean sequence records found in the file.")
    check_cancel(cancel)
    progress("Preparing database in memory…", 97)
    lengths = np.fromiter((len(r.sequence) + 1 for r in records), dtype=np.int64, count=len(records))
    starts = np.empty(len(records) + 1, dtype=np.int64)
    starts[0] = 0
    np.cumsum(lengths, out=starts[1:])
    raw = b"\0".join(r.sequence.encode("ascii") for r in records) + b"\0"
    codes = np.frombuffer(raw, dtype=np.uint8).copy()
    np.subtract(codes, 64, out=codes, where=codes != 0)
    progress(f"Database loaded: {len(records):,} records", 100)
    return Database(path, signature, records, codes, starts)


def make_automaton(query: str):
    """Suffix automaton: a single database pass finds the longest exact block per record."""
    capacity = max(2, 2 * len(query))
    edges = np.full((capacity, 27), -1, dtype=np.int32)
    links = np.full(capacity, -1, dtype=np.int32)
    lengths = np.zeros(capacity, dtype=np.int32)
    ends = np.zeros(capacity, dtype=np.int32)
    size, last = 1, 0
    for pos, char in enumerate(query):
        code = ord(char) - 64
        current = size
        size += 1
        lengths[current], ends[current] = lengths[last] + 1, pos + 1
        previous = last
        while previous >= 0 and edges[previous, code] < 0:
            edges[previous, code] = current
            previous = int(links[previous])
        if previous < 0:
            links[current] = 0
        else:
            target = int(edges[previous, code])
            if lengths[previous] + 1 == lengths[target]:
                links[current] = target
            else:
                clone = size
                size += 1
                edges[clone] = edges[target]
                lengths[clone] = lengths[previous] + 1
                links[clone], ends[clone] = links[target], ends[target]
                while previous >= 0 and edges[previous, code] == target:
                    edges[previous, code] = clone
                    previous = int(links[previous])
                links[target] = links[current] = clone
        last = current
    return edges[:size], links[:size], lengths[:size], ends[:size]


@njit(cache=False, nogil=True)
def _scan(codes, starts, first, stop, edges, links, lengths, ends, seeds, seed_length, output):
    mask = (1 << (5 * seed_length)) - 1
    for record_index in range(first, stop):
        state, matched, best, query_end, target_end, seed_count, rolling = 0, 0, 0, 0, 0, 0, 0
        start = starts[record_index]
        for i in range(start, starts[record_index + 1] - 1):
            char = codes[i]
            rolling = ((rolling << 5) | char) & mask
            if i - start + 1 >= seed_length and seeds[rolling]:
                seed_count += 1
            while state > 0 and edges[state, char] < 0:
                state = links[state]
                matched = min(matched, lengths[state])
            following = edges[state, char]
            if following >= 0:
                state = following
                matched += 1
            else:
                state, matched = 0, 0
            if matched > best:
                best, query_end, target_end = matched, ends[state], i - start + 1
        output[record_index, 0] = best
        output[record_index, 1] = query_end
        output[record_index, 2] = target_end
        output[record_index, 3] = seed_count


@dataclass
class Hit:
    record_index: int
    key: str
    query_start: int
    query_end: int
    target_start: int
    target_end: int
    query_aligned: str
    target_aligned: str
    secondary_aligned: str
    score: float
    longest_exact: int

    @property
    def matches(self) -> int:
        return sum(a == b and a != "-" for a, b in zip(self.query_aligned, self.target_aligned))

    @property
    def identity(self) -> float:
        return 100 * self.matches / max(1, len(self.query_aligned))

    @property
    def substitutions(self) -> int:
        return sum(a != b and a != "-" and b != "-" for a, b in zip(self.query_aligned, self.target_aligned))

    @property
    def gaps(self) -> int:
        return self.query_aligned.count("-") + self.target_aligned.count("-")


@dataclass
class SearchResult:
    query: str
    mode: str
    hits: list[Hit]
    scanned: int
    refined: int
    qualifying: int
    elapsed: float


def _exact_hit(db: Database, query: str, index: int, row) -> Hit:
    length, qe, te = map(int, row[:3])
    record = db.records[index]
    return Hit(index, record.key, qe - length, qe, te - length, te,
               query[qe-length:qe], record.sequence[te-length:te],
               record.secondary[te-length:te].ljust(length), float(length), length)


def _record_alignment(record: Record, query: str, index: int, alignment, longest: int) -> Hit:
    coordinates = alignment.coordinates
    qparts, tparts, sparts = [], [], []
    for j in range(coordinates.shape[1] - 1):
        qs, qe = map(int, coordinates[0, j:j+2])
        ts, te = map(int, coordinates[1, j:j+2])
        width = max(qe - qs, te - ts)
        qparts.append(query[qs:qe] if qe > qs else "-" * width)
        tparts.append(record.sequence[ts:te] if te > ts else "-" * width)
        sparts.append(record.secondary[ts:te].ljust(width) if te > ts else "-" * width)
    return Hit(index, record.key, int(coordinates[0, 0]), int(coordinates[0, -1]),
               int(coordinates[1, 0]), int(coordinates[1, -1]), "".join(qparts),
               "".join(tparts), "".join(sparts), float(alignment.score), longest)


def _aligned_hit(db: Database, query: str, index: int, alignment, longest: int) -> Hit:
    return _record_alignment(db.records[index], query, index, alignment, longest)


def search(db: Database, text: str, mode: str = "smart", min_length: int = 12,
           limit: int = 50, min_identity: float = 70, candidate_limit: int = 500,
           progress: Progress = lambda *_: None, cancel: threading.Event | None = None) -> SearchResult:
    started = time.perf_counter()
    query = normalize_query(text)
    if mode not in ("exact", "smart"):
        raise ValueError("Unknown search mode.")
    if not 1 <= min_length <= len(query):
        raise ValueError("Minimum length must be between 1 and the query length.")
    if limit < 1 or candidate_limit < limit or not 0 <= min_identity <= 100:
        raise ValueError("Invalid search settings.")
    check_cancel(cancel)
    progress("Preparing search. The first search may take a few seconds…", 0)
    automaton = make_automaton(query)
    seed_length = min(4, min_length, len(query))
    seeds = np.zeros(1 << (5 * seed_length), dtype=np.bool_)
    for i in range(len(query) - seed_length + 1):
        code = 0
        for char in query[i:i+seed_length]:
            code = (code << 5) | (ord(char) - 64)
        seeds[code] = True
    count = len(db.records)
    stats = np.zeros((count, 4), dtype=np.int32)
    for first in range(0, count, 4096):
        check_cancel(cancel)
        stop = min(count, first + 4096)
        _scan(db.codes, db.starts, first, stop, *automaton, seeds, seed_length, stats)
        progress(f"Scanning database: {stop:,} / {count:,}", int(65 * stop / count))
    check_cancel(cancel)
    # Stable sorting gives reproducible ties in original database order.
    exact_order = np.argsort(-stats[:, 0], kind="stable")
    refined = 0
    if mode == "exact":
        indices = exact_order[stats[exact_order, 0] >= min_length]
        qualifying = len(indices)
        hits = [_exact_hit(db, query, int(i), stats[i]) for i in indices[:limit]]
    else:
        progress("Selecting candidates for local alignment…", 66)
        seed_order = np.argsort(-stats[:, 3], kind="stable")
        # Half by longest exact block, half by number of short shared words.
        # This also admits sequences with scattered substitutions and indels.
        indices = []
        seen = set()
        for a, b in zip(exact_order, seed_order):
            for value in (a, b):
                i = int(value)
                if i not in seen and stats[i, 0] >= seed_length:
                    seen.add(i)
                    indices.append(i)
                    if len(indices) == candidate_limit:
                        break
            if len(indices) == candidate_limit:
                break
        aligner = PairwiseAligner(mode="local", match_score=2, mismatch_score=-2,
                                  open_gap_score=-4, extend_gap_score=-1)
        hits = []
        for position, i in enumerate(indices):
            check_cancel(cancel)
            record = db.records[i]
            alignments = aligner.align(query, record.sequence)
            alignment = next(iter(alignments), None)
            if alignment is not None:
                hit = _aligned_hit(db, query, i, alignment, int(stats[i, 0]))
                # Length is measured in actual residues on both sides, not gap columns.
                span = min(hit.query_end - hit.query_start, hit.target_end - hit.target_start)
                if span >= min_length and hit.identity >= min_identity:
                    hits.append(hit)
            refined += 1
            progress(f"Aligning candidates: {refined} / {len(indices)}", 66 + int(34 * refined / max(1, len(indices))))
        hits.sort(key=lambda h: (-h.score, -h.matches, -h.longest_exact, h.record_index))
        qualifying = len(hits)
        hits = hits[:limit]
    check_cancel(cancel)
    progress("Search complete", 100)
    return SearchResult(query, mode, hits, count, refined, qualifying, time.perf_counter() - started)


def format_hit(hit: Hit, record: Record, width: int = 80, query_length: int | None = None) -> str:
    lines = [f"{hit.key}  |  Record length: {len(record.sequence)}",
             f"Query: {hit.query_start+1}–{hit.query_end}  |  Database: {hit.target_start+1}–{hit.target_end}",
             f"Matches: {hit.matches} / {len(hit.query_aligned)} ({hit.identity:.1f}%)  |  "
             f"Substitutions: {hit.substitutions}  |  Gap residues: {hit.gaps}  |  Score: {hit.score:g}",
             ]
    if query_length:
        lines.append(f"Query coverage: {100*(hit.query_end-hit.query_start)/query_length:.1f}%  |  "
                     f"Record coverage: {100*(hit.target_end-hit.target_start)/len(record.sequence):.1f}%")
    lines.extend(["", "Q = query, DB = database sequence, SS = database record's secondary structure.",
                  "| = exact match, . = substitution, - = gap.", ""])
    return "\n".join(lines + alignment_lines(hit, width))


def alignment_lines(hit: Hit, width: int = 80, matrix=None) -> list[str]:
    lines = []
    qp, tp = hit.query_start + 1, hit.target_start + 1
    for offset in range(0, len(hit.query_aligned), width):
        q = hit.query_aligned[offset:offset+width]
        t = hit.target_aligned[offset:offset+width]
        s = hit.secondary_aligned[offset:offset+width]
        markers = "".join("|" if a == b else " " if "-" in (a, b)
                          else "+" if matrix is not None and matrix[a, b] > 0 else "." for a, b in zip(q, t))
        qn, tn = len(q.replace("-", "")), len(t.replace("-", ""))
        lines.extend([f"Q  {qp:5}  {q}  {qp+qn-1 if qn else '-'}", f"          {markers}",
                      f"DB {tp:5}  {t}  {tp+tn-1 if tn else '-'}", f"SS        {s}", ""])
        qp += qn
        tp += tn
    return lines


PAIR_MODES = {"overlap": "Overlap (free end gaps)",
              "local": "Local (best-matching region)",
              "global": "Global (penalized end gaps)"}


@lru_cache(maxsize=2)
def protein_matrix(name: str):
    if name not in ("BLOSUM62", "BLOSUM45"):
        raise ValueError("Unknown substitution matrix.")
    original = substitution_matrices.load(name)
    alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    matrix = substitution_matrices.Array(alphabet=alphabet, dims=2)
    for a in alphabet:
        for b in alphabet:
            matrix[a, b] = original[a if a in original.alphabet else "X", b if b in original.alphabet else "X"]
    return matrix


@dataclass
class PairAnalysis:
    query: str
    record: Record
    mode: str
    matrix_name: str
    gap_open: float
    gap_extend: float
    full_hit: Hit | None
    region: Hit | None
    positives: int
    elapsed: float

    @property
    def query_coverage(self) -> float:
        return 100 * (self.region.query_end-self.region.query_start) / len(self.query) if self.region else 0

    @property
    def target_coverage(self) -> float:
        return 100 * (self.region.target_end-self.region.target_start) / len(self.record.sequence) if self.region else 0


def compare_pair(text: str, record: Record, mode: str = "overlap", matrix_name: str = "BLOSUM62",
                 gap_open: float = 10, gap_extend: float = 0.5, record_index: int = -1,
                 longest_exact: int = 0, cancel: threading.Event | None = None) -> PairAnalysis:
    """Align the entire selected pair, without database search filters or seed selection."""
    started = time.perf_counter()
    query = normalize_query(text)
    if mode not in PAIR_MODES or gap_open <= 0 or gap_extend <= 0:
        raise ValueError("Invalid comparison settings.")
    if not record.sequence or not record.sequence.isascii() or not record.sequence.isalpha() or not record.sequence.isupper():
        raise ValueError("Invalid sequence in the database record.")
    check_cancel(cancel)
    matrix = protein_matrix(matrix_name)
    aligner = PairwiseAligner(mode="local" if mode == "local" else "global", substitution_matrix=matrix,
                              open_gap_score=-gap_open, extend_gap_score=-gap_extend)
    if mode == "overlap":
        aligner.end_gap_score = 0
    alignment = next(iter(aligner.align(query, record.sequence)), None)
    check_cancel(cancel)
    full = region = None
    positives = 0
    if alignment is not None:
        full = _record_alignment(record, query, record_index, alignment, longest_exact)
        paired = [i for i, (a, b) in enumerate(zip(full.query_aligned, full.target_aligned)) if a != "-" and b != "-"]
        if paired:
            left, right = paired[0], paired[-1] + 1
            qs = full.query_start + len(full.query_aligned[:left].replace("-", ""))
            ts = full.target_start + len(full.target_aligned[:left].replace("-", ""))
            q, t = full.query_aligned[left:right], full.target_aligned[left:right]
            region = Hit(record_index, record.key, qs, qs+len(q.replace("-", "")),
                         ts, ts+len(t.replace("-", "")), q, t, full.secondary_aligned[left:right],
                         full.score, longest_exact)
            positives = sum(a != "-" and b != "-" and (a == b or matrix[a, b] > 0) for a, b in zip(q, t))
    return PairAnalysis(query, record, mode, matrix_name, gap_open, gap_extend, full, region,
                        positives, time.perf_counter()-started)


def format_pair(analysis: PairAnalysis, width: int = 80) -> str:
    a = analysis
    lines = [f"Pairwise comparison · {a.record.key}",
             f"{PAIR_MODES[a.mode]} · {a.matrix_name} · Gap open / extend: {a.gap_open:g} / {a.gap_extend:g}",
             f"Sequence lengths: Q {len(a.query)}, DB {len(a.record.sequence)} · Time: {a.elapsed:.3f} s"]
    h = a.region
    if h is None:
        return "\n".join(lines + ["", "No aligned region found. Try local or global alignment."])
    lines.extend([
        f"Query region: {h.query_start+1}–{h.query_end} · Coverage: {a.query_coverage:.1f}%",
        f"Database region: {h.target_start+1}–{h.target_end} · Coverage: {a.target_coverage:.1f}%",
        f"Exact matches: {h.matches} / {len(h.query_aligned)} ({h.identity:.1f}%)",
        f"Matches + positive-scoring substitutions: {a.positives} / {len(h.query_aligned)} "
        f"({100*a.positives/len(h.query_aligned):.1f}%)",
        f"Substitutions: {h.substitutions} · Internal gap residues: {h.gaps} · Score: {h.score:g}",
        f"Flanking residues: Q {h.query_start} left / {len(a.query)-h.query_end} right, "
        f"DB {h.target_start} left / {len(a.record.sequence)-h.target_end} right.",
        "Identity and positive-match percentages are calculated over the aligned region, excluding flanking residues.",
        "", "Q = query, DB = database sequence, SS = database record's secondary structure.",
        "| = exact match, + = positive-scoring substitution, . = other substitution, - = gap.",
        "Overlap and global alignments shown below include flanking residues.", ""])
    if set(a.query + a.record.sequence) & set("JUO"):
        lines.insert(3, "J, U and O are scored as X and keep their original codes in the alignment.")
    return "\n".join(lines + alignment_lines(a.full_hit, width, protein_matrix(a.matrix_name)))


import csv
from pathlib import Path
import sys
import threading
import time
import traceback

from PySide6.QtCore import Qt, QThread, Signal, QUrl, QTimer
from PySide6.QtGui import QDesktopServices, QFont, QColor, QPalette, QTextCharFormat, QTextCursor
from PySide6.QtWidgets import (
    QApplication, QAbstractItemView, QComboBox, QDoubleSpinBox, QFileDialog, QDialog,
    QHBoxLayout, QHeaderView, QLabel, QLineEdit, QMainWindow,
    QMessageBox, QPlainTextEdit, QProgressBar, QPushButton, QSpinBox,
    QSplitter, QTableWidget, QTableWidgetItem, QTextEdit, QVBoxLayout, QWidget,
)

HERE = Path(__file__).resolve().parent


APP_STYLE = """
    QMainWindow, QDialog { background: #f4f6f8; }
    QWidget { color: #182c3f; font-family: 'Segoe UI'; font-size: 10pt; }
    QLabel#heading { font-size: 19pt; font-weight: 600; padding-bottom: 4px; }
    QLabel#muted { color: #5d6d7b; font-size: 9pt; }
    QLabel#metric { font-size: 11pt; font-weight: 600; padding: 5px 0; }
    QLineEdit, QPlainTextEdit, QTextEdit, QTableWidget {
        background: #ffffff; color: #182c3f; border: 1px solid #ced6df; border-radius: 4px;
        selection-background-color: #d0e7f5; selection-color: #182c3f;
    }
    QPlainTextEdit, QTextEdit { font-family: Consolas; }
    QLineEdit { padding: 4px; }
    QComboBox, QAbstractSpinBox { background: #ffffff; color: #182c3f;
        selection-background-color: #d0e7f5; selection-color: #182c3f; }
    QComboBox QAbstractItemView { background: #ffffff; color: #182c3f;
        selection-background-color: #d0e7f5; selection-color: #182c3f; }
    QComboBox:disabled, QAbstractSpinBox:disabled, QLineEdit:disabled {
        background: #edf0f3; color: #77838e;
    }
    QPushButton { padding: 7px 12px; border: 1px solid #c3cdd7; border-radius: 4px; background: #ffffff; }
    QPushButton:hover { background: #e7edf3; }
    QPushButton#primary { background: #155e88; color: #ffffff; border-color: #155e88; font-weight: 600; }
    QPushButton:disabled { color: #77838e; background: #edf0f3; border-color: #ced6df; }
    QPushButton#primary:disabled { color: #77838e; background: #edf0f3; border-color: #ced6df; }
    QHeaderView::section { background: #e7edf3; color: #182c3f; padding: 7px 4px;
        border: none; border-bottom: 1px solid #cdd6e0; }
    QTableWidget { alternate-background-color: #f3f6f9; selection-background-color: #d0e7f5; selection-color: #18334b; }
    QProgressBar { border: 1px solid #ced6df; border-radius: 4px; background: #ffffff;
        color: #182c3f; text-align: center; height: 16px; }
    QProgressBar::chunk { background: #74b7c3; }
    QToolTip { color: #182c3f; background: #ffffff; border: 1px solid #ced6df; }
"""


def configure_app(app):
    """A complete light palette also covers native Fusion spin boxes and popup menus."""
    app.setStyle("Fusion")
    if hasattr(app.styleHints(), "setColorScheme"):
        app.styleHints().setColorScheme(Qt.ColorScheme.Light)
    palette = QPalette()
    colors = {"Window": "#f4f6f8", "WindowText": "#182c3f", "Base": "#ffffff",
              "AlternateBase": "#f3f6f9", "Text": "#182c3f", "Button": "#ffffff",
              "ButtonText": "#182c3f", "BrightText": "#ffffff", "Highlight": "#d0e7f5",
              "HighlightedText": "#18334b", "ToolTipBase": "#ffffff", "ToolTipText": "#182c3f",
              "PlaceholderText": "#77838e", "Light": "#ffffff", "Midlight": "#e7edf3",
              "Mid": "#c3cdd7", "Dark": "#657687", "Shadow": "#455463", "Link": "#155e88"}
    for group in (QPalette.ColorGroup.Active, QPalette.ColorGroup.Inactive, QPalette.ColorGroup.Disabled):
        for name, color in colors.items():
            if group == QPalette.ColorGroup.Disabled and name in ("Text", "ButtonText", "WindowText"):
                color = "#77838e"
            palette.setColor(group, getattr(QPalette.ColorRole, name), QColor(color))
    app.setPalette(palette)
    app.setStyleSheet(APP_STYLE)


def set_alignment_text(widget, text):
    widget.setPlainText(text)
    block = widget.document().firstBlock()
    while block.isValid():
        if block.text().startswith("Q  "):
            marker_block = block.next()
            target_block = marker_block.next()
            if target_block.isValid() and target_block.text().startswith("DB "):
                q = block.text()[10:].split()[0]
                t = target_block.text()[10:].split()[0]
                markers = marker_block.text()[10:]
                for i, (a, b) in enumerate(zip(q, t)):
                    color = "#fff0c2" if "-" in (a, b) else None if a == b else (
                        "#ddf1e7" if i < len(markers) and markers[i] == "+" else "#ffe3e3")
                    if color:
                        style = QTextCharFormat()
                        style.setBackground(QColor(color))
                        for line in (block, target_block):
                            cursor = QTextCursor(line)
                            cursor.setPosition(line.position() + 10 + i)
                            cursor.movePosition(QTextCursor.MoveOperation.NextCharacter, QTextCursor.MoveMode.KeepAnchor)
                            cursor.setCharFormat(style)
        block = block.next()
    widget.moveCursor(QTextCursor.MoveOperation.Start)


class PairWorker(QThread):
    completed = Signal(object)
    failed = Signal(str)

    def __init__(self, query, record, options):
        super().__init__()
        self.query, self.record, self.options = query, record, options
        self.cancel_event = threading.Event()

    def run(self):
        try:
            result = compare_pair(self.query, self.record, cancel=self.cancel_event, **self.options)
            self.completed.emit(result)
        except Cancelled:
            pass
        except Exception as error:
            self.failed.emit(f"{type(error).__name__}: {error}")


class PairDialog(QDialog):
    def __init__(self, query, record, hit, parent=None):
        super().__init__(parent)
        self.query, self.record, self.original_hit = query, record, hit
        self.worker = None
        self.analysis = None
        self.closing = False
        self.setWindowTitle(f"Pairwise comparison · {record.key}")
        self.resize(1120, 840)
        self.setMinimumSize(860, 640)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(18, 16, 18, 16)
        heading = QLabel(f"Full query ↔ {record.key}")
        heading.setObjectName("heading")
        layout.addWidget(heading)
        note = QLabel(f"Last query: {len(query)} residues · Selected record: {len(record.sequence)} residues. "
                      "This comparison aligns both full sequences independently of the database search filters.")
        note.setWordWrap(True)
        layout.addWidget(note)
        options = QHBoxLayout()
        self.mode = QComboBox()
        for value, name in PAIR_MODES.items():
            self.mode.addItem(name, value)
        self.matrix = QComboBox()
        self.matrix.addItems(["BLOSUM62", "BLOSUM45"])
        self.matrix.setToolTip("The matrix scores amino acid substitutions. Try BLOSUM45 for more divergent sequences.")
        self.gaps = QComboBox()
        self.gaps.addItem("Standard gap penalties", (10.0, 0.5))
        self.gaps.addItem("Lower gap penalties", (6.0, 0.5))
        self.gaps.setToolTip("Gap open / extend penalties are 10 / 0.5 or 6 / 0.5. A lower opening penalty favors more gaps.")
        self.run_button = QPushButton("Recalculate")
        self.run_button.clicked.connect(self.start_analysis)
        for control in (self.mode, self.matrix, self.gaps, self.run_button):
            options.addWidget(control)
        layout.addLayout(options)
        self.summary = QLabel("Preparing comparison…")
        self.summary.setObjectName("metric")
        self.summary.setWordWrap(True)
        layout.addWidget(self.summary)
        self.progress = QProgressBar()
        self.progress.setRange(0, 0)
        self.progress.setTextVisible(False)
        layout.addWidget(self.progress)
        self.details = QTextEdit()
        self.details.setReadOnly(True)
        self.details.setLineWrapMode(QTextEdit.LineWrapMode.NoWrap)
        self.details.setFont(QFont("Consolas", 10))
        layout.addWidget(self.details, 1)
        buttons = QHBoxLayout()
        self.copy = QPushButton("Copy report")
        self.copy.clicked.connect(lambda: QApplication.clipboard().setText(self.details.toPlainText()))
        self.save = QPushButton("Save report…")
        self.save.clicked.connect(self.save_report)
        self.copy.setEnabled(False)
        self.save.setEnabled(False)
        buttons.addWidget(self.copy)
        buttons.addWidget(self.save)
        buttons.addStretch()
        close = QPushButton("Close")
        close.clicked.connect(self.reject)
        buttons.addWidget(close)
        layout.addLayout(buttons)
        QTimer.singleShot(0, self.start_analysis)

    def start_analysis(self):
        if self.worker is not None or self.closing:
            return
        gap_open, gap_extend = self.gaps.currentData()
        options = dict(mode=self.mode.currentData(), matrix_name=self.matrix.currentText(),
                       gap_open=gap_open, gap_extend=gap_extend, record_index=self.original_hit.record_index,
                       longest_exact=self.original_hit.longest_exact)
        self.worker = PairWorker(self.query, self.record, options)
        self.worker.completed.connect(self.on_completed)
        self.worker.failed.connect(self.on_failed)
        self.worker.finished.connect(self.on_finished)
        for control in (self.mode, self.matrix, self.gaps, self.run_button):
            control.setEnabled(False)
        self.summary.setText("Aligning the selected sequences…")
        self.progress.show()
        self.worker.start()

    def on_completed(self, analysis):
        if self.closing:
            return
        self.analysis = analysis
        h = analysis.region
        if h is None:
            self.summary.setText("No aligned region found.")
        else:
            self.summary.setText(f"Coverage: Q {analysis.query_coverage:.1f}% · DB {analysis.target_coverage:.1f}%  |  "
                                 f"Identity: {h.identity:.1f}% · Positives: {100*analysis.positives/len(h.query_aligned):.1f}%")
        set_alignment_text(self.details, format_pair(analysis))
        self.copy.setEnabled(True)
        self.save.setEnabled(True)

    def on_failed(self, message):
        self.summary.setText("Comparison failed.")
        if not self.closing:
            QMessageBox.warning(self, "Comparison failed", message)

    def on_finished(self):
        self.worker.deleteLater()
        self.worker = None
        self.progress.hide()
        for control in (self.mode, self.matrix, self.gaps, self.run_button):
            control.setEnabled(True)
        if self.closing:
            super().reject()

    def save_report(self):
        name = f"comparison_{self.record.key.replace(':', '_')}.txt"
        path, _ = QFileDialog.getSaveFileName(self, "Save comparison", str(HERE / name), "Text files (*.txt)")
        if path:
            try:
                Path(path).write_text(self.details.toPlainText(), encoding="utf-8-sig")
            except OSError as error:
                QMessageBox.warning(self, "Save failed", str(error))

    def reject(self):
        self.closing = True
        if self.worker is not None:
            self.worker.cancel_event.set()
            self.summary.setText("Waiting for the current alignment to finish…")
        else:
            super().reject()

    def closeEvent(self, event):
        self.closing = True
        if self.worker is not None:
            self.reject()
            event.ignore()
        else:
            event.accept()


class SearchWorker(QThread):
    progress = Signal(str, int)
    completed = Signal(object, object, float)
    failed = Signal(str)
    stopped = Signal()

    def __init__(self, path: Path, database: Database | None, query: str, options: dict):
        super().__init__()
        self.path, self.database, self.query, self.options = path, database, query, options
        self.cancel_event = threading.Event()

    def run(self):
        started = time.perf_counter()
        try:
            path = unpack_database(self.path, self.progress.emit, self.cancel_event)
            if self.database is None or self.database.path != path or self.database.signature != file_signature(path):
                self.database = load_database(path, self.progress.emit, self.cancel_event)
            result = search(self.database, self.query, progress=self.progress.emit,
                            cancel=self.cancel_event, **self.options)
            self.completed.emit(self.database, result, time.perf_counter() - started)
        except Cancelled:
            self.stopped.emit()
        except Exception as error:
            self.failed.emit(f"{type(error).__name__}: {error}")


class NumberItem(QTableWidgetItem):
    def __init__(self, text: str, value: float):
        super().__init__(text)
        self.value = value
        self.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)

    def __lt__(self, other):
        if isinstance(other, NumberItem):
            return self.value < other.value
        return super().__lt__(other)


class Window(QMainWindow):
    def __init__(self):
        super().__init__()
        self.database: Database | None = None
        self.cache_database: Database | None = None
        self.result: SearchResult | None = None
        self.worker: SearchWorker | None = None
        self.setWindowTitle(f"Protein Fragment Search · {VERSION}")
        self.resize(1180, 900)
        self.setMinimumSize(900, 680)
        body = QWidget()
        self.setCentralWidget(body)
        layout = QVBoxLayout(body)
        layout.setContentsMargins(20, 16, 20, 16)
        layout.setSpacing(10)
        heading = QLabel("Protein Fragment Search")
        heading.setObjectName("heading")
        layout.addWidget(heading)

        dbrow = QHBoxLayout()
        dbrow.addWidget(QLabel("Database"))
        self.path = QLineEdit(DEFAULT_DATABASE)
        self.path.setToolTip("Relative paths are resolved from the script folder. "
                             "Use ss_clean.zip there to extract the default database on first search.")
        self.browse = QPushButton("Browse…")
        self.browse.clicked.connect(self.choose_database)
        dbrow.addWidget(self.path, 1)
        dbrow.addWidget(self.browse)
        layout.addLayout(dbrow)
        input_heading = QHBoxLayout()
        input_heading.addWidget(QLabel("Amino acid sequence (one-letter codes or a single FASTA record)"))
        input_heading.addStretch()
        self.length_label = QLabel("0 residues")
        input_heading.addWidget(self.length_label)
        layout.addLayout(input_heading)
        self.query = QPlainTextEdit()
        self.query.setPlaceholderText("Paste a sequence, e.g. MVLSEGEWQLVLHVWAKVEADVAGHGQDILIRL…")
        self.query.setFont(QFont("Consolas", 11))
        self.query.setFixedHeight(105)
        self.query.textChanged.connect(self.update_length)
        self.query.setToolTip("Letter case, whitespace and residue numbers are ignored. X/B/Z/J/U/O are treated as literal codes.")
        layout.addWidget(self.query)

        options = QHBoxLayout()
        self.mode = QComboBox()
        self.mode.addItem("Allow substitutions and gaps", "smart")
        self.mode.addItem("Exact matches only", "exact")
        self.mode.currentIndexChanged.connect(self.mode_changed)
        options.addWidget(self.mode)
        options.addWidget(QLabel("Min. length"))
        self.min_length = QSpinBox()
        self.min_length.setRange(1, 5000)
        self.min_length.setValue(12)
        self.min_length.setToolTip("Minimum number of residues required in each sequence's aligned region, excluding gaps.")
        options.addWidget(self.min_length)
        options.addWidget(QLabel("Identity ≥"))
        self.identity = QDoubleSpinBox()
        self.identity.setRange(0, 100)
        self.identity.setValue(70)
        self.identity.setDecimals(0)
        self.identity.setSuffix(" %")
        self.identity.setToolTip("Percentage of alignment columns with exact matches, counting gap columns in the total.")
        options.addWidget(self.identity)
        options.addWidget(QLabel("Candidates"))
        self.candidates = QSpinBox()
        self.candidates.setRange(100, 5000)
        self.candidates.setSingleStep(100)
        self.candidates.setValue(500)
        self.candidates.setToolTip("Aligning more candidates can recover more matches and takes longer.")
        options.addWidget(self.candidates)
        options.addWidget(QLabel("Max. results"))
        self.limit = QSpinBox()
        self.limit.setRange(1, 500)
        self.limit.setValue(50)
        options.addWidget(self.limit)
        options.addStretch()
        layout.addLayout(options)
        self.mode_note = QLabel()
        self.mode_note.setWordWrap(True)
        self.mode_note.setObjectName("muted")
        layout.addWidget(self.mode_note)

        actions = QHBoxLayout()
        self.find = QPushButton("Find matches")
        self.find.setObjectName("primary")
        self.find.clicked.connect(self.start_search)
        self.cancel = QPushButton("Cancel")
        self.cancel.setEnabled(False)
        self.cancel.clicked.connect(self.cancel_search)
        self.progress = QProgressBar()
        self.progress.setRange(0, 100)
        self.progress.setValue(0)
        actions.addWidget(self.find)
        actions.addWidget(self.cancel)
        actions.addWidget(self.progress, 1)
        layout.addLayout(actions)
        self.status = QLabel("The database is loaded on the first search and kept in memory.")
        self.status.setWordWrap(True)
        layout.addWidget(self.status)

        splitter = QSplitter(Qt.Orientation.Vertical)
        self.table = QTableWidget(0, 9)
        self.table.setHorizontalHeaderLabels(["PDB:chain", "Q length", "DB length", "Matches", "Identity (%)",
                                             "Q positions", "DB positions", "Exact block", "Score"])
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.table.itemSelectionChanged.connect(self.show_selected)
        self.table.cellDoubleClicked.connect(lambda *_: self.open_rcsb())
        self.table.setMinimumHeight(160)
        splitter.addWidget(self.table)
        self.details = QTextEdit()
        self.details.setReadOnly(True)
        self.details.setLineWrapMode(QTextEdit.LineWrapMode.NoWrap)
        self.details.setFont(QFont("Consolas", 10))
        self.details.setPlaceholderText("Select a result to view its alignment and secondary structure.")
        splitter.addWidget(self.details)
        splitter.setSizes([270, 250])
        layout.addWidget(splitter, 1)
        bottom = QHBoxLayout()
        self.open_button = QPushButton("Open in RCSB")
        self.open_button.clicked.connect(self.open_rcsb)
        self.compare_button = QPushButton("Compare full sequences…")
        self.compare_button.setObjectName("primary")
        self.compare_button.setToolTip("Align the full query from the last search with the full selected database sequence.")
        self.compare_button.clicked.connect(self.open_comparison)
        self.copy_button = QPushButton("Copy alignment")
        self.copy_button.clicked.connect(lambda: QApplication.clipboard().setText(self.details.toPlainText()))
        self.export_button = QPushButton("Save CSV…")
        self.export_button.clicked.connect(self.export_csv)
        for button in (self.compare_button, self.open_button, self.copy_button, self.export_button):
            button.setEnabled(False)
            bottom.addWidget(button)
        bottom.addStretch()
        bottom.addWidget(QLabel("1-based positions"))
        layout.addLayout(bottom)
        self.mode_changed()

    def update_length(self):
        try:
            count = len(normalize_query(self.query.toPlainText()))
            self.length_label.setText("1 residue" if count == 1 else f"{count:,} residues")
        except ValueError:
            self.length_label.setText("Check input" if self.query.toPlainText().strip() else "0 residues")

    def mode_changed(self):
        smart = self.mode.currentData() == "smart"
        self.identity.setEnabled(smart)
        self.candidates.setEnabled(smart)
        self.mode_note.setText(
            "Scans the full database, selects candidates by exact blocks and short shared fragments, then aligns them locally. "
            "Results are ranked by score. Candidate selection can miss weak matches."
            if smart else "Finds the longest contiguous exact match in each database record and ranks results by match length.")

    def database_path(self) -> Path:
        """Resolve relative paths from the directory containing this script."""
        path = (HERE / Path(self.path.text().strip()).expanduser()).resolve()
        if path == HERE / DEFAULT_DATABASE and not path.is_file():
            archive = path.with_suffix(".zip")
            if archive.is_file():
                return archive
        return path

    def choose_database(self):
        try:
            initial_path = self.database_path()
        except (ValueError, OSError, RuntimeError):
            initial_path = HERE
        path, _ = QFileDialog.getOpenFileName(self, "Select database", str(initial_path),
                                              "Sequence files and ZIP (*.txt *.fasta *.fa *.faa *.zip);;All files (*)")
        if path:
            self.path.setText(path)

    def set_busy(self, busy: bool):
        for control in (self.path, self.browse, self.query, self.mode, self.min_length, self.identity,
                        self.candidates, self.limit, self.find):
            control.setEnabled(not busy)
        if not busy:
            self.mode_changed()
        self.cancel.setEnabled(busy)
        self.compare_button.setEnabled(not busy and self.selected_hit() is not None)

    def start_search(self):
        if self.worker is not None:
            return
        try:
            query = normalize_query(self.query.toPlainText())
            if self.min_length.value() > len(query):
                raise ValueError("Minimum length exceeds the query length.")
            path = self.database_path()
            if not path.is_file():
                raise ValueError("Database file not found. Select an existing file.")
        except (ValueError, OSError, RuntimeError) as error:
            QMessageBox.warning(self, "Check search settings", str(error))
            return
        options = dict(mode=self.mode.currentData(), min_length=self.min_length.value(),
                       min_identity=self.identity.value(), limit=self.limit.value(),
                       candidate_limit=max(self.limit.value(), self.candidates.value()))
        self.set_busy(True)
        self.progress.setValue(0)
        self.worker = SearchWorker(path, self.cache_database, query, options)
        self.worker.progress.connect(self.on_progress)
        self.worker.completed.connect(self.on_completed)
        self.worker.failed.connect(self.on_failed)
        self.worker.stopped.connect(lambda: self.status.setText("Search canceled. Previous results are still available."))
        self.worker.finished.connect(self.on_finished)
        self.worker.start()

    def on_progress(self, message, percent):
        self.status.setText(message)
        self.progress.setValue(percent)

    def cancel_search(self):
        if self.worker:
            self.worker.cancel_event.set()
            self.cancel.setEnabled(False)
            self.status.setText("Stopping after the current block…")

    def on_completed(self, database, result, total):
        self.database, self.result = database, result
        self.table.blockSignals(True)
        self.table.setSortingEnabled(False)
        self.table.setRowCount(len(result.hits))
        for row, hit in enumerate(result.hits):
            item = QTableWidgetItem(hit.key)
            item.setData(Qt.ItemDataRole.UserRole, row)
            self.table.setItem(row, 0, item)
            values = [(str(hit.query_end-hit.query_start), hit.query_end-hit.query_start),
                      (str(hit.target_end-hit.target_start), hit.target_end-hit.target_start),
                      (str(hit.matches), hit.matches), (f"{hit.identity:.1f}", hit.identity),
                      (f"{hit.query_start+1}–{hit.query_end}", hit.query_start),
                      (f"{hit.target_start+1}–{hit.target_end}", hit.target_start),
                      (str(hit.longest_exact), hit.longest_exact), (f"{hit.score:g}", hit.score)]
            for col, (text, number) in enumerate(values, 1):
                self.table.setItem(row, col, NumberItem(text, number))
        # Insertion order is already the search ranking; preserve it until a header is clicked.
        self.table.horizontalHeader().setSortIndicator(-1, Qt.SortOrder.AscendingOrder)
        self.table.setSortingEnabled(True)
        self.table.blockSignals(False)
        note = f" · Candidates aligned: {result.refined}" if result.mode == "smart" else ""
        self.status.setText(f"Showing {len(result.hits)} of {result.qualifying} hits · Records scanned: {result.scanned:,}"
                            f"{note} · Search: {result.elapsed:.2f} s · Total including loading: {total:.2f} s")
        self.export_button.setEnabled(bool(result.hits))
        if result.hits:
            self.table.selectRow(0)
            self.show_selected()
        else:
            self.details.setPlainText("No matches for these settings. Try lowering the minimum length or identity threshold.")
            self.open_button.setEnabled(False)
            self.compare_button.setEnabled(False)
            self.copy_button.setEnabled(False)

    def selected_hit(self):
        row = self.table.currentRow()
        if row < 0 or self.result is None or self.table.item(row, 0) is None:
            return None
        index = self.table.item(row, 0).data(Qt.ItemDataRole.UserRole)
        return self.result.hits[index] if isinstance(index, int) and 0 <= index < len(self.result.hits) else None

    def show_selected(self):
        hit = self.selected_hit()
        if hit is None or self.database is None:
            return
        text = format_hit(hit, self.database.records[hit.record_index], query_length=len(self.result.query))
        set_alignment_text(self.details, text)
        self.open_button.setEnabled(True)
        self.compare_button.setEnabled(self.worker is None)
        self.copy_button.setEnabled(True)

    def open_comparison(self):
        hit = self.selected_hit()
        if hit is not None and self.database is not None and self.result is not None:
            dialog = PairDialog(self.result.query, self.database.records[hit.record_index], hit, self)
            try:
                dialog.exec()
            finally:
                dialog.deleteLater()

    def open_rcsb(self):
        hit = self.selected_hit()
        if hit:
            pdb = hit.key.split(":", 1)[0]
            if len(pdb) == 4 and pdb.isalnum():
                QDesktopServices.openUrl(QUrl(f"https://www.rcsb.org/structure/{pdb}"))
            else:
                QMessageBox.information(self, "Database record", "This record has no standard four-character PDB ID.")

    def export_csv(self):
        if self.result is None or self.database is None:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save results", str(HERE / "protein_search_results.csv"), "CSV (*.csv)")
        if not path:
            return
        try:
            with open(path, "w", encoding="utf-8-sig", newline="") as output:
                writer = csv.writer(output, delimiter=";")
                writer.writerow(["PDB_chain", "query_start_1", "query_end_1", "database_start_1", "database_end_1",
                                 "matches", "identity_percent", "substitutions", "gap_residues", "score", "longest_exact",
                                 "query_aligned", "database_aligned", "secondary_aligned", "mode", "query", "database_file"])
                for hit in self.result.hits:
                    writer.writerow([hit.key, hit.query_start+1, hit.query_end, hit.target_start+1, hit.target_end,
                                     hit.matches, round(hit.identity, 2), hit.substitutions, hit.gaps, hit.score,
                                     hit.longest_exact, hit.query_aligned, hit.target_aligned, hit.secondary_aligned,
                                     self.result.mode, self.result.query, str(self.database.path)])
            self.status.setText(f"Saved to {path}")
        except OSError as error:
            QMessageBox.warning(self, "Save failed", str(error))

    def on_failed(self, message):
        self.status.setText("Search failed.")
        QMessageBox.critical(self, "Search failed", message)

    def on_finished(self):
        # Loading may have completed before cancellation: keep the reusable database.
        if self.worker is not None:
            if self.worker.database is not None:
                self.cache_database = self.worker.database
            self.worker.deleteLater()
        self.worker = None
        self.set_busy(False)

    def closeEvent(self, event):
        if self.worker is not None:
            self.cancel_search()
            self.status.setText("Stopping search before closing…")
            self.worker.finished.connect(self.close)
            event.ignore()
        else:
            event.accept()


def main():
    app = QApplication(sys.argv)
    configure_app(app)
    app.setApplicationName("Protein fragment search")
    window = Window()
    window.show()
    return app.exec()


if __name__ == "__main__":
    def show_error(error_type, error, trace):
        message = "".join(traceback.format_exception(error_type, error, trace))
        app = QApplication.instance() or QApplication(sys.argv)
        QMessageBox.critical(None, "Protein search error", message)

    sys.excepthook = show_error
    raise SystemExit(main())
