"""Fast streaming FASTA I/O and DNA-to-protein translation utilities."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Dict, Iterable, Iterator, TextIO, Tuple

_COMPLEMENT_TABLE = str.maketrans(
    "ACGTRYMKWSBDHVNacgtrymkwsbdhvn",
    "TGCAYRKMWSVHDBNtgcayrkmwsvhdbn",
)

_CODON_TABLE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def open_text(path: str | Path, mode: str = "rt") -> TextIO:
    """Open plain text or gzip-compressed files transparently."""
    p = Path(path)
    if p.suffix.lower() == ".gz":
        return gzip.open(p, mode, encoding="utf-8")
    return open(p, mode, encoding="utf-8")


def iter_fasta(path: str | Path) -> Iterator[Tuple[str, str]]:
    """Stream (record_id, uppercase_sequence) tuples from a FASTA or FASTA.gz file."""
    header: str | None = None
    chunks: list[str] = []
    with open_text(path, "rt") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks).upper()
                header = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if header is not None:
            yield header, "".join(chunks).upper()


def read_fasta(path: str | Path) -> Dict[str, str]:
    """Read a FASTA file into a dict mapping first whitespace-delimited ID to sequence."""
    seqs: Dict[str, str] = {}
    for rec_id, seq in iter_fasta(path):
        seqs[rec_id] = seq
    return seqs


def write_fasta(
    records: Iterable[Tuple[str, str]],
    path: str | Path,
    line_width: int = 80,
) -> int:
    """Write (record_id, sequence) tuples to a FASTA file. Returns number of records written."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with open_text(p, "wt") as fh:
        for rec_id, seq in records:
            fh.write(f">{rec_id}\n")
            if line_width > 0:
                for i in range(0, len(seq), line_width):
                    fh.write(seq[i : i + line_width] + "\n")
            else:
                fh.write(seq + "\n")
            count += 1
    return count


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return seq.translate(_COMPLEMENT_TABLE)[::-1]


def translate_cds(cds: str, strip_terminal_stop: bool = True) -> str:
    """Translate a DNA coding sequence using the standard genetic code."""
    s = cds.upper().replace("U", "T")
    n_codons = len(s) // 3
    aa = [_CODON_TABLE.get(s[i * 3 : i * 3 + 3], "X") for i in range(n_codons)]
    prot = "".join(aa)
    if strip_terminal_stop and prot.endswith("*"):
        prot = prot[:-1]
    return prot


_DNA_CHARS = set("ACGTUN")


def detect_fasta_alphabet(path: str | Path, max_records: int = 25, max_chars: int = 20000) -> str:
    """Auto-detect whether a FASTA file contains nucleotide ('dna') or amino-acid ('protein') sequences."""
    filename=Path(path).name.lower().removesuffix('.gz')
    if filename.endswith(('.faa','.pep','.pep.fa','.pep.fasta','.protein.fa','.protein.fasta')):
        return "protein"
    n_tot = 0
    n_dna = 0
    for idx, (_rec_id, seq) in enumerate(iter_fasta(path)):
        if idx >= max_records or n_tot >= max_chars:
            break
        s = seq.replace("*", "").replace("-", "").upper()
        for ch in s:
            if not ch.isalpha():
                continue
            n_tot += 1
            if ch in _DNA_CHARS:
                n_dna += 1
            if n_tot >= max_chars:
                break
    if n_tot == 0:
        raise ValueError("Empty FASTA / FASTA 为空")
    return "dna" if (n_dna / n_tot) >= 0.90 else "protein"
