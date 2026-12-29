"""Read-only checks for the desktop import wizard; never rewrite user sequences."""
from pathlib import Path
import re
import pandas as pd
from PySide6.QtCore import QThread, Signal
from ..io.fasta import open_text
from ..io.gff_prep import _candidate_keys, _parse_gff_attributes


def identify(path):
    name = Path(path).name.lower()
    if re.search(r'\.gff3?(\.gz)?$', name):
        return "gff"
    if re.search(r'(^|[._-])(cds|coding|ffn)([._-]|$)', name):
        return "cds"
    return "fa"


def scan_fasta(path):
    ids = set()
    length = 0
    with open_text(path) as stream:
        for line in stream:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                fields = line[1:].split()
                if not fields or (ids and not length) or fields[0] in ids:
                    raise ValueError(f"Duplicate ID or empty record / 重复 ID 或空序列：{line[:80]}")
                ids.add(fields[0])
                length = 0
            else:
                if not ids:
                    raise ValueError(f"Expected FASTA / 应为 > 开头的 FASTA：{path}")
                length += len(line)
    if not length:
        raise ValueError(f"Empty FASTA / 空序列：{path}")
    from ..io.fasta import detect_fasta_alphabet
    return ids, detect_fasta_alphabet(path)


def inspect_species(tag, gff, fa, kind, cds):
    chromosomes, aliases = set(), set()
    with open_text(gff) as src:
        for line in src:
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) != 9:
                raise ValueError(f"{tag}: Expected 9 GFF3 columns / 注释须为九列 GFF3：{gff}")
            if cols[2].lower() == "cds":
                chromosomes.add(cols[0])
            if cols[2].lower() in ("gene","mrna","transcript","cds"):
                attrs = _parse_gff_attributes(cols[8])
                for field in ("ID", "Name", "Parent", "protein_id"):
                    for token in attrs.get(field,"").split(","):
                        if token:
                            aliases.update(_candidate_keys(token))
    messages = []
    for file, expected in [(fa, kind), (cds, "cds")]:
        if not file:
            continue
        ids, alphabet = scan_fasta(file)
        actual = expected or ("genome" if alphabet == "dna" else "pep")
        if actual in ("genome","cds") and alphabet != "dna":
            raise ValueError(f"{tag}: Not DNA / 请检查核酸文件类型：{file}")
        if actual == "genome" and not chromosomes:
            raise ValueError(f"{tag}: No CDS features / 注释缺少 CDS 行，请改用匹配的蛋白或检查 GFF3")
        reference = chromosomes if actual == "genome" else aliases
        count = len(ids & reference)
        if not count:
            raise ValueError(f"{tag}: No matching IDs / 未找到匹配 ID，请核对版本与类型："
                             f"FASTA {min(ids)} ↔ GFF3 {min(reference, default='—')}")
        total = len(chromosomes) if actual == "genome" else len(ids)
        flag = "✓" if count == total else "⚠"
        messages.append(f"{flag}  {tag}  ·  {Path(file).name}  ·  {actual}  ·  ID {count:,}/{total:,}")
    return messages


def inspect_manifest(filename):
    path = Path(filename)
    if path.suffix.lower() in (".yaml",".yml"):
        import yaml
        raw = yaml.safe_load(path.read_text(encoding="utf8"))
        frame = pd.DataFrame(raw.get("species",raw) if isinstance(raw,dict) else raw)
    else:
        frame = pd.read_csv(path,sep="\t")
    if len(frame)<2 or not {"species","gff"} <= set(frame):
        raise ValueError("Need species, gff and genome/pep/cds columns / 请核对清单表头，至少两个物种")
    seen = set()
    for row in frame.fillna("").to_dict("records"):
        tag = str(row["species"]).strip()
        if not tag or tag in seen:
            raise ValueError("Empty or duplicate species / 物种名称为空或重复")
        seen.add(tag)
        def location(key):
            value = str(row.get(key,"")).strip()
            return str(path.parent/value) if value else ""
        kinds = [k for k in ("pep","genome","cds") if location(k)]
        if not location("gff") or not kinds:
            raise ValueError(tag + ": Missing annotation or sequences / 缺少注释或序列")
        for kind in kinds:
            yield tag, location("gff"), location(kind), kind, ""


class Inspector(QThread):
    def __init__(self, rows, manifest):
        super().__init__()
        self.rows, self.manifest = rows, manifest
        self.lines, self.error = [], ""
        self.species_names=set()

    def run(self):
        try:
            for entry in (inspect_manifest(self.manifest) if self.manifest else self.rows):
                self.species_names.add(entry[0])
                self.lines.extend(inspect_species(*entry))
        except Exception as exc:
            self.error = str(exc) or type(exc).__name__

