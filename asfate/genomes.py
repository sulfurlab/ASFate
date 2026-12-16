"""Assembly discovery and local protein prediction. One file is one genome."""
from __future__ import annotations

import gzip
import os
from pathlib import Path
import re
import shutil
import subprocess

from .inf_as_ko import identifier, open_text, sha256

DNA = re.compile(rb"[ACGTRYSWKMBDHVN]+")
SUFFIXES = {".fna", ".fa", ".fas", ".fasta"}


def stem(path):
    p = path.with_suffix("") if path.suffix.lower() == ".gz" else path
    if p.suffix.lower() not in SUFFIXES:
        return None
    return identifier(p.stem)


def mode_for(path, requested="auto"):
    if requested != "auto":
        return requested
    if path.is_dir() or stem(path) is not None:
        return "fasta"
    with open_text(path) as f:
        line = next((s for s in f if s.strip()), "")
    if not line:
        raise ValueError("Empty input")
    return "fasta" if line.startswith(">") else "ko"


def assemblies(source):
    files = (sorted((p for p in source.iterdir() if p.is_file() and stem(p) is not None),
                    key=lambda p: p.name) if source.is_dir() else [source])
    if not files:
        raise ValueError("No .fasta, .fa, .fas or .fna files found (optional .gz)")
    records = []
    seen = set()
    for file in files:
        genome = stem(file)
        if genome is None:
            p = file.with_suffix("") if file.suffix.lower() == ".gz" else file
            genome = identifier(p.stem)
        if genome in seen:
            raise ValueError(f"Duplicate genome ID derived from filename: {genome}")
        seen.add(genome)
        records.append((genome, file))
    return records


def sequences(path):
    """Yield each nonempty record, accepting multi-contig assemblies and CRLF."""
    op = gzip.open if path.suffix.lower() == ".gz" else open
    with op(path, "rb") as handle:
        seq = None
        for line, raw in enumerate(handle, 1):
            s = raw.strip()
            if line == 1:
                s = s.removeprefix(b"\xef\xbb\xbf")
            if not s:
                continue
            if s.startswith(b">"):
                if not s[1:].strip() or seq == bytearray():
                    raise ValueError(f"{path.name}:{line}: empty FASTA header or sequence")
                if seq is not None:
                    yield bytes(seq)
                seq = bytearray()
            else:
                if seq is None:
                    raise ValueError(f"{path.name}:{line}: expected a FASTA header")
                seq.extend(s.upper())
        if not seq:
            raise ValueError(f"{path.name}: no sequence in last FASTA record")
        yield bytes(seq)


def dna_records(file, stats):
    for i, seq in enumerate(sequences(file), 1):
        if not DNA.fullmatch(seq):
            raise ValueError(f"{file.name}: record {i} has non-DNA symbols. Supply a nucleotide assembly.")
        stats["Contigs"] += 1
        stats["Bases"] += len(seq)
        yield seq


def external_genes(file, temp, exe, stats):
    dna, aa = temp/"assembly.fna", temp/"predicted.faa"
    with dna.open("wb") as handle:
        for i, seq in enumerate(dna_records(file, stats), 1):
            handle.write(f">contig_{i}\n".encode())
            for start in range(0, len(seq), 80):
                handle.write(seq[start:start+80] + b"\n")
    aa.unlink(missing_ok=True)
    run = subprocess.run([exe, "-i", str(dna), "-a", str(aa), "-o", os.devnull,
                          "-f", "gff", "-p", "meta", "-q"], capture_output=True)
    if run.returncode or not aa.exists() or not aa.stat().st_size:
        raise RuntimeError(f"{file.name}: Prodigal failed or called no proteins. "
                           + run.stderr.decode(errors="replace")[-500:])
    for seq in sequences(aa):
        yield seq.removesuffix(b"*")


def proteins(records, temp, caller):
    exe = shutil.which("prodigal")
    if caller == "auto":
        caller = "prodigal" if exe else "pyrodigal"
    if caller == "prodigal":
        if not exe:
            raise ValueError("Install Prodigal on PATH, or select --gene-caller pyrodigal.")
        version = {"name": "prodigal", "mode": "meta", "sha256": sha256(exe)}
    else:
        import pyrodigal
        finder = pyrodigal.GeneFinder(meta=True)
        version = {"name": "pyrodigal", "mode": "meta", "version": pyrodigal.__version__}

        def genes(file, stats):
            for seq in dna_records(file, stats):
                for gene in finder.find_genes(seq):
                    yield gene.translate(include_stop=False).encode("ascii")

    if len(records) != len(set(g for g, _ in records)):
        raise ValueError("Duplicate genome ID")
    table = []
    with (temp/"proteins.faa").open("wb") as handle:
        for i, (genome, file) in enumerate(records):
            before = sha256(file)
            row = dict(Genome_ID=genome, Filename=file.name, SHA256=before,
                       Contigs=0, Bases=0, Proteins=0)
            items = (external_genes(file, temp, exe, row) if caller == "prodigal"
                     else genes(file, row))
            for j, seq in enumerate(items, 1):
                if not re.fullmatch(b"[A-Z]+", seq):
                    raise ValueError(f"{file.name}: invalid protein {j} from {caller}")
                handle.write(f">G{i}_P{j}\n".encode() + seq + b"\n")
                row["Proteins"] = j
            if not row["Proteins"]:
                raise ValueError(f"{file.name}: no proteins predicted. No absence calls were made.")
            if sha256(file) != before:
                raise ValueError(f"{file.name} changed during protein prediction")
            table.append(row)
    return table, version
