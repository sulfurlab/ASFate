"""Command-line interface shared by genome and KO inference."""
from __future__ import annotations

from collections import Counter
import argparse
from contextlib import contextmanager
import csv
import gzip
import io
import json
import os
from pathlib import Path
import sys
import tarfile
import tempfile

from . import __version__, database, genomes, inf_as_ko as core


@contextmanager
def staging(destination):
    """Publish after successful validation only. Never overwrite another run."""
    dest = destination.absolute()
    if dest.is_symlink() or (dest.exists() and (not dest.is_dir() or any(dest.iterdir()))):
        raise ValueError(f"Choose a new or empty output directory: {dest}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".asfate-", dir=dest.parent) as folder:
        temp = Path(folder)
        stage = temp/"result"
        stage.mkdir()
        yield stage, temp
        if dest.exists():
            if dest.is_symlink() or any(dest.iterdir()):
                raise ValueError("Output directory changed during processing")
            for item in stage.iterdir():
                if (dest/item.name).exists():
                    raise ValueError("An output file already exists")
                item.rename(dest/item.name)
        else:
            stage.rename(dest)


def output_batches(folder, model, batches, meta):
    counts = Counter()
    total = zeros = 0
    fields = ["Genome_ID", "P_Enriched", "Predicted_class"]
    detail = None
    with (folder/"predictions.tsv").open("w", encoding="utf8", newline="") as result, \
         (folder/"prediction_details.tsv").open("w", encoding="utf8", newline="") as log, \
         (folder/"KO_matrix.tsv.gz").open("wb") as raw, \
         gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as packed, \
         io.TextIOWrapper(packed, encoding="utf8", newline="") as handle:
        compact = csv.DictWriter(result, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        compact.writeheader()
        matrix = csv.writer(handle, delimiter="\t", lineterminator="\n")
        matrix.writerow(["Genome_ID", *model.names])
        for ids, block in batches:
            if meta.get("provided_model_KOs", len(model.names)) == 0:
                raise ValueError("The input contains no recognized model KO identifiers")
            predictions = model.predict(block, ids)
            for row, vector in zip(predictions, block, strict=True):
                if detail is None:
                    detail = csv.DictWriter(log, list(row), delimiter="\t", lineterminator="\n")
                    detail.writeheader()
                compact.writerow(row)
                detail.writerow(row)
                matrix.writerow([row["Genome_ID"], *vector.tolist()])
                counts[row["Predicted_class"]] += 1
                total += 1
                zeros += int(not row["Detected_model_KOs"])
    if not total or meta.get("genomes", total) != total:
        raise ValueError("Empty input or genome count mismatch")
    if zeros:
        print(f"Warning: {zeros} all-zero profiles. Check annotation coverage.", file=sys.stderr)
    meta.update(genomes=total, classes=dict(counts), all_zero_rows=zeros)


def run(args):
    source = args.input.resolve(strict=True)
    mode = genomes.mode_for(source, args.format)
    model = core.Predictor()
    meta = dict(asfate=__version__, model_version=model.info["version"], input_type=mode,
                model_KOs=len(model.names), model_sha256=model.info["assets_sha256"]["model.npz"],
                ko_order_sha256=model.info["assets_sha256"]["KO_order.txt"],
                minimum_class_probability=model.info["screen_minimum_class_probability"],
                distance_cutoffs=model.info["distance_cutoffs"], interpretation=model.info["interpretation"])
    with staging(args.output) as (stage, temp):
        if mode == "ko":
            if not source.is_file():
                raise ValueError("KO mode takes one TSV or CSV file")
            meta["input_sha256"] = core.sha256(source)
            batches = core.matrix_batches(source, model.names, args.orientation, args.batch_size,
                                          meta, "error" if args.strict_ko else "zero")
            output_batches(stage, model, batches, meta)
            if meta["input_sha256"] != core.sha256(source):
                raise ValueError("The KO matrix changed during prediction")
        else:
            from .annotate import annotate, write_qc
            if not args.db:
                raise ValueError("FASTA input needs --db or KOFAM_DATABASE. See asfate prepare-db --help.")
            records = genomes.assemblies(source)
            profiles, meta["reference"] = database.validate(args.db, model.names, args.markers, args.strict_db)
            x, qc, meta["annotation"] = annotate(records, temp, profiles, model.names, args.threads,
                                                 args.gene_caller)
            write_qc(stage/"genome_qc.tsv", qc)
            ids = [name for name, _ in records]
            meta.update(genomes=len(ids), provided_model_KOs=len(profiles), added_zero_KOs=[],
                        ignored_extra_KOs=[], input_orientation="rows")
            batches = ((ids[i:i+args.batch_size], x[i:i+args.batch_size])
                       for i in range(0, len(ids), args.batch_size))
            output_batches(stage, model, batches, meta)
        meta["outputs_sha256"] = {p.name: core.sha256(p) for p in sorted(stage.iterdir())}
        (stage/"run.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(f"{meta['genomes']} genomes | " + " | ".join(
          f"{k} {meta['classes'].get(k, 0)}" for k in ("Enriched", "Loss", "Uncertain")))
    print(args.output/"predictions.tsv")


def db_args(p):
    p.add_argument("--db", type=Path, default=os.getenv("ASFATE_DB") or os.getenv("KOFAM_DATABASE"),
                   help="KOfam directory, or set ASFATE_DB or KOFAM_DATABASE once")
    p.add_argument("--markers", type=Path, default=os.getenv("ASFATE_MARKERS"),
                   help="Directory for the two updated HMMs (default DB/markers)")
    p.add_argument("--strict-db", action="store_true", help="Require exact reference checksums")


def positive(v):
    n = int(v)
    if n < 1:
        raise argparse.ArgumentTypeError("Expected a positive integer")
    return n


def parser():
    p = argparse.ArgumentParser(prog="asfate", description="Activated sludge enrichment screening")
    p.add_argument("--version", action="version", version=f"ASFate {__version__} | model {core.VERSION}")
    cmds = p.add_subparsers(dest="command", required=True)
    q = cmds.add_parser("predict", help="Predict from genome FASTA files or a KO 0/1 matrix")
    q.add_argument("-i", "--input", required=True, type=Path,
                   help="One FASTA file, a folder of assemblies, or a KO TSV/CSV (optional .gz)")
    q.add_argument("-o", "--output", required=True, type=Path, help="New or empty results directory")
    q.add_argument("--format", choices=["auto", "fasta", "ko"], default="auto")
    q.add_argument("--batch-size", default=64, type=positive, help="Genomes per model call (default 64)")
    dna = q.add_argument_group("FASTA input")
    dna.add_argument("-t","--threads", type=positive, default=4, help="HMM search threads")
    dna.add_argument("--gene-caller", choices=["auto","prodigal","pyrodigal"], default="auto",
                     help="Prefer Prodigal on PATH, otherwise use Pyrodigal in meta mode")
    db_args(dna)
    mat = q.add_argument_group("KO input")
    mat.add_argument("--orientation", choices=["auto","rows","columns"], default="auto",
                     help="Axis containing genomes (default auto)")
    mat.add_argument("--strict-ko", action="store_true", help="Require all 10,117 KO columns/rows")
    cmds.add_parser("self-test", help="Replay frozen validation examples without FASTA dependencies")
    check = cmds.add_parser("check-db", help="Check the reference without running annotation")
    db_args(check)
    db = cmds.add_parser("prepare-db", help="Extract just the required HMMs from local KOfam archives")
    db.add_argument("--ko-list", required=True, type=Path, help="2025-08-01 ko_list.gz")
    db.add_argument("--profiles", required=True, type=Path, help="2025-08-01 profiles.tar.gz")
    db.add_argument("--updates", required=True, type=Path, help="2026-10-01 profiles.tar.gz")
    db.add_argument("-o", "--output", type=Path, required=True, help="New or empty local reference folder")
    return p


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        if args.command == "self-test":
            print(json.dumps(core.self_test(), indent=2))
        elif args.command == "check-db":
            if not args.db:
                raise ValueError("Specify --db or set ASFATE_DB")
            _, meta = database.validate(args.db, core.Predictor().names, args.markers, args.strict_db)
            print(json.dumps(meta, indent=2))
        elif args.command == "prepare-db":
            with staging(args.output) as (stage, _):
                meta = database.unpack(args.ko_list, args.profiles, args.updates, stage, core.Predictor().names)
            print(json.dumps(meta, indent=2))
        else:
            if args.batch_size > 1024:
                raise ValueError("--batch-size cannot exceed 1024")
            run(args)
        return 0
    except ImportError as exc:
        print(f"FASTA dependency missing ({exc}). Install the FASTA extra. See README.md.", file=sys.stderr)
    except (ValueError, OSError, KeyError, EOFError, RuntimeError, csv.Error, tarfile.TarError) as exc:
        print(f"ASFate error: {exc}", file=sys.stderr)
    return 2
