"""Portable inference for the frozen 154-WWTP KEGG-only classifier.

No training, accession lookup, pickle loading, or annotation is performed here.
Explicit missing cells are rejected. Unlisted KO columns mean undetected,
as confirmed by the user for this complete-annotation matrix interface.
"""
from __future__ import annotations

import argparse
import csv
from collections import Counter
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import sys
import tempfile

import numpy as np

VERSION = "2026.12.05.1"
HERE = Path(__file__).resolve().parent
KO = re.compile(r"K[0-9]{5}\Z")


def sha256(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(4 << 20), b""):
            result.update(block)
    return result.hexdigest()


def open_text(path):
    return (gzip.open if str(path).lower().endswith(".gz") else open)(
        path, "rt", encoding="utf-8-sig", newline=""
    )


def ko_name(text):
    text = re.sub(r"^(?:KEGG::|KEGG:|ko:)", "", text.strip(), flags=re.IGNORECASE)
    return text.upper()


def bit(value, location):
    value = value.strip()
    if value == "0" or re.fullmatch(r"0\.0+", value):
        return 0
    if value == "1" or re.fullmatch(r"1\.0+", value):
        return 1
    raise ValueError(f"{location}: expected 0 or 1, found {value!r}. Missing annotation is not absence.")


def identifier(value):
    if not value or value != value.strip() or any(ord(char) < 32 for char in value):
        raise ValueError(f"Invalid or whitespace-padded genome ID: {value!r}")
    return value


class Predictor:
    def __init__(self, directory=HERE):
        self.directory = Path(directory)
        self.info = json.loads((self.directory / "model_info.json").read_text(encoding="utf-8"))
        for name in ("model.npz", "KO_order.txt"):
            if sha256(self.directory / name) != self.info["assets_sha256"][name]:
                raise ValueError(f"Model asset checksum failed: {name}")
        self.names = (self.directory / "KO_order.txt").read_text(encoding="ascii").splitlines()
        if len(self.names) != len(set(self.names)):
            raise ValueError("Duplicated feature names")
        if len(self.names) != self.info["KO_features"] or not all(KO.fullmatch(k) for k in self.names):
            raise ValueError("Invalid KO feature order")
        with np.load(self.directory / "model.npz", allow_pickle=False) as data:
            self.training = np.asarray(data["training_features"], dtype=np.float32)
            self.labels = data["training_labels"].copy()
            self.ids = data["training_ids"].copy()
            self.support = data["support_indices"].copy()
            self.dual = data["dual_coefficients"].copy()
            self.intercept = float(data["intercept"].item())
            self.gamma = float(data["gamma"].item())
            self.cal_a = float(data["sigmoid_a"].item())
            self.cal_b = float(data["sigmoid_b"].item())
            self.cuts = data["distance_cutoffs"].copy()
            self.training_hashes = set(data["training_profile_sha256"].tolist())
        if self.training.shape != (self.info["training_MAGs"], len(self.names)):
            raise ValueError("Training-reference dimensions do not match model metadata")
        if not np.all((self.training == 0) | (self.training == 1)):
            raise ValueError("Training reference is not binary")
        if set(self.labels.tolist()) != {0, 1} or self.dual.shape != self.support.shape:
            raise ValueError("Invalid model parameters")
        self.counts = self.training.sum(axis=1, dtype=np.float64)

    def predict(self, features, ids):
        features = np.asarray(features, dtype=np.float32)
        if features.shape != (len(ids), len(self.names)) or not np.all((features == 0) | (features == 1)):
            raise ValueError("Prediction requires a complete binary matrix in model KO order")
        counts = features.sum(axis=1, dtype=np.float64)[:, None] + self.counts[None, :]
        squared = counts - 2 * np.asarray(features @ self.training.T, dtype=np.float64)
        if not np.isfinite(squared).all() or np.any(squared < 0):
            raise ValueError("Invalid binary distances")
        kernel = np.exp(-self.gamma * squared[:, self.support])
        margin = kernel @ self.dual + self.intercept
        z = -(self.cal_a * margin + self.cal_b)
        probability = np.empty_like(z)
        positive = z >= 0
        probability[positive] = 1 / (1 + np.exp(-z[positive]))
        exp_z = np.exp(z[~positive])
        probability[~positive] = exp_z / (1 + exp_z)
        jaccard = np.divide(2 * squared, counts + squared, out=np.zeros_like(squared), where=counts + squared > 0)
        nearest = np.column_stack([jaccard[:, self.labels == group].min(axis=1) for group in (0, 1)])
        nearest_indices = jaccard.argmin(axis=1)
        result = []
        for i, genome in enumerate(ids):
            hard = int(probability[i] >= self.info["hard_threshold"])
            confidence = max(probability[i], 1 - probability[i])
            distance = nearest[i, hard]
            low_probability = confidence < self.info["screen_minimum_class_probability"]
            outside = distance > self.cuts[hard]
            hard_class = "Enriched" if hard else "Loss"
            result.append({
                "Genome_ID": genome,
                "P_Enriched": float(probability[i]),
                "Hard_class_0p5": hard_class,
                "Predicted_class": "Uncertain" if low_probability or outside else hard_class,
                "Class_probability": float(confidence),
                "Nearest_Loss_Jaccard": float(nearest[i, 0]),
                "Nearest_Enriched_Jaccard": float(nearest[i, 1]),
                "Predicted_class_Jaccard": float(distance),
                "Distance_cutoff": float(self.cuts[hard]),
                "Low_probability": int(low_probability),
                "Outside_reference_distance": int(outside),
                "Detected_model_KOs": int(features[i].sum()),
                "Nearest_training_MAG": str(self.ids[nearest_indices[i]]),
                "Matches_training_KO_profile": int(hashlib.sha256(features[i].astype(np.uint8).tobytes()).hexdigest() in self.training_hashes),
                "Model_version": VERSION,
            })
        return result


def matrix_batches(path, model_names, orientation="auto", batch_size=64, audit=None, missing_policy="zero"):
    audit = {} if audit is None else audit
    with open_text(path) as handle:
        first = handle.readline()
        if not first:
            raise ValueError("Empty input matrix")
        delimiter = "\t" if first.count("\t") > first.count(",") else ","
        if delimiter not in first:
            raise ValueError("Expected a TSV or CSV matrix with an ID column")
        handle.seek(0)
        reader = csv.reader(handle, delimiter=delimiter)
        header = next(reader)
        if len(header) < 2:
            raise ValueError("Matrix needs identifiers and KO values")
        names = [ko_name(v) for v in header[1:]]
        looks_like_ko = [bool(KO.fullmatch(k)) for k in names]
        if orientation == "auto":
            if all(looks_like_ko):
                orientation = "rows"
            elif not any(looks_like_ko):
                orientation = "columns"
            else:
                raise ValueError("Header mixes KO and non-KO columns; use only KO features and one ID column")
        audit.update(input_orientation=orientation, delimiter="tab" if delimiter == "\t" else "comma", model_KOs=len(model_names))
        audit["missing_KO_policy"] = missing_policy
        audit["input_semantics"] = "User-confirmed complete KO annotation: unlisted KO means no detection; explicit NA is never zero"
        model_columns = {name: i for i, name in enumerate(model_names)}
        model_set = set(model_names)
        if orientation == "rows":
            if not all(looks_like_ko):
                raise ValueError("All feature columns must have valid KO identifiers")
            columns = {name: i for i, name in enumerate(names)}
            missing = [k for k in model_names if k not in columns]
            if missing and missing_policy == "error":
                raise ValueError(f"Missing {len(missing)} required model KO columns, e.g. {missing[:8]}. Do not fill missing annotations with zero.")
            counts = Counter(names)
            audit.update(ignored_extra_KOs=sorted(set(names) - model_set),
                         added_zero_KOs=missing, duplicate_KOs_merged_by_OR={k: v for k, v in counts.items() if v > 1},
                         provided_model_KOs=len(model_set & set(names)))
            src = np.asarray([i for i, name in enumerate(names) if name in model_columns], dtype=int)
            dst = np.asarray([model_columns[names[i]] for i in src], dtype=int)
            seen, batch_ids, batch = set(), [], []
            for line_number, row in enumerate(reader, 2):
                if not row:
                    continue
                if len(row) != len(header):
                    raise ValueError(f"Line {line_number}: expected {len(header)} fields, found {len(row)}")
                genome = identifier(row[0])
                if genome in seen:
                    raise ValueError(f"Duplicate genome ID: {genome}")
                seen.add(genome)
                bits = [bit(value, f"line {line_number}, KO {names[j]}") for j, value in enumerate(row[1:])]
                vector = np.zeros(len(model_names), dtype=np.uint8)
                np.maximum.at(vector, dst, np.asarray(bits, dtype=np.uint8)[src])
                batch_ids.append(genome)
                batch.append(vector)
                if len(batch) == batch_size:
                    yield batch_ids, np.asarray(batch, dtype=np.uint8)
                    batch_ids, batch = [], []
            if batch:
                yield batch_ids, np.asarray(batch, dtype=np.uint8)
            if not seen:
                raise ValueError("Matrix contains no genome records")
            audit["genomes"] = len(seen)
        else:
            genomes = [identifier(v) for v in header[1:]]
            if len(genomes) != len(set(genomes)):
                raise ValueError("Duplicate genome column ID")
            if len(genomes) * len(model_names) > 2_000_000_000:
                raise ValueError("Transposed matrix exceeds 2 GB; supply genomes in rows for streaming inference")
            columns = {k: i for i, k in enumerate(model_names)}
            features = np.zeros((len(genomes), len(model_names)), dtype=np.uint8)
            seen, extra, counts = set(), set(), {}
            for line_number, row in enumerate(reader, 2):
                if not row:
                    continue
                if len(row) != len(header):
                    raise ValueError(f"Line {line_number}: wrong number of fields")
                name = ko_name(row[0])
                if not KO.fullmatch(name):
                    raise ValueError(f"Invalid KO row: {row[0]!r}")
                seen.add(name)
                counts[name] = counts.get(name, 0) + 1
                bits = [bit(value, f"line {line_number}, KO {name}") for value in row[1:]]
                if name in columns:
                    features[:, columns[name]] = np.maximum(features[:, columns[name]], bits)
                else:
                    extra.add(name)
            missing = [k for k in model_names if k not in seen]
            if missing and missing_policy == "error":
                raise ValueError(f"Missing {len(missing)} required KO rows, e.g. {missing[:8]}; missing is not zero")
            audit.update(ignored_extra_KOs=sorted(extra), genomes=len(genomes), added_zero_KOs=missing,
                         provided_model_KOs=len(model_set & seen), duplicate_KOs_merged_by_OR={k: v for k, v in counts.items() if v > 1})
            for start in range(0, len(genomes), batch_size):
                yield genomes[start:start + batch_size], features[start:start + batch_size]


def self_test(directory=HERE):
    model = Predictor(directory)
    test = Path(directory) / "tests"
    expected_file = test / "validation_expected.tsv"
    matrix = test / "validation_KO.tsv.gz"
    for path in (expected_file, matrix):
        if sha256(path) != model.info["self_test_sha256"][path.name]:
            raise ValueError("Self-test asset checksum mismatch")
    with expected_file.open(encoding="utf-8", newline="") as handle:
        expected = list(csv.DictReader(handle, delimiter="\t"))
    actual = []
    for ids, features in matrix_batches(matrix, model.names):
        actual.extend(model.predict(features, ids))
    if len(actual) != len(expected):
        raise ValueError("Validation row count mismatch")
    errors = []
    for a, e in zip(actual, expected):
        if a["Genome_ID"] != e["Genome_ID"] or a["Hard_class_0p5"] != e["Hard_class_0p5"] or a["Predicted_class"] != e["Predicted_class"]:
            raise ValueError("Frozen validation prediction mismatch")
        errors.append(abs(a["P_Enriched"] - float(e["P_Enriched"])))
    if max(errors) > 1e-10:
        raise ValueError("Portable probability error exceeds 1e-10")
    return {"status": "PASS", "validation_MAGs_replayed": len(actual), "max_probability_error": max(errors),
            "new_training": False, "external_validation": False, "version": VERSION}


def main(argv=None):
    parser = argparse.ArgumentParser(description="Predict enrichment tendency from a complete binary KO matrix; new genome IDs are accepted.")
    parser.add_argument("matrix", nargs="?", type=Path, help="TSV/CSV, optionally gzip; genomes in rows and KOs in columns")
    parser.add_argument("-o", "--output", type=Path, default=Path("predictions.tsv"))
    parser.add_argument("--orientation", choices=("auto", "rows", "columns"), default="auto", help="rows=genomes in rows; columns=genomes in columns")
    parser.add_argument("--batch-size", type=int, default=64)
    parser.add_argument("--missing-ko", choices=("zero", "error"), default="zero", help="Default zero: user-confirmed complete annotation; unlisted KOs are undetected. Explicit NA always fails.")
    parser.add_argument("--self-test", action="store_true", help="Replay all 767 original internal-validation MAG probabilities")
    parser.add_argument("--version", action="version", version=VERSION)
    args = parser.parse_args(argv)
    temporary = []
    try:
        if args.self_test:
            print(json.dumps(self_test(), ensure_ascii=False))
            return 0
        if args.matrix is None:
            parser.error("a binary KO matrix is required")
        if not 1 <= args.batch_size <= 1024:
            raise ValueError("batch size must be in [1, 1024]")
        model = Predictor()
        source = args.matrix.resolve(strict=True)
        output = args.output.resolve()
        metadata = output.with_name(output.name + ".meta.json")
        aligned = output.with_name(output.name + ".aligned_KO.tsv.gz")
        if source == output or any(p.exists() for p in (output, metadata, aligned)):
            raise ValueError("Input is never overwritten; choose new output paths")
        output.parent.mkdir(parents=True, exist_ok=True)
        audit = {"input": str(source), "input_sha256": sha256(source), "model_version": VERSION,
                 "source_checkpoint_sha256": model.info["source_checkpoint_sha256"], "inference": "frozen KEGG-only model; no accession lookup or retraining",
                 "screening_scope": model.info["interpretation"], "classes": {}, "training_profile_matches": 0}
        fd, tempname = tempfile.mkstemp(prefix=".ko_predictions_", suffix=".tmp", dir=output.parent)
        temporary.append(Path(tempname))
        aligned_fd, aligned_name = tempfile.mkstemp(prefix=".ko_aligned_", suffix=".tmp", dir=output.parent)
        temporary.append(Path(aligned_name))
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle, os.fdopen(aligned_fd, "wb") as raw_aligned, gzip.GzipFile(filename="", fileobj=raw_aligned, mode="wb", mtime=0) as zipped, io.TextIOWrapper(zipped, encoding="utf-8", newline="") as aligned_handle:
            writer = None
            aligned_writer = csv.writer(aligned_handle, delimiter="\t", lineterminator="\n")
            aligned_writer.writerow(["Genome_ID", *model.names])
            for ids, features in matrix_batches(source, model.names, args.orientation, args.batch_size, audit, args.missing_ko):
                records = model.predict(features, ids)
                aligned_writer.writerows([genome, *vector.tolist()] for genome, vector in zip(ids, features))
                if writer is None:
                    writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter="," if output.suffix.lower() == ".csv" else "\t", lineterminator="\n")
                    writer.writeheader()
                writer.writerows(records)
                for row in records:
                    audit["classes"][row["Predicted_class"]] = audit["classes"].get(row["Predicted_class"], 0) + 1
                    audit["training_profile_matches"] += row["Matches_training_KO_profile"]
        audit["output_sha256"] = sha256(tempname)
        if sha256(source) != audit["input_sha256"]:
            raise ValueError("Input matrix changed during inference; run again after its writer has finished")
        audit["aligned_matrix_sha256"] = sha256(aligned_name)
        audit["aligned_matrix"] = str(aligned)
        fd, metaname = tempfile.mkstemp(prefix=".ko_prediction_metadata_", suffix=".tmp", dir=output.parent)
        temporary.append(Path(metaname))
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(audit, handle, ensure_ascii=False, indent=2)
            handle.write("\n")
        if any(p.exists() for p in (output, metadata, aligned)):
            raise ValueError("Output path appeared during inference; choose a fresh path")
        os.rename(tempname, output)
        os.rename(aligned_name, aligned)
        os.rename(metaname, metadata)
        temporary.clear()
        print(json.dumps({"status": "complete", "genomes": audit["genomes"], "classes": audit["classes"],
                          "predictions": str(output), "aligned_matrix": str(aligned),
                          "added_zero_KOs": len(audit["added_zero_KOs"]), "ignored_extra_KOs": len(audit["ignored_extra_KOs"]),
                          "audit": str(metadata)}, ensure_ascii=False))
        return 0
    except (ValueError, OSError, KeyError, csv.Error) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    finally:
        for path in temporary:
            path.unlink(missing_ok=True)


if __name__ == "__main__":
    raise SystemExit(main())
