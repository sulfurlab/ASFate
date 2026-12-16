"""Model-specific HMM search using PyKofamSearch's strict decision function."""
from __future__ import annotations

import csv
from decimal import Decimal
import math
import re
import sys

import numpy as np

from .database import MARKERS
from .genomes import proteins

Z = 26_988_072
MAX_PROTEINS = 100_000
ID = re.compile(r"G([0-9]+)_P([0-9]+)\Z")


def text(name):
    return name.decode("ascii") if isinstance(name, bytes) else name


def load_hmms(hmm_file, keys, profiles):
    for ko in keys:
        with hmm_file(str(profiles[ko][0])) as handle:
            model = handle.read()
            if model is None or text(model.name) != ko or handle.read() is not None:
                raise ValueError(f"Expected a single profile named {ko} in {profiles[ko][0]}")
        yield model


def genome_index(pid, records):
    match = ID.fullmatch(pid)
    if match:
        i, j = map(int, match.groups())
        if 0 <= i < len(records) and 1 <= j <= records[i]["Proteins"]:
            return i
    raise ValueError(f"Search returned an unknown protein ID: {pid}")


def accepted(hits, ko, cutoff, kind, filter_hit, updated):
    """Use HMMER's one-decimal target scores for the project's final star test."""
    for hit in hits:
        pid = text(hit.name)
        if updated:
            score = hit.score if kind == "full" else hit.best_domain.score
        else:
            if not hit.included:
                continue
            # This is the same callable used by pykofamsearch 2026.7.21 in its
            # default, curated-threshold path. Keep the full precision until tblout.
            match = filter_hit(hit, float(cutoff), 1.0, kind, return_failed_threshold=False)
            if match is None:
                continue
            threshold, score, ev = match
            if (not math.isfinite(score) or not math.isfinite(ev) or not 0 <= ev <= 0.100001
                    or Decimal(str(threshold)) != cutoff or score < threshold):
                raise ValueError(f"Invalid PyKofamSearch score for {ko} / {pid}")
        if not hit.reported:
            if not updated or score + .051 >= float(cutoff):
                raise ValueError(f"Missing HMMER target score for {ko} / {pid}")
            continue
        # HMMER tblout prints these binary floating-point scores with "%.1f".
        # Format once from the original score to avoid double rounding and
        # avoid streaming a complete table through a blocking Windows pipe.
        if Decimal(format(score, ".1f")) >= cutoff:
            yield pid


def annotate(records, directory, profiles, names, threads, caller):
    import pyhmmer
    import pykofamsearch
    from pykofamsearch.pykofamsearch import filter_hmmsearch_threshold

    ver = pykofamsearch.__version__.lstrip("v")
    if ver != "2026.7.21":
        raise ValueError("Install pykofamsearch==2026.7.21 in the ASFate environment.")
    if len(names) != len(set(names)) or set(profiles) != set(names):
        raise ValueError("Every model KO must have exactly one profile")
    stats, engine = proteins(records, directory, caller)
    n_proteins = sum(r["Proteins"] for r in stats)
    print(f"{len(records)} genomes, {n_proteins:,} proteins. Searching {len(names):,} KOs.",
          file=sys.stderr)
    cols = {ko: j for j, ko in enumerate(names)}
    features = np.zeros((len(records), len(names)), dtype=np.uint8)
    groups = [(sorted(set(names).difference(MARKERS)), False),
              (sorted(set(names).intersection(MARKERS)), True)]
    total, blocks = 0, 0
    with pyhmmer.easel.SequenceFile(str(directory/"proteins.faa"), format="fasta",
                                     digital=True, alphabet=pyhmmer.easel.Alphabet.amino()) as src:
        while True:
            block = src.read_block(sequences=MAX_PROTEINS)
            if not len(block):
                break
            blocks += 1
            total += len(block)
            for keys, updated in groups:
                if not keys:
                    continue
                opts = {"E": 1_000_000, "domE": 1_000_000} if updated else {"Z": Z, "E": .1}
                # Bound memory even when the user's machine has many cores.
                done = set()
                for start in range(0, len(keys), 512):
                    subkeys = keys[start:start+512]
                    models = list(load_hmms(pyhmmer.plan7.HMMFile, subkeys, profiles))
                    matches = pyhmmer.hmmer.hmmsearch(models, block, cpus=threads, **opts)
                    for hits in matches:
                        ko = text(hits.query.name if hasattr(hits, "query") else hits.query_name)
                        if ko not in subkeys or ko in done or (not updated and hits.Z != Z):
                            raise ValueError(f"Inconsistent KOfam search result: {ko}")
                        done.add(ko)
                        if not len(hits):
                            continue
                        _, cut, kind = profiles[ko]
                        for pid in accepted(hits, ko, cut, kind, filter_hmmsearch_threshold, updated):
                            features[genome_index(pid, stats), cols[ko]] = 1
                    if not updated:
                        print(f"Protein block {blocks}: {len(done):,}/{len(keys):,} base KOs",
                              file=sys.stderr, flush=True)
                if done != set(keys):
                    raise ValueError(f"{len(set(keys)-done)} missing HMM searches. No predictions produced.")
    if total != n_proteins:
        raise ValueError("The number of searched proteins differs from the gene calls")
    for row, feature in zip(stats, features):
        row["Detected_model_KOs"] = int(feature.sum())
        if not row["Detected_model_KOs"]:
            raise ValueError(f"{row['Genome_ID']}: no model KO hits. Check the assembly and reference.")
    return features, stats, dict(gene_caller=engine, pyhmmer=pyhmmer.__version__,
                                 pykofamsearch=ver, threads=threads, protein_blocks=blocks,
                                 proteins=total, Z=Z, E=0.1, threshold_scale=1.0,
                                 updated_marker_rule="separate full/domain tblout test")


def write_qc(path, records):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
