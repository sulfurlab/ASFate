"""Resolve the two KOfam snapshots used by the frozen model. No network access."""
from __future__ import annotations

import csv
from decimal import Decimal, InvalidOperation
import gzip
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import tarfile
import warnings

from .inf_as_ko import sha256

INDEX_SHA = "bf4f30eb2d2369354d4be58c10c597b95216c2c531712909791096703e401546"
PROFILES_SHA = "d884bc5ef7e8655c9371dff83b6212c30319aacf7bb4ce6c419805a55802654c"
MARKERS = {
    "K10944": ("389cc4ab8268226bc0305cd0baf7903e1643d4f8900a178deb1cf1cd6bd03f8b",
               Decimal("351.40"), "full"),
    "K28504": ("8a3b52b650d18c0dc22c21c1f341c39973797f9d7db4d7ff101c05d26ac90fe1",
               Decimal("273.23"), "domain"),
}


def read_list(path):
    if not path.is_file():
        raise ValueError(f"Missing ko_list or ko_list.gz in {path.parent}. See asfate prepare-db --help.")
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rb") as f:
        data = f.read(32 * 1024**2)
    if len(data) >= 32 * 1024**2:
        raise ValueError("KOfam index exceeds 32 MiB")
    return data


def validate(db, names, markers=None, exact=False):
    """A missing HMM or unavailable threshold is never a negative search."""
    db = Path(db)
    path = db/"ko_list" if (db/"ko_list").is_file() else db/"ko_list.gz"
    raw = read_list(path)
    index_hash = hashlib.sha256(raw).hexdigest()
    wanted = set(names).difference(MARKERS)
    rows = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t", quoting=csv.QUOTE_NONE)
    if not {"knum", "threshold", "score_type"} <= set(rows.fieldnames or []):
        raise ValueError("Invalid KOfam index header (expected knum, threshold, score_type)")
    profiles = {}
    for row in rows:
        ko = row["knum"]
        if ko not in wanted or row["threshold"] in (None, "", "-"):
            continue
        try:
            cut = Decimal(row["threshold"])
        except InvalidOperation as exc:
            raise ValueError(f"Invalid threshold for {ko}") from exc
        kind = row["score_type"]
        if ko in profiles or not cut.is_finite() or kind not in ("domain", "full"):
            raise ValueError(f"Repeated or invalid KOfam entry for {ko}")
        profiles[ko] = (db/"profiles"/(ko+".hmm"), cut, kind)
    missing = sorted(wanted - profiles.keys())
    if missing:
        raise ValueError(f"{len(missing)} required KOs lack curated thresholds, including "
                         + ", ".join(missing[:15]) + ". Use the 2025-08-01 base release.")
    folder = Path(markers) if markers else (db/"markers" if (db/"markers").is_dir() else db/"profiles")
    if (folder/"profiles").is_dir():
        folder = folder/"profiles"
    for ko, (digest, cut, kind) in MARKERS.items():
        if ko not in names:
            continue
        path = folder/(ko+".hmm")
        if not path.is_file() or sha256(path) != digest:
            raise ValueError(f"Missing or incompatible updated {ko}. Use --markers with the "
                             "2026-10-01 profiles or prepare-db. No KO calls made.")
        profiles[ko] = (path, cut, kind)
    absent = [k for k in wanted if not profiles[k][0].is_file() or not profiles[k][0].stat().st_size]
    if absent:
        raise ValueError(f"{len(absent)} required HMMs missing or empty, e.g. {sorted(absent)[:5]}")
    digest = hashlib.sha256()
    for ko in sorted(wanted):
        digest.update(f"{ko}\t{sha256(profiles[ko][0])}\n".encode())
    match = (digest.hexdigest() == PROFILES_SHA and index_hash == INDEX_SHA)
    if not match:
        msg = "The KOfam reference differs from the version used for this release. Results may change."
        if exact:
            raise ValueError(msg)
        warnings.warn(msg, stacklevel=2)
    return profiles, dict(ko_list_sha256=index_hash, profiles_sha256=digest.hexdigest(),
                          reference_match=match, total_profiles=len(profiles),
                          updated_profiles={k: MARKERS[k][0] for k in MARKERS if k in profiles})


def extract_selected(archive, directory, names):
    """Read only regular files with expected names. Never extract archive paths."""
    seen = set()
    directory.mkdir()
    with tarfile.open(archive, "r|gz", bufsize=1024**2) as src:
        for member in src:
            name = PurePosixPath(member.name).name
            ko = name[:-4] if name.endswith(".hmm") else ""
            if ko not in names or not member.isfile():
                continue
            if ko in seen or not 0 < member.size < 32*1024**2:
                raise ValueError(f"Invalid or duplicate profile in {archive.name}: {ko}")
            with src.extractfile(member) as handle:
                (directory/(ko+".hmm")).write_bytes(handle.read())
            seen.add(ko)
    if seen != names:
        raise ValueError(f"{archive.name}: expected {len(names)} profiles, found {len(seen)}")


def unpack(ko_list, base_tar, marker_tar, dest, names):
    index = read_list(ko_list)
    if hashlib.sha256(index).hexdigest() != INDEX_SHA:
        raise ValueError("Select the 2025-08-01 base ko_list.gz")
    (dest/"ko_list").write_bytes(index)
    extract_selected(base_tar, dest/"profiles", set(names).difference(MARKERS))
    extract_selected(marker_tar, dest/"markers", set(MARKERS))
    _, info = validate(dest, names, exact=True)
    (dest/"reference.json").write_text(json.dumps(info, indent=2)+"\n", encoding="utf8")
    return info
