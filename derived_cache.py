#!/usr/bin/env python3
"""
Shared durable cache and verified raw-input release guard for BAM/imputation pipelines.

Enforces three storage invariants across public ancient-DNA scripts:
1. Compact derived genotype, call, and imputation caches live under
   ~/jewish-genetics/shared_public/derived_calls/ (or $DERIVED_CALLS_DIR),
   never exclusively inside ephemeral study-local work/ directories.
2. Compatibility symlinks inside work/ allow downstream scripts to read from
   existing paths while ensuring deleting work/ never destroys derived caches.
3. Raw or masked BAM/FASTQ inputs are retained by default; deletion requires
   explicit --release-bams opt-in and runs only after every required derived
   artifact inside derived_calls/ passes readability verification and has its
   SHA-256 digest recorded in the cohort manifest.tsv.
"""
from __future__ import annotations

import csv
import hashlib
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Sequence


MANIFEST_FIELDS = [
    "relpath",
    "origin",
    "bytes",
    "sha256",
    "verified_utc",
    "note",
]


def default_derived_root(override: str | Path | None = None) -> Path:
    """Resolve the canonical durable derived_calls root directory."""
    if override is not None and str(override).strip():
        return Path(override).expanduser().resolve()
    env_val = os.environ.get("DERIVED_CALLS_DIR", "").strip()
    if env_val:
        return Path(env_val).expanduser().resolve()
    return (Path.home() / "jewish-genetics" / "shared_public" / "derived_calls").resolve()


def bind_durable_dir(durable_dir: Path, work_link: Path | None = None) -> Path:
    """Create durable_dir and optionally expose it at work_link via a symlink."""
    durable_dir = durable_dir.resolve()
    durable_dir.mkdir(parents=True, exist_ok=True)
    if work_link is not None:
        work_link.parent.mkdir(parents=True, exist_ok=True)
        if work_link.is_symlink():
            if work_link.resolve() != durable_dir:
                work_link.unlink()
                work_link.symlink_to(durable_dir)
        elif not work_link.exists():
            work_link.symlink_to(durable_dir)
        elif work_link.is_dir() and not any(work_link.iterdir()):
            work_link.rmdir()
            work_link.symlink_to(durable_dir)
    return durable_dir


def bind_durable_file(durable_file: Path, work_link: Path | None = None) -> Path:
    """Expose an existing durable_file at work_link via a symlink when safe."""
    durable_file = durable_file.resolve()
    if work_link is not None and durable_file.exists():
        work_link.parent.mkdir(parents=True, exist_ok=True)
        if work_link.is_symlink():
            if work_link.resolve() != durable_file:
                work_link.unlink()
                work_link.symlink_to(durable_file)
        elif not work_link.exists():
            work_link.symlink_to(durable_file)
    return durable_file


def resolve_existing_path(preferred: Path, fallback: Path) -> Path:
    """Return preferred when populated/existing, otherwise fallback if present."""
    if preferred.exists():
        if preferred.is_file() or any(preferred.iterdir()):
            return preferred
    if fallback.exists():
        return fallback
    return preferred


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(8 * 1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def verify_artifact_readable(path: Path) -> None:
    """Perform a format-aware non-empty load check on a derived cache file."""
    if not path.is_file():
        raise FileNotFoundError(f"Derived artifact missing: {path}")
    size = path.stat().st_size
    if size <= 0:
        raise ValueError(f"Derived artifact is empty: {path}")

    suffix = path.suffix.lower()
    if suffix == ".npz":
        import numpy as np
        with np.load(str(path), allow_pickle=True) as data:
            if not data.files:
                raise ValueError(f"Derived .npz contains no arrays: {path}")
            for key in data.files:
                arr = data[key]
                if arr.size == 0:
                    raise ValueError(f"Derived .npz array '{key}' is empty: {path}")
    elif suffix == ".npy":
        import numpy as np
        arr = np.load(str(path), mmap_mode="r")
        if arr.size == 0:
            raise ValueError(f"Derived .npy array is empty: {path}")
    elif suffix in (".h5", ".hdf5"):
        import h5py
        with h5py.File(str(path), "r") as hf:
            if len(hf.keys()) == 0:
                raise ValueError(f"Derived HDF5 has no datasets: {path}")
    elif suffix == ".bcf":
        csi = path.with_name(path.name + ".csi")
        if not csi.is_file() or csi.stat().st_size <= 0:
            raise FileNotFoundError(f"Missing or empty BCF index for {path}: {csi}")
        if size < 64:
            raise ValueError(f"Truncated BCF file ({size} bytes): {path}")
    elif suffix in (".tsv", ".json", ".provenance", ".txt"):
        txt = path.read_text(encoding="utf-8")
        if not txt.strip():
            raise ValueError(f"Derived metadata file is blank: {path}")


def verify_and_record_derived(
    durable_root: Path,
    cohort_dir: Path,
    paths: Sequence[Path],
    origin: str,
    notes: dict[Path, str] | None = None,
) -> list[dict]:
    """
    Verify every file in paths resides inside durable_root, loads cleanly,
    and upsert its SHA-256 record into cohort_dir/manifest.tsv atomically.
    """
    durable_root_res = durable_root.resolve()
    cohort_dir_res = cohort_dir.resolve()
    cohort_dir_res.mkdir(parents=True, exist_ok=True)
    if not cohort_dir_res.is_relative_to(durable_root_res):
        raise ValueError(
            f"Cohort directory {cohort_dir_res} must reside inside durable root {durable_root_res}"
        )
    if not paths:
        raise ValueError("Refusing to verify an empty derived artifact list.")

    notes_resolved = {p.resolve(): v for p, v in (notes or {}).items()}
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    new_records: dict[str, dict] = {}

    for raw_p in paths:
        p = raw_p.resolve()
        if not p.is_relative_to(durable_root_res):
            raise ValueError(
                f"Derived artifact {p} is outside durable root {durable_root_res}; "
                "refusing to treat ephemeral work/ output as durable."
            )
        verify_artifact_readable(p)
        rel = p.relative_to(cohort_dir_res).as_posix() if p.is_relative_to(cohort_dir_res) else p.relative_to(durable_root_res).as_posix()
        new_records[rel] = {
            "relpath": rel,
            "origin": origin,
            "bytes": str(p.stat().st_size),
            "sha256": sha256_file(p),
            "verified_utc": now_utc,
            "note": notes_resolved.get(p, ""),
        }

    manifest_path = cohort_dir_res / "manifest.tsv"
    existing: dict[str, dict] = {}
    if manifest_path.is_file():
        with manifest_path.open("r", encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if row.get("relpath"):
                    existing[row["relpath"]] = row
    existing.update(new_records)

    ordered = [existing[k] for k in sorted(existing)]
    tmp_manifest = manifest_path.with_name(manifest_path.name + ".tmp")
    with tmp_manifest.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=MANIFEST_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(ordered)
    tmp_manifest.replace(manifest_path)
    return [new_records[k] for k in sorted(new_records)]


def release_inputs_if_verified(
    release_enabled: bool,
    raw_paths: Iterable[Path],
    durable_root: Path,
    cohort_dir: Path,
    required_derived: Sequence[Path],
    origin: str,
    label: str = "",
    notes: dict[Path, str] | None = None,
) -> bool:
    """
    Always verify and record required_derived in cohort_dir/manifest.tsv.
    Delete raw_paths only when release_enabled is True and verification succeeds.
    """
    records = verify_and_record_derived(
        durable_root=durable_root,
        cohort_dir=cohort_dir,
        paths=required_derived,
        origin=origin,
        notes=notes,
    )
    tag = f" ({label})" if label else ""
    if not release_enabled:
        print(
            f"  [DerivedCache{tag}] Verified & recorded {len(records)} durable file(s) in {cohort_dir}; "
            "keeping raw/masked inputs on disk (pass --release-bams to release after verification).",
            flush=True,
        )
        return False

    durable_root_res = durable_root.resolve()
    removed = 0
    for p in raw_paths:
        if not (p.exists() or p.is_symlink()):
            continue
        if p.is_symlink():
            p.unlink(missing_ok=True)
            removed += 1
            continue
        p_res = p.resolve()
        if p_res.is_relative_to(durable_root_res):
            raise ValueError(f"Refusing to delete path inside durable derived root: {p_res}")
        if p.is_dir():
            import shutil
            shutil.rmtree(p)
        else:
            p.unlink(missing_ok=True)
        removed += 1
    print(
        f"  [DerivedCache{tag}] Verified & recorded {len(records)} durable file(s) in {cohort_dir}; "
        f"released {removed} raw/masked input path(s).",
        flush=True,
    )
    return True
