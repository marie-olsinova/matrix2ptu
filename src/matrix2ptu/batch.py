"""Batch conversion: every .raw / streamed .obf in a folder, with shared settings.

    python -m matrix2ptu batch D:/data/2026-11-30 [--config shared.yaml] [--out D:/ptu]

For each acquisition:
  * a streamed .obf carries its own metadata; an .msr with the same name next
    to it is used as a cross-check;
  * a .raw needs the .msr of the same acquisition with the same name
    (Cell1.raw + Cell1.msr), or all metadata given in the shared config;
  * image .obf files (no photon events) and .msr files are not converted.

Each acquisition gets its own output folder <out>/<name>/ with the PTU files,
the conversion report and the configuration used.  One failing file does not
stop the batch.  A summary is written to <out>/batch_summary.csv (semicolon
separated, opens directly in Excel with Czech/European settings) and
<out>/batch_summary.json (with all warnings).
"""
from __future__ import annotations

import copy
import csv
import gc
import json
import os
import time

import yaml

from .config import config_from_dict
from .converter import convert, log

STREAM_EXT = (".raw", ".obf")


def _find_msr(stream_path: str) -> str | None:
    stem, _ = os.path.splitext(stream_path)
    folder = os.path.dirname(stream_path) or "."
    name = os.path.basename(stem).lower()
    for f in os.listdir(folder):
        s, e = os.path.splitext(f)
        if e.lower() == ".msr" and s.lower() == name:
            return os.path.join(folder, f)
    return None


def _match_msr_by_parameters(obf_path: str, cache: dict) -> str | None:
    """The .msr in the folder of a streamed .obf whose Imspector parameters equal
    the .obf's own, if exactly one does.  Used when no .msr has the same name,
    e.g. when both detectors streamed: Imspector then writes one .obf per
    detector and one .msr for the whole acquisition."""
    from .msr_meta import compare_metadata, read_msr_metadata
    folder = os.path.dirname(obf_path) or "."
    try:
        mo = read_msr_metadata(obf_path)
    except Exception:
        return None
    hits = []
    for f in sorted(os.listdir(folder)):
        if os.path.splitext(f)[1].lower() != ".msr":
            continue
        p = os.path.join(folder, f)
        if p not in cache:
            try:
                cache[p] = read_msr_metadata(p)
            except Exception:
                cache[p] = None
        if cache[p] is not None and not compare_metadata(mo, cache[p]):
            hits.append(p)
    return hits[0] if len(hits) == 1 else None


def find_inputs(folder: str, recursive: bool = False) -> tuple[list[dict], list[dict]]:
    """Return (acquisitions to convert, skipped files with the reason)."""
    from .obf import find_event_stream
    if not os.path.isdir(folder):
        raise ValueError(f"not a folder: {folder}")
    paths = []
    if recursive:
        for root, dirs, files in os.walk(folder):
            dirs[:] = sorted(d for d in dirs if d != "matrix2ptu_out")
            paths += [os.path.join(root, f) for f in sorted(files)]
    else:
        paths = [os.path.join(folder, f) for f in sorted(os.listdir(folder))]
    todo, skipped = [], []
    msr_cache = {}
    for p in paths:
        ext = os.path.splitext(p)[1].lower()
        if not os.path.isfile(p) or ext not in STREAM_EXT:
            continue
        kind = ext[1:]
        if kind == "obf":
            try:
                find_event_stream(p)
            except Exception as e:      # image .obf, compressed stream, damaged file
                skipped.append({"file": p, "reason": f"not a streamed .obf with photon events: {e}"})
                continue
        msr, how = _find_msr(p), "same name"
        if msr is None and kind == "obf":
            msr, how = _match_msr_by_parameters(p, msr_cache), "same Imspector parameters"
        todo.append({"file": p, "kind": kind, "msr": msr, "msr_match": how if msr else ""})
    # output folder names: file name without extension, unique within the batch
    stems = {}
    for t in todo:
        rel = os.path.relpath(os.path.splitext(t["file"])[0], folder)
        stems.setdefault(rel.lower(), []).append(t)
    for rel, items in stems.items():
        for t in items:
            r = os.path.relpath(os.path.splitext(t["file"])[0], folder)
            t["name"] = r if len(items) == 1 else f"{r}_{t['kind']}"
    return todo, skipped


def single_file_config(stream: str, out_dir: str | None = None,
                       config_path: str | None = None, msr: str | None = None) -> tuple[dict, str]:
    """Configuration for converting one .raw / streamed .obf without writing a
    YAML file: the .msr is paired as in the batch (same name, or for a streamed
    .obf the .msr with the same Imspector parameters), everything else is
    'auto'.  Output: <folder>/matrix2ptu_out/<name>/ unless out_dir is given.
    Returns (merged configuration, how the .msr was found)."""
    from .obf import find_event_stream
    ext = os.path.splitext(stream)[1].lower()
    if ext not in STREAM_EXT:
        raise ValueError(f"not a .raw or streamed .obf file: {stream}")
    if not os.path.isfile(stream):
        raise ValueError(f"file not found: {stream}")
    kind = ext[1:]
    if kind == "obf":
        find_event_stream(stream)       # clear error for an image .obf
    how = "given (--msr)" if msr else ""
    if msr is None:
        msr, how = _find_msr(stream), "same name"
        if msr is None and kind == "obf":
            msr, how = _match_msr_by_parameters(stream, {}), "same Imspector parameters"
        if msr is None:
            how = "none found"
    user = _load_shared(config_path)
    user["input"] = {kind: stream, "msr": msr}
    out = user.setdefault("output", {})
    name = os.path.splitext(os.path.basename(stream))[0]
    base = out_dir or out.get("directory") or os.path.join(os.path.dirname(stream) or ".", "matrix2ptu_out")
    out["directory"] = os.path.join(base, name)
    return config_from_dict(user), how


def _load_shared(config_path: str | None) -> dict:
    if not config_path:
        return {}
    with open(config_path, encoding="utf-8") as f:
        user = yaml.safe_load(f) or {}
    if any(v for v in (user.get("input") or {}).values()):
        raise ValueError("the batch configuration must not name input files (section 'input'); "
                         "the batch finds them in the folder")
    user.pop("input", None)
    return user


def run_batch(folder: str, out_dir: str | None = None, config_path: str | None = None,
              recursive: bool = False, validate: bool = False, run_flopa: bool = True,
              overwrite: bool = False, dry_run: bool = False, keep_all_photons: bool = False) -> dict:
    shared = _load_shared(config_path)
    if keep_all_photons:
        shared.setdefault("output", {})["drop_outside_line_windows"] = False
    config_from_dict({**copy.deepcopy(shared), "input": {"raw": "check.raw"}})   # unknown keys -> error now
    out_dir = out_dir or (shared.get("output") or {}).get("directory") or os.path.join(folder, "matrix2ptu_out")
    todo, skipped = find_inputs(folder, recursive)
    os.makedirs(out_dir, exist_ok=True)
    log(f"batch: {len(todo)} acquisitions in {folder}, {len(skipped)} files skipped; output in {out_dir}")
    for s in skipped:
        log(f"  skipped {s['file']}: {s['reason']}")

    rows = []
    for i, t in enumerate(todo, 1):
        log(f"=== [{i}/{len(todo)}] {t['file']}"
            + (f" (+ {os.path.basename(t['msr'])}, {t['msr_match']})" if t["msr"] else ""))
        user = copy.deepcopy(shared)
        user["input"] = {t["kind"]: t["file"], "msr": t["msr"]}
        out = user.setdefault("output", {})
        out["directory"] = os.path.join(out_dir, t["name"])
        out["basename"] = None
        if overwrite:
            out["overwrite"] = True
        row = {"file": t["file"], "kind": t["kind"], "msr": t["msr"] or "", "status": "",
               "detector": "", "measurement": "", "photons": "", "photons_outside_line_windows": "", "outside_removed": "",
               "warnings": 0, "validation": "", "seconds": "", "output_dir": out["directory"],
               "error": "", "warning_texts": []}
        t0 = time.time()
        res = None
        try:
            cfg = config_from_dict(user)
            os.makedirs(out["directory"], exist_ok=True)
            with open(os.path.join(out["directory"], "config_used.yaml"), "w", encoding="utf-8") as f:
                yaml.safe_dump(cfg, f, sort_keys=False, allow_unicode=True)
            res = convert(f"batch:{t['file']}", only_validate_inputs=dry_run,
                          keep_validation_data=validate and not dry_run, cfg=cfg)
            rep = res["report"]
            olw = rep["derived"]["photons_outside_line_windows"]
            row.update(status="checked (dry run)" if dry_run else "converted",
                       photons=rep["raw_summary"]["photons"],
                       measurement=rep["derived"]["measurement"],
                       detector=(rep["parameters"].get("detector") or {}).get("value") or "",
                       photons_outside_line_windows=("n/a" if olw["photons_outside_total"] is None
                                                     else olw["photons_outside_total"]),
                       outside_removed="yes" if olw["dropped"] else "no",
                       warnings=len(rep["warnings"]), warning_texts=list(rep["warnings"]))
            if validate and not dry_run:
                from .validate import validate as run_validation
                v = run_validation(res, run_flopa=run_flopa)
                failed = [c["check"] for c in v["checks"] if c["passed"] is False]
                row["validation"] = "PASS" if not failed else "FAILED: " + ", ".join(failed)
        except Exception as e:
            if os.environ.get("MATRIX2PTU_DEBUG"):
                raise
            row.update(status="failed", error=str(e))
            log(f"  FAILED: {e}")
        finally:
            res = None
            gc.collect()
        row["seconds"] = round(time.time() - t0, 1)
        rows.append(row)

    cols = [c for c in rows[0] if c != "warning_texts"] if rows else ["file"]
    with open(os.path.join(out_dir, "batch_summary.csv"), "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter=";", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    summary = {"folder": folder, "output": out_dir, "shared_config": config_path,
               "acquisitions": rows, "skipped": skipped}
    with open(os.path.join(out_dir, "batch_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False, default=str)

    n_fail = sum(r["status"] == "failed" for r in rows)
    n_vfail = sum(r["validation"].startswith("FAILED") for r in rows)
    log(f"batch finished: {len(rows) - n_fail} of {len(rows)} converted, {n_fail} failed, "
        f"{len(skipped)} skipped" + (f", validation failed for {n_vfail}" if n_vfail else ""))
    for r in rows:
        if r["status"] == "failed":
            log(f"  FAILED {r['file']}: {r['error']}")
    log(f"summary: {os.path.join(out_dir, 'batch_summary.csv')}")
    summary["n_failed"] = n_fail
    summary["n_validation_failed"] = n_vfail
    return summary
