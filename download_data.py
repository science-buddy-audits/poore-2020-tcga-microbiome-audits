#!/usr/bin/env python3
"""Deterministic public data fetcher for this audit cluster.

Reads data_manifest.json, downloads public datasets into ./data/_cache/ (deduplicated
by SHA-256), verifies every SHA-256 checksum, and stages files into ./data/<case_id>/.

Usage:
    uv run python download_data.py
    uv run python download_data.py --case case_01
    uv run python download_data.py --verify-only
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent
MANIFEST_PATH = REPO_ROOT / "data_manifest.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def stage_file(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists():
        dst.unlink()
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def download_http(url: str, dest: Path, *, expected_bytes: int = 0, max_attempts: int = 5) -> None:
    import random
    import time
    import urllib.error

    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    retry_statuses = {429, 500, 502, 503, 504}
    last_err: Exception | None = None
    for attempt in range(1, max_attempts + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "science-buddy-data-fetcher/1.0"})
            with urllib.request.urlopen(req, timeout=300) as resp, tmp.open("wb") as out:
                total = expected_bytes or int(resp.headers.get("Content-Length") or 0)
                downloaded = 0
                last_pct = -1
                while True:
                    chunk = resp.read(1 << 20)
                    if not chunk:
                        break
                    out.write(chunk)
                    downloaded += len(chunk)
                    if total > 10 * 1024 * 1024:
                        pct = min(100, int(downloaded * 100 / total))
                        if pct >= last_pct + 20 or pct == 100:
                            print(
                                f"    {dest.name}: {downloaded / (1024 * 1024):.1f} / {total / (1024 * 1024):.1f} MB ({pct}%)",
                                flush=True,
                            )
                            last_pct = pct
            tmp.replace(dest)
            return
        except urllib.error.HTTPError as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink(missing_ok=True)
            if exc.code not in retry_statuses or attempt == max_attempts:
                raise RuntimeError(
                    f"HTTP {exc.code} downloading {dest.name} from {url} after {attempt} attempt(s). "
                    f"Already-verified files are preserved; re-run download_data.py to resume."
                ) from exc
            ra_hdr = exc.headers.get("Retry-After") if exc.headers else None
            delay = None
            if ra_hdr:
                try:
                    delay = max(1.0, min(60.0, float(ra_hdr)))
                except ValueError:
                    delay = None
            if delay is None:
                delay = min(60.0, (2.0 ** attempt) + random.uniform(0.25, 1.25))
            print(f"    Transient HTTP {exc.code} for {dest.name}; retrying in {delay:.1f}s ({attempt}/{max_attempts})...", flush=True)
            time.sleep(delay)
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink(missing_ok=True)
            if attempt == max_attempts:
                raise RuntimeError(
                    f"Network error downloading {dest.name} from {url} after {attempt} attempt(s): {exc}. "
                    f"Already-verified files are preserved; re-run download_data.py to resume."
                ) from exc
            delay = min(60.0, (2.0 ** attempt) + random.uniform(0.25, 1.25))
            print(f"    Transient network error for {dest.name} ({exc}); retrying in {delay:.1f}s ({attempt}/{max_attempts})...", flush=True)
            time.sleep(delay)
    if last_err is not None:
        raise last_err


def fetch_git_file(
    repo_url: str,
    rel_in_case: str,
    cache_dir: Path,
    dest: Path,
    *,
    git_commit: str | None = None,
) -> None:
    repo_name = repo_url.rstrip("/").split("/")[-1].removesuffix(".git")
    cache_key = f"{repo_name}_{git_commit[:12]}" if git_commit else repo_name
    repo_cache = cache_dir / "repos" / cache_key
    if not repo_cache.exists():
        repo_cache.parent.mkdir(parents=True, exist_ok=True)
        if git_commit:
            repo_cache.mkdir(parents=True, exist_ok=True)
            try:
                subprocess.run(["git", "-C", str(repo_cache), "init", "-q"], check=True)
                subprocess.run(["git", "-C", str(repo_cache), "remote", "add", "origin", repo_url], check=True)
                subprocess.run(
                    ["git", "-C", str(repo_cache), "fetch", "--depth", "1", "origin", git_commit],
                    check=True,
                )
                subprocess.run(["git", "-C", str(repo_cache), "checkout", "-q", "FETCH_HEAD"], check=True)
            except subprocess.CalledProcessError:
                shutil.rmtree(repo_cache, ignore_errors=True)
                subprocess.run(["git", "clone", repo_url, str(repo_cache)], check=True)
                subprocess.run(["git", "-C", str(repo_cache), "checkout", "-q", git_commit], check=True)
        else:
            subprocess.run(
                ["git", "clone", "--depth", "1", repo_url, str(repo_cache)],
                check=True,
            )
    parts = Path(rel_in_case).parts
    inner_rel = Path(*parts[1:]) if len(parts) > 1 and parts[0] == repo_name else Path(rel_in_case)
    src = repo_cache / inner_rel
    if not src.is_file():
        raise FileNotFoundError(f"Expected {inner_rel} inside cloned repo {repo_url}")
    stage_file(src, dest)


def fetch_bioc_supplement(list_url: str, rel_in_case: str, cache_dir: Path, dest: Path) -> None:
    list_cache = cache_dir / "bioc" / (hashlib.sha256(list_url.encode()).hexdigest()[:16] + "_list.json")
    if not list_cache.is_file():
        download_http(list_url, list_cache)
    items = json.loads(list_cache.read_text(encoding="utf-8"))
    target_name = Path(rel_in_case).name
    for item in items if isinstance(items, list) else []:
        num_s = str(item.get("num", ""))
        orig = str(item.get("original_file", "")).split("/")[-1].replace(" ", "_")
        bioc_url = str(item.get("bioc_file", ""))
        if f"{num_s}_{orig}.bioc.json" == target_name and bioc_url:
            download_http(bioc_url, dest)
            return
    raise FileNotFoundError(f"Supplement {target_name} not found in BioC list {list_url}")


def fetch_gdc_uuid_map(dest: Path) -> None:
    """Fetch canonical TCGA case_id -> submitter_id TSV from the GDC API."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    filters = urllib.parse.quote(
        json.dumps(
            {
                "op": "in",
                "content": {"field": "project.program.name", "value": ["TCGA"]},
            }
        )
    )
    url = (
        "https://api.gdc.cancer.gov/cases"
        f"?filters={filters}&fields=case_id,project.project_id,submitter_id&format=TSV&size=50000"
    )
    tmp = dest.with_suffix(dest.suffix + ".raw")
    download_http(url, tmp)
    lines = [ln.strip() for ln in tmp.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    tmp.unlink(missing_ok=True)
    if len(lines) < 2 or "case_id" not in lines[0] or "submitter_id" not in lines[0]:
        raise RuntimeError("GDC UUID map response missing expected TSV header/rows")
    header, body = lines[0], sorted(set(lines[1:]))
    dest.write_text("\n".join([header, *body]) + "\n", encoding="utf-8")


def _verify_gdc_uuid_map_tsv(path: Path) -> bool:
    if not path.is_file():
        return False
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    return len(lines) >= 100 and "case_id" in lines[0] and "submitter_id" in lines[0]


def process_case(
    case_id: str,
    entries: list[dict[str, Any]],
    *,
    data_dir: Path,
    verify_only: bool = False,
) -> tuple[int, list[str]]:
    cache_dir = data_dir / "_cache"
    case_dir = data_dir / case_id
    failures: list[str] = []
    verified = 0

    for entry in entries:
        rel = entry["relative_path"]
        expected_sha = entry.get("sha256", "")
        url = entry.get("source_url", "")
        mode = entry.get("fetch_mode", "http")
        dst = case_dir / rel

        if dst.is_file() and (
            (expected_sha and sha256_file(dst) == expected_sha)
            or (mode == "gdc_uuid_map" and _verify_gdc_uuid_map_tsv(dst))
        ):
            verified += 1
            continue

        if verify_only:
            if not dst.is_file():
                failures.append(f"{case_id}/{rel}: missing")
            elif mode == "gdc_uuid_map":
                failures.append(f"{case_id}/{rel}: invalid GDC UUID map TSV")
            else:
                actual = sha256_file(dst)
                failures.append(f"{case_id}/{rel}: sha256 mismatch (got {actual[:12]}, want {expected_sha[:12]})")
            continue

        if mode == "gdc_uuid_map":
            gdc_cached = cache_dir / "gdc" / "gdc_case_uuid_to_barcode.tsv"
            if gdc_cached.is_file() and _verify_gdc_uuid_map_tsv(gdc_cached):
                stage_file(gdc_cached, dst)
                verified += 1
                continue
        else:
            cached = cache_dir / "by_sha" / expected_sha if expected_sha else None
            if cached and cached.is_file() and sha256_file(cached) == expected_sha:
                stage_file(cached, dst)
                verified += 1
                continue

        size_mb = entry.get("size_bytes", 0) / (1024 * 1024)
        size_note = f", ~{size_mb:.1f} MB" if size_mb >= 1.0 else ""
        print(f"[{case_id}] Fetching {rel} ({mode}{size_note}) ...", flush=True)
        try:
            if mode == "git":
                fetch_git_file(url, rel, cache_dir, dst, git_commit=entry.get("git_commit"))
            elif mode == "bioc":
                fetch_bioc_supplement(url, rel, cache_dir, dst)
            elif mode == "gdc_uuid_map":
                fetch_gdc_uuid_map(dst)
            else:
                download_http(url, dst, expected_bytes=int(entry.get("size_bytes", 0) or 0))
        except Exception as exc:
            failures.append(f"{case_id}/{rel}: download failed ({exc})")
            continue

        if mode == "gdc_uuid_map":
            if not _verify_gdc_uuid_map_tsv(dst):
                failures.append(f"{case_id}/{rel}: downloaded GDC UUID map failed TSV validation")
                continue
            stage_file(dst, gdc_cached)
        elif expected_sha:
            actual = sha256_file(dst)
            if actual != expected_sha:
                failures.append(
                    f"{case_id}/{rel}: sha256 mismatch after download "
                    f"(got {actual[:12]}, want {expected_sha[:12]})"
                )
                continue
            if cached is not None:
                stage_file(dst, cached)
        verified += 1

    return verified, failures


def _normalize_case_token(raw: str, available: set[str]) -> str:
    tok = raw.strip()
    if tok in available:
        return tok
    if tok.isdigit():
        cand = f"case_{int(tok):02d}"
        if cand in available:
            return cand
    if tok.endswith("_seed"):
        base = tok[: -len("_seed")]
        if base in available:
            return base
    return tok


def main() -> None:
    parser = argparse.ArgumentParser(description="Download and verify public audit datasets.")
    parser.add_argument("--manifest", type=Path, default=MANIFEST_PATH, help="Path to data_manifest.json")
    parser.add_argument("--data-dir", type=Path, default=REPO_ROOT / "data", help="Output data directory")
    parser.add_argument("--case", action="append", default=None, help="Restrict to specific case_id(s)")
    parser.add_argument("--verify-only", action="store_true", help="Verify existing files without downloading")
    args = parser.parse_args()

    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    cases: dict[str, list[dict[str, Any]]] = manifest.get("cases", {})
    available = set(cases.keys())

    if args.case:
        selected = [_normalize_case_token(c, available) for c in args.case]
        unknown = [c for c in selected if c not in available]
        if unknown:
            print(
                f"ERROR: unknown case(s): {', '.join(unknown)}. "
                f"Available: {', '.join(sorted(available))}",
                file=sys.stderr,
            )
            sys.exit(1)
    else:
        selected = sorted(cases.keys())

    total_ok = 0
    all_failures: list[str] = []
    for cid in selected:
        ok, fails = process_case(cid, cases[cid], data_dir=args.data_dir, verify_only=args.verify_only)
        total_ok += ok
        all_failures.extend(fails)

    print(f"Verified {total_ok} file(s); {len(all_failures)} failure(s).")
    if all_failures:
        for f in all_failures:
            print(f"  ERROR: {f}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
