"""Generate or verify SHA-256 manifest.json for all tracked repository files."""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

from common import REPO_ROOT, require

MANIFEST_PATH = REPO_ROOT / "manifest.json"
EXCLUDE_DIRS = {".git", "__pycache__"}
EXCLUDE_FILES = {"manifest.json"}


def collect_files() -> list[Path]:
    files: list[Path] = []
    for p in sorted(REPO_ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(REPO_ROOT)
        if any(part in EXCLUDE_DIRS for part in rel.parts):
            continue
        if rel.name in EXCLUDE_FILES or rel.suffix == ".pyc":
            continue
        files.append(rel)
    return sorted(files, key=lambda x: x.as_posix())


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_manifest() -> dict[str, object]:
    entries = {rel.as_posix(): sha256_file(REPO_ROOT / rel) for rel in collect_files()}
    return {"schema": "pc-manifest/1", "file_count": len(entries), "sha256": entries}


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "verify"
    if mode == "generate":
        m = build_manifest()
        MANIFEST_PATH.write_text(
            json.dumps(m, indent=2, sort_keys=True, ensure_ascii=True) + "\n",
            encoding="utf-8",
        )
        print(f"MANIFEST_GENERATED count={m['file_count']}")
        return
    if mode == "verify":
        require(MANIFEST_PATH.is_file(), "manifest.json missing")
        stored = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
        actual = build_manifest()
        stored_map = stored.get("sha256", {})
        actual_map = actual["sha256"]
        missing = sorted(set(stored_map) - set(actual_map))
        extra = sorted(set(actual_map) - set(stored_map))
        mismatch = sorted(k for k in set(stored_map) & set(actual_map) if stored_map[k] != actual_map[k])
        if missing or extra or mismatch:
            raise RuntimeError(
                f"MANIFEST MISMATCH missing={missing} extra={extra} mismatch={mismatch}"
            )
        require(stored.get("file_count") == len(stored_map), "file_count mismatch")
        print(f"MANIFEST_VERIFIED count={len(stored_map)}")
        return
    raise RuntimeError(f"Unknown mode: {mode}")


if __name__ == "__main__":
    main()
