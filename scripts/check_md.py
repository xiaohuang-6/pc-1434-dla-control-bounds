"""Markdown math-delimiter, hygiene, and leak checks for PC-1434 repository docs."""

from __future__ import annotations

import re
import sys
from pathlib import Path

from common import REPO_ROOT, require

LEAK_PATTERNS = [
    r"/global/homes/",
    r"/pscratch/",
    r"answer_keys",
    r"\.codex/physics-commons-traces",
    r"INC0268777",
    r"m5446",
    r"ghp_[A-Za-z0-9]{20,}",
    r"github_pat_[A-Za-z0-9_]{20,}",
]


def check_markdown_file(path: Path) -> None:
    text = path.read_text(encoding="utf-8")
    lines = text.splitlines()
    # Reject blockquote math fences (> ```math)
    for idx, line in enumerate(lines, 1):
        require(not re.match(r"^\s*>\s*```math\b", line), f"{path.name}:{idx}: > ```math forbidden")
    # Strip fenced code blocks before counting $ / $$
    in_fence = False
    stripped_lines: list[str] = []
    for line in lines:
        if re.match(r"^\s*```", line):
            in_fence = not in_fence
            continue
        if not in_fence:
            stripped_lines.append(line)
    require(not in_fence, f"{path.name}: unclosed code fence")
    body = "\n".join(stripped_lines)
    # Remove inline backtick spans before counting math delimiters
    body_no_code = re.sub(r"`[^`]*`", "", body)
    dd_count = len(re.findall(r"(?<!\\)\$\$", body_no_code))
    require(dd_count % 2 == 0, f"{path.name}: unbalanced $$ count={dd_count}")
    body_no_dd = re.sub(r"(?<!\\)\$\$", "", body_no_code)
    d_count = len(re.findall(r"(?<!\\)\$", body_no_dd))
    require(d_count % 2 == 0, f"{path.name}: unbalanced $ count={d_count}")


def check_repo_hygiene() -> tuple[int, int]:
    pyc_count = 0
    leak_hits = 0
    for p in sorted(REPO_ROOT.rglob("*")):
        rel = p.relative_to(REPO_ROOT)
        if ".git" in rel.parts:
            continue
        if p.suffix == ".pyc" or "__pycache__" in rel.parts:
            pyc_count += 1
            continue
        if p.is_file():
            require(p.suffix.lower() not in {".pdf", ".tex"}, f"Forbidden binary/TeX file: {rel}")
            if p.suffix in {".py", ".cpp", ".sh", ".md", ".json", ".jsonl", ".txt", ""}:
                if p.name == "check_md.py":
                    continue
                txt = p.read_text(encoding="utf-8", errors="ignore")
                for pat in LEAK_PATTERNS:
                    if re.search(pat, txt):
                        sys.stderr.write(f"LEAK HIT in {rel}: pattern {pat}\n")
                        leak_hits += 1
    return pyc_count, leak_hits


def main() -> None:
    for md in ["README.md", "proof.md", "log.md"]:
        p = REPO_ROOT / md
        if p.is_file():
            check_markdown_file(p)
    pyc_count, leak_hits = check_repo_hygiene()
    require(pyc_count == 0, f"PYC_COUNT={pyc_count}")
    require(leak_hits == 0, f"LEAK_HITS={leak_hits}")
    print(f"HYGIENE=PASS PYC_COUNT={pyc_count} LEAK_HITS={leak_hits}")


if __name__ == "__main__":
    main()
