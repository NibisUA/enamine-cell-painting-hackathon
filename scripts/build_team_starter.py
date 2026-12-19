"""Build the shared team starter archive from the current repository state.

Run from the repository root: python scripts/build_team_starter.py

The archive carries code, documentation and computed results. It never carries
the provided experimental originals: those stay local until sharing terms are
settled, and the notebook downloads them from the organisers' Drive folder.
"""

import argparse
import hashlib
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_ARCHIVE = ROOT / "output/enamine-team-starter.zip"

# Explicit files, so nothing joins the archive by accident.
SINGLE_FILES = [
    "README.md", "AGENTS.md", "pyproject.toml", "uv.lock",
    "analysis/warmup.py", "analysis/main_task.py",
    "scripts/download_data.py", "scripts/check_setup.py", "scripts/validate_feature_order.py",
    "scripts/build_colab.py", "scripts/build_team_starter.py",
    "tests/test_warmup.py", "tests/test_main_task.py", "tests/test_colab.py",
    "notebooks/enamine_colab.ipynb",
    "data/metadata/plate_map.csv", "data/metadata/source_manifest.json",
    "data/metadata/README.md",
    "docs/enamine-spec.md", "docs/execution-plan.md", "docs/warmup-methods.md",
    "docs/main-task-results.md", "docs/first-results.md", "docs/interpretation.md",
    "docs/slides-outline.md",
    "docs/task-handoff.md", "docs/team-plan.md", "docs/colab.md", "docs/colab-run.md",
    "docs/audit-fixes.md", "docs/claude-review.md",
]
# Whole folders of computed output.
FOLDERS = ["results"]
# Nothing from these may ever enter the archive.
FORBIDDEN_PARTS = {"data/raw", "data/processed", "output", "tmp", ".venv", "__pycache__"}


def collect(root):
    paths = []
    for name in SINGLE_FILES:
        path = root / name
        if path.is_file():
            paths.append(path)
        else:
            print(f"skip (missing): {name}")
    for folder in FOLDERS:
        for path in sorted((root / folder).rglob("*")):
            if path.is_file():
                paths.append(path)
    chosen = []
    for path in paths:
        relative = path.relative_to(root).as_posix()
        if any(part in relative for part in FORBIDDEN_PARTS):
            raise ValueError(f"Refusing to package a restricted path: {relative}")
        chosen.append((path, relative))
    return chosen


def build(root, archive):
    entries = collect(root)
    archive.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as bundle:
        for path, relative in entries:
            bundle.write(path, relative)
    with zipfile.ZipFile(archive) as bundle:
        broken = bundle.testzip()
        if broken is not None:
            raise ValueError(f"Corrupt entry in archive: {broken}")
        packed = set(bundle.namelist())
    expected = {relative for _, relative in entries}
    if packed != expected:
        raise ValueError("Archive contents differ from the selected files")
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    print(f"{archive}")
    print(f"  files: {len(entries)}  bytes: {archive.stat().st_size}")
    print(f"  sha256: {digest}")
    return digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE)
    args = parser.parse_args()
    build(ROOT, args.archive.resolve())


if __name__ == "__main__":
    main()
