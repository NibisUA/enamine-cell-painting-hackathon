"""Download the four publicly shared Enamine inputs without changing originals."""

import concurrent.futures
import hashlib
import json
import urllib.request
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCE_FOLDER = "https://drive.google.com/drive/folders/1MkE0jpASuoCsN_VYCDb9Z49ZVUOn98Vc"
FILES = [
    ("main-task/CP_4T1_main_task_plate_map.xlsx", "1p_IhlTaKNo8ddnknfTMf9Wrah8QtbUMt"),
    ("main-task/CP_4T1summary_by_well_raw_data_main_task.csv", "1DUcBlU2IqjcMqaCbD5fOm7C6X7aTI3kr"),
    ("bonus-task/CP_MDA_MB_231_summary_by_well_bonus_task.csv", "1fdbdP7uv3GbUwJlIIMeke8RWyhKxna4t"),
    ("bonus-task/CP-MDA-MB_231_plate_map.xlsx", "17k69USU66IcZKVTRNlClX3XpYJY6J826"),
]


def download(item):
    relative, drive_id = item
    path = ROOT / "data/raw" / relative
    url = f"https://drive.google.com/uc?export=download&id={drive_id}"
    if not path.exists():
        request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(request, timeout=45) as response:
            body = response.read(100_000_001)
        if len(body) > 100_000_000:
            raise ValueError(f"Input exceeds 100 MB: {relative}")
        if not body or body.lstrip().lower().startswith((b"<!doctype html", b"<html")):
            raise ValueError(f"Drive returned an empty or HTML response: {relative}")
        if path.suffix == ".xlsx" and not body.startswith(b"PK"):
            raise ValueError(f"Not an XLSX archive: {relative}")
        path.parent.mkdir(parents=True, exist_ok=True)
        # Exclusive creation preserves an input another agent may have saved meanwhile.
        with path.open("xb") as stream:
            stream.write(body)
    body = path.read_bytes()
    return {
        "path": path.relative_to(ROOT).as_posix(),
        "source_url": f"https://drive.google.com/file/d/{drive_id}/view",
        "bytes": len(body),
        "sha256": hashlib.sha256(body).hexdigest(),
    }


def main():
    manifest_path = ROOT / "data/metadata/source_manifest.json"
    previous = json.loads(manifest_path.read_text(encoding="utf-8")) if manifest_path.exists() else None
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        files = list(pool.map(download, FILES))
    if previous:
        expected = {item["path"]: item["sha256"] for item in previous["files"]}
        if any(expected.get(item["path"]) != item["sha256"] for item in files):
            raise ValueError("Local input differs from the recorded checksum; originals were not overwritten.")
    else:
        manifest = {
            "source_folder": SOURCE_FOLDER,
            "retrieved_utc": datetime.now(timezone.utc).isoformat(),
            "files": files,
        }
        manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for item in files:
        print(f"OK {item['path']} ({item['bytes']} bytes)")


if __name__ == "__main__":
    main()
