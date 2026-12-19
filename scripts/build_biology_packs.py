"""Create three self-contained handoffs without altering analytical results."""

from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile


ROOT = Path(__file__).resolve().parents[1]
PRESENTATION = Path.home() / "Downloads/Enamine Cell Painting Hackathon.pdf"
OUTPUT = ROOT / "output/biology-packs"


def main():
    common = {
        "materials/enamine_task.pdf": ROOT / "data/raw/enamine_task.pdf",
        "materials/Enamine Cell Painting Hackathon.pdf": PRESENTATION,
    }
    main_map = {
        "maps/CP_4T1_main_task_plate_map.xlsx": ROOT / "data/raw/main-task/CP_4T1_main_task_plate_map.xlsx",
        "maps/main_plate_map_verified.csv": ROOT / "results/metadata/main_plate_map_verified.csv",
    }
    bonus_map = {
        "maps/CP-MDA-MB_231_plate_map.xlsx": ROOT / "data/raw/bonus-task/CP-MDA-MB_231_plate_map.xlsx",
        "maps/bonus_plate_map_verified.csv": ROOT / "results/metadata/bonus_plate_map_verified.csv",
    }
    packs = [
        (1, "features", {
            **main_map, **bonus_map,
            "tables/top_changes.csv": ROOT / "results/warmup/top_changes.csv",
            "tables/feature_selection.csv": ROOT / "results/warmup/feature_selection.csv",
        }),
        (2, "compounds", {
            **main_map,
            "tables/feature_order_sensitivity.csv": ROOT / "results/validation/feature_order_sensitivity.csv",
            **{f"figures/{name}.png": ROOT / f"results/warmup/figures/{name}.png"
               for name in ["cell_counts", "effect_size", "reproducibility", "top_features_heatmap"]},
            **{f"tables/{name}.csv": ROOT / f"results/warmup/{name}.csv"
               for name in ["summary", "top_changes", "profiles", "normalized_wells", "replicate_correlations"]},
        }),
        (3, "compound-x", {
            **bonus_map,
            "figures/feature_profiles.png": ROOT / "results/bonus/feature_profiles.png",
            **{f"tables/{name}.csv": ROOT / f"results/bonus/{name}.csv"
               for name in ["feature_summary", "profiles", "normalized_wells"]},
        }),
    ]
    prepared = []
    for number, label, files in packs:
        entries = {name: path.read_bytes() for name, path in {**common, **files}.items()}
        for suffix, destination in [("task", "00_ПОЧНИ_ТУТ.txt"), ("answer", "01_МОЯ_ВІДПОВІДЬ.txt")]:
            text = (ROOT / f"docs/biology-briefs/biologist-{number}-{suffix}.txt").read_text(encoding="utf-8")
            entries[destination] = text.replace("\r\n", "\n").replace("\n", "\r\n").encode("utf-8-sig")
        prepared.append((number, label, entries))

    OUTPUT.mkdir(parents=True, exist_ok=True)
    for number, label, entries in prepared:
        target = OUTPUT / f"biologist-{number}-{label}.zip"
        temporary = target.with_suffix(".zip.tmp")
        with ZipFile(temporary, "w", ZIP_DEFLATED) as archive:
            for name, body in entries.items():
                archive.writestr(name, body)
        with ZipFile(temporary) as archive:
            assert archive.testzip() is None
            assert len(archive.namelist()) == len(set(archive.namelist())) == len(entries)
            for name, body in entries.items():
                assert archive.read(name) == body, f"Changed content: {name}"
            assert archive.read("00_ПОЧНИ_ТУТ.txt").decode("utf-8-sig").startswith(f"БІОЛОГ {number}")
        temporary.replace(target)
        print(f"OK {target.name}: {len(entries)} files, {target.stat().st_size:,} bytes; content verified")


if __name__ == "__main__":
    main()
