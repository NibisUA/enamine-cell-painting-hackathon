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
            # Групи "об'єкт x канал" - готовий кістяк для словника ознак.
            "tables/structure_summary.csv": ROOT / "results/main/structure_summary.csv",
            # Склад панелі бонуса: інші об'єкти й канали, ніж у головному досліді.
            "tables/bonus_panel_inventory.csv": ROOT / "results/bonus/panel_inventory.csv",
        }),
        (2, "compounds", {
            **main_map,
            "tables/feature_order_sensitivity.csv": ROOT / "results/validation/feature_order_sensitivity.csv",
            "materials/main-task-results.md": ROOT / "docs/main-task-results.md",
            **{f"figures/{name}.png": ROOT / f"results/warmup/figures/{name}.png"
               for name in ["cell_counts", "effect_size", "reproducibility", "top_features_heatmap"]},
            **{f"tables/{name}.csv": ROOT / f"results/warmup/{name}.csv"
               for name in ["summary", "top_changes", "profiles", "normalized_wells", "replicate_correlations"]},
            # Основне завдання: головний малюнок, решта графіків і числа під ними.
            **{f"figures/{name}.png": ROOT / f"results/main/figures/{name}.png"
               for name in ["primary_heatmap", "dose_response", "signal_vs_noise",
                            "condition_distances", "structure_heatmap", "pca_wells"]},
            **{f"tables/{name}.csv": ROOT / f"results/main/{name}.csv"
               for name in ["effect_measures", "condition_separation", "dose_response",
                            "structure_summary", "replicate_dropout", "well_diagnostics",
                            "primary_figure_stats", "position_layout", "position_columns",
                            "position_permutation"]},
        }),
        (3, "compound-x", {
            **bonus_map,
            "figures/feature_profiles.png": ROOT / "results/bonus/feature_profiles.png",
            "figures/bonus_features.png": ROOT / "results/bonus/figures/bonus_features.png",
            "materials/bonus-results.md": ROOT / "docs/bonus-results.md",
            **{f"tables/{name}.csv": ROOT / f"results/bonus/{name}.csv"
               for name in ["feature_summary", "profiles", "normalized_wells",
                            "phenotype", "count_coupling", "replicate_reliability",
                            "dose_profile", "panel_inventory"]},
            # Каркас лежить у корені архіву: його треба заповнити, а не лише прочитати.
            "02_КАРКАС_КЛАСІВ.csv": ROOT / "results/bonus/class_elimination_template.csv",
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
