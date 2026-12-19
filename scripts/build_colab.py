"""Build a self-contained Colab from the authoritative local code and lockfile."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
FILES = [
    "pyproject.toml", "uv.lock", "analysis/warmup.py", "analysis/main_task.py", "analysis/primary_figure.py", "analysis/bonus_task.py",
    "scripts/download_data.py", "scripts/check_setup.py", "scripts/validate_feature_order.py",
    "scripts/check_position.py", "tests/test_warmup.py", "tests/test_main_task.py", "tests/test_primary_figure.py", "tests/test_bonus_task.py",
    "tests/test_position.py", "data/metadata/plate_map.csv",
    "data/metadata/source_manifest.json", "docs/warmup-methods.md", "docs/main-task-results.md", "docs/bonus-results.md",
]
RUN_COMMAND_CODE = '''import os

def run_command(args):
    # Colab's inline backend is absent from the isolated plotting environment.
    completed = subprocess.run(
        args, cwd=PROJECT, env={**os.environ, 'MPLBACKEND': 'Agg'},
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    print(completed.stdout, end='')
    completed.check_returncode()
'''


def markdown(text):
    return {"cell_type": "markdown", "metadata": {}, "source": text.splitlines(keepends=True)}


def code(text):
    return {"cell_type": "code", "metadata": {}, "source": text.splitlines(keepends=True),
            "execution_count": None, "outputs": []}


def main():
    payload = {name: (ROOT / name).read_text(encoding="utf-8") for name in FILES}
    hashes = {name: hashlib.sha256(body.encode()).hexdigest() for name, body in payload.items()}
    bootstrap = (
        "# Код і lockfile вбудовані в ноутбук: git clone і GitHub token не потрібні.\n"
        "from pathlib import Path\nimport hashlib, json, subprocess, sys\n"
        "PROJECT = Path('/content/enamine-cell-painting-hackathon')\n"
        f"FILES = {payload!r}\n"
        f"EXPECTED_SHA256 = {hashes!r}\n"
        "PROJECT.mkdir(parents=True, exist_ok=True)\n"
        "for name, text in FILES.items():\n"
        "    assert hashlib.sha256(text.encode()).hexdigest() == EXPECTED_SHA256[name]\n"
        "    path = PROJECT / name\n"
        "    path.parent.mkdir(parents=True, exist_ok=True)\n"
        "    path.write_text(text, encoding='utf-8')\n"
        "print('Підготовлено', len(FILES), 'файлів у', PROJECT)\n"
    )
    cells = [
        markdown("# Enamine: warm-up і профілі для біологів\n\n"
                 "Запустіть **Runtime → Run all**. CPU достатньо. Colab Pro працює в тому Google-акаунті, "
                 "де активована підписка; цей ноутбук не активує й не перевіряє її.\n\n"
                 "Він містить копію перевірюваного коду репозиторію та `uv.lock`, завантажує чотири "
                 "вхідні файли з виданої публічної Drive-папки, перевіряє їх SHA256 та запускає той самий аналіз. "
                 "GitHub token або монтування всього Google Drive для обчислень не потрібні. "
                 "Оригінали не змінюються.\n\n"
                 "Це технічна підготовка: остаточні механізми дії та біологічні висновки ще перевіряє команда. "
                 "Середовище Colab тимчасове: наприкінці завантажте ZIP із результатами."),
        markdown("## 1. Підготовка коду\n\nЦя клітинка згенерована `scripts/build_colab.py`. "
                 "Основні файли редагуються в репозиторії, після чого ноутбук перебудовується."),
        code(bootstrap),
        markdown("## 2. Встановлення зафіксованих залежностей\n\n"
                 "Розрахунки виконуються через uv в окремому середовищі, а не бібліотеками ядра Colab."),
        code(RUN_COMMAND_CODE + "\nrun_command([sys.executable, '-m', 'pip', 'install', '-q', 'uv==0.12.5'])\n"
             "UV = [sys.executable, '-m', 'uv']\n"
             "run_command(UV + ['sync', '--locked', '--python', sys.executable])\n"),
        markdown("## 3. Оригінали, карта та перевірки\n\n"
                 "Повторний запуск звіряє вже завантажені оригінали з контрольними сумами. "
                 "Якщо організатори замінять файл, перевірка повідомить про розбіжність."),
        code("run_command(UV + ['run', '--locked', 'python', 'scripts/download_data.py'])\n"
             "run_command(UV + ['run', '--locked', 'python', 'scripts/check_setup.py'])\n"
             "run_command(UV + ['run', '--locked', 'python', '-m', 'unittest', 'discover', '-s', 'tests', '-v'])\n"),
        markdown("## 4. Warm-up та окремий бонусний набір\n\n"
                 "Основний набір: усі 52 лунки, один список ознак. Бонус: лише 20 лунок H14-L17 "
                 "за наданою картою; до бонусу не застосовується поріг кореляції warm-up."),
        code("run_command(UV + ['run', '--locked', 'python', '-m', 'analysis.warmup'])\n"),
        markdown("## 5. Перегляд результатів\n\n"
                 "Прапорець r ≥ 0.8 відповідає інструкції та не встановлює механізм дії. "
                 "Усі повтори технічні. Біологам потрібні також CSV і пояснення методики."),
        code("import pandas as pd\nfrom IPython.display import display, Image\n"
             "display(pd.read_csv(PROJECT / 'results/warmup/summary.csv'))\n"
             "display(Image(filename=str(PROJECT / 'results/warmup/figures/cell_counts.png')))\n"
             "display(Image(filename=str(PROJECT / 'results/warmup/figures/effect_size.png')))\n"
             "display(Image(filename=str(PROJECT / 'results/warmup/figures/reproducibility.png')))\n"
             "display(Image(filename=str(PROJECT / 'results/warmup/figures/top_features_heatmap.png')))\n"),
        markdown("## 6. Перевірка стійкості відбору ознак\n\n"
                 "Третій фільтр лишає ту ознаку з корельованої пари, яку зустрічає першою, "
                 "тож склад 108 ознак залежить від порядку колонок. Ця клітинка проганяє warm-up "
                 "у прямому й зворотному порядку та показує, наскільки зсуваються числа. "
                 "Прапорці r >= 0.8 при цьому не змінюються."),
        code("run_command(UV + ['run', '--locked', 'python', 'scripts/validate_feature_order.py'])\n"
             "display(pd.read_csv(PROJECT / 'results/validation/feature_order_sensitivity.csv'))\n"),
        markdown("## 7. Основне завдання: порівняння сполук\n\n"
                 "Ті самі 108 ознак і ті самі z-профілі, що у warm-up. Кожен показник тут - вибір команди, "
                 "а не додаткова вимога ТЗ; обґрунтування й межі - у `docs/main-task-results.md`. "
                 "Відношення сигнал/розкид обмежує технічну, а не біологічну впевненість.\n\n"
                 "Перший малюнок - головний: 13 умов x 108 ознак із фіксованим порядком ознак, "
                 "а збоку в тих самих рядках сила ефекту по кожній лунці окремо і кількість клітин. "
                 "Обрізання шкали підписане числом і позначене крапкою в комірці."),
        code("run_command(UV + ['run', '--locked', 'python', '-m', 'analysis.main_task'])\n"),
        code("display(pd.read_csv(PROJECT / 'results/main/effect_measures.csv'))\n"
             "display(Image(filename=str(PROJECT / 'results/main/figures/primary_heatmap.png')))\n"
             "display(Image(filename=str(PROJECT / 'results/main/figures/signal_vs_noise.png')))\n"
             "display(Image(filename=str(PROJECT / 'results/main/figures/dose_response.png')))\n"
             "display(Image(filename=str(PROJECT / 'results/main/figures/structure_heatmap.png')))\n"
             "display(Image(filename=str(PROJECT / 'results/main/figures/pca_wells.png')))\n"
             "display(Image(filename=str(PROJECT / 'results/main/figures/condition_distances.png')))\n"),
        markdown("## 8. Позиційні перевірки планшета\n\n"
                 "Кожна з 13 умов займає рівно один ряд планшета, а чотири повтори - це чотири "
                 "сусідні колонки того ж ряду, тож доза й положення в цих даних не розділяються. "
                 "Ефект ряду перевірити не можна в принципі, а ефект стовпця можна: стовпці 2-5 "
                 "повністю перехрещені з умовою. Клітинка рахує перестановочний тест на стовпці "
                 "разом із межею чутливості. Деталі - розділ 7 `docs/main-task-results.md`."),
        code("run_command(UV + ['run', '--locked', 'python', 'scripts/check_position.py'])\n"
             "display(pd.read_csv(PROJECT / 'results/main/position_layout.csv'))\n"
             "display(pd.read_csv(PROJECT / 'results/main/position_columns.csv'))\n"
             "display(pd.read_csv(PROJECT / 'results/main/position_permutation.csv'))\n"),
        markdown("## 9. Бонус: окремі ознаки\n\n"
                 "19 ознак, 11 DMSO та по 3 повтори на дозу. Критерій warm-up r >= 0.8 сюди "
                 "**не застосовується** (офіційний PDF, с. 6): ознак лише 19, і ефект може сидіти "
                 "в кількох із них.\n\n"
                 "Клітинка рахує склад панелі, зчепленість кожної ознаки з густиною клітин (за "
                 "контрольними лунками, а не за всіма), відтворюваність напрямку на трьох повторах "
                 "і дозовий ряд кожної ознаки окремо. Наприкінці - порожній каркас для відхилення "
                 "класів A-E. Вибір класу виконує команда за даними й джерелами; код його не робить. "
                 "Деталі - `docs/bonus-results.md`."),
        code("run_command(UV + ['run', '--locked', 'python', '-m', 'analysis.bonus_task'])\n"
             "display(Image(filename=str(PROJECT / 'results/bonus/figures/bonus_features.png')))\n"
             "display(pd.read_csv(PROJECT / 'results/bonus/phenotype.csv'))\n"
             "display(pd.read_csv(PROJECT / 'results/bonus/class_elimination_template.csv'))\n"
             "display(Image(filename=str(PROJECT / 'results/bonus/feature_profiles.png')))\n"
             "display(pd.read_csv(PROJECT / 'results/bonus/feature_summary.csv'))\n"),
        markdown("## 10. Завантажити результати\n\n"
                 "ZIP містить результати, код, метадані та методику. "
                 "Експериментальні оригінали та середовище .venv в архів не додаються."),
        code("import zipfile\n"
             "archive = PROJECT / 'enamine-results.zip'\n"
             "with zipfile.ZipFile(archive, 'w', zipfile.ZIP_DEFLATED) as bundle:\n"
             "    for path in sorted((PROJECT / 'results').rglob('*')):\n"
             "        if path.is_file(): bundle.write(path, path.relative_to(PROJECT))\n"
             "    for name in FILES: bundle.write(PROJECT / name, name)\n"
             "print(archive, archive.stat().st_size, 'bytes')\n"
             "from google.colab import files\nfiles.download(str(archive))\n"),
    ]
    for i, cell in enumerate(cells):
        cell["id"] = f"enamine-{i:02}"
    notebook = {"nbformat": 4, "nbformat_minor": 5,
                "metadata": {"colab": {"name": "enamine_colab.ipynb", "provenance": []},
                             "kernelspec": {"display_name": "Python 3", "name": "python3"},
                             "language_info": {"name": "python"}, "enamine_source_sha256": hashes},
                "cells": cells}
    for cell in cells:
        if cell["cell_type"] == "code":
            compile("".join(cell["source"]), "colab-cell", "exec")
    path = ROOT / "notebooks/enamine_colab.ipynb"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(notebook, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(f"Built {path} with {len(cells)} cells; no saved outputs or credentials.")


if __name__ == "__main__":
    main()
