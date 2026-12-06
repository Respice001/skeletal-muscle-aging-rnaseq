"""参照表に保存された列を再計算結果と同じキーで照合する。"""

import csv
import json
from math import isclose
from pathlib import Path

from .summarize import audit
from .threshold_sensitivity import assess, write_sensitivity

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT / "reference"
TABLES = ROOT / "results/tables"


def model_path(name):
    if name == "wgcna_preservation_summary.tsv":
        return TABLES / "wgcna/preservation_summary.tsv"
    if name == "module_iterations.tsv":
        name = "module_downsampling_iterations.tsv"
    return TABLES / "three_cohort" / name.removeprefix("three_")


def compare_table(reference, actual, *, figure=False):
    with reference.open() as left, actual.open() as right:
        expected = csv.DictReader(left, delimiter="\t")
        observed = csv.DictReader(right, delimiter="\t")
        fields = expected.fieldnames
        if not set(fields).issubset(observed.fieldnames):
            raise ValueError(f"参照列が不足: {actual}")
        keys = [
            name
            for name in ("cohort", "iteration", "gene_id", "pathway", "module")
            if name in fields
        ]
        if not keys:
            raise ValueError(f"照合キーなし: {reference}")
        fresh = {}
        for row in observed:
            key = tuple(row[col] for col in keys)
            if key in fresh:
                raise ValueError(f"キー重複: {actual} {key}")
            fresh[key] = row
        order = iter(tuple(fresh))
        rows = exact = close = differences = 0
        examples = []
        for row in expected:
            rows += 1
            key = tuple(row[col] for col in keys)
            if figure and key != next(order):
                raise ValueError(f"図表の行順が不一致: {reference} {key}")
            other = fresh.pop(key)
            for field in fields:
                before, after = row[field], other[field]
                if before == after:
                    exact += 1
                    continue
                try:
                    x, y = float(before), float(after)
                    discrete = field in {
                        "both",
                        "edgeR",
                        "voom",
                        "edgeR_only",
                        "voom_only",
                        "union",
                        "same_direction_in_both",
                        "significant",
                        "significant_fraction",
                        "df",
                        "iteration",
                        "n",
                        "samples",
                        "Young",
                        "Old",
                        "common_genes",
                        "iterations",
                        "moduleSize",
                        "discovery_genes",
                        "edgeR_FDR05",
                        "voom_FDR05",
                        "medianRank.pres",
                        "FDR05_fraction",
                    }
                    if discrete:
                        equal = x == y
                    elif field == "logFC":
                        # 同一環境での再計算で観測した最大絶対差は約6.35e-6。
                        equal = isclose(x, y, rel_tol=0, abs_tol=1e-5)
                    elif figure:
                        equal = isclose(x, y, rel_tol=1e-5, abs_tol=1e-5)
                    elif field in {
                        "PValue",
                        "P.Value",
                        "FDR",
                        "adj.P.Val",
                        "GSEA_FDR",
                        "camera_FDR",
                        "PValue_HC3",
                        "FDR_HC3",
                    }:
                        equal = isclose(x, y, rel_tol=1e-5, abs_tol=0)
                    else:
                        equal = isclose(x, y, rel_tol=1e-5, abs_tol=1e-8)
                    if "FDR" in field or field == "adj.P.Val":
                        equal = equal and ((x < 0.05) == (y < 0.05))
                except ValueError:
                    equal = False
                if equal:
                    close += 1
                else:
                    differences += 1
                    if len(examples) < 3:
                        examples.append([key, field, before, after])
        if fresh:
            raise ValueError(f"余分なキー: {actual} {len(fresh)}")
    return {
        "rows": rows,
        "exact": exact,
        "within_tolerance": close,
        "differences": differences,
        "examples": examples,
    }


def verify_results(archived):
    folder = (
        ROOT / "results" / ("reference_check" if archived else "refit_check")
    )
    folder.mkdir(parents=True, exist_ok=True)
    models = REFERENCE / "input"
    results = {}
    if not archived:
        for ref in sorted(models.glob("*.tsv")):
            results[ref.name] = compare_table(ref, model_path(ref.name))
    resolve = (lambda name: models / name) if archived else model_path
    audit(resolve, folder)
    with (folder / "threshold_sensitivity.tsv").open("w", newline="") as out:
        write_sensitivity(out, assess(resolve))
    for ref in sorted((REFERENCE / "figure_tables").glob("*.tsv")):
        results[ref.name] = compare_table(ref, folder / ref.name, figure=True)
    (folder / "comparison.json").write_text(
        json.dumps(results, indent=2) + "\n"
    )
    if any(row["differences"] for row in results.values()):
        raise ValueError(f"参照値との差異: {folder / 'comparison.json'}")
    return folder
