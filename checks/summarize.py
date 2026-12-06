"""保存済みまたは再推定したモデルから図用統計量を検算する。"""

import csv
import json
from collections import defaultdict
from itertools import combinations
from math import exp, fsum, isclose, isfinite, sqrt

COHORTS = ("GESTALT_group", "Mayo", "Wageningen")
KEYS = {
    "MYH8": "ENSG00000133020",
    "TFAM": "ENSG00000108064",
    "PPARGC1A": "ENSG00000109819",
}
TGFA = "ENSG00000163235"
PATHS = (
    "OXIDATIVE_PHOSPHORYLATION",
    "TNFA_SIGNALING_VIA_NFKB",
    "INTERFERON_ALPHA_RESPONSE",
    "TGF_BETA_SIGNALING",
    "EPITHELIAL_MESENCHYMAL_TRANSITION",
    "MYOGENESIS",
)
MODULES = {"black", "blue", "brown", "green", "red", "turquoise", "yellow"}


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def index(rows, *cols):
    out = {}
    for row in rows:
        k = tuple(row[c] for c in cols)
        k = k[0] if len(k) == 1 else k
        if k in out:
            raise ValueError(f"Duplicate key: {k!r}")
        out[k] = row
    return out


def need(condition, name):
    if not condition:
        raise ValueError(f"Verification failed: {name}")


def num(x):
    v = float(x)
    need(isfinite(v), f"finite value {x!r}")
    return v


# パッケージの出力と独立にBH補正値を検算する。
def bh(p):
    need(all(0 <= x <= 1 for x in p), "p-value bounds")
    order = sorted(range(len(p)), key=p.__getitem__)
    out = [0.0] * len(p)
    cutoff = 1.0
    for j in range(len(p), 0, -1):
        i = order[j - 1]
        cutoff = min(cutoff, p[i] * len(p) / j)
        out[i] = cutoff
    return out


def check_bh(rows, p, adj, label):
    estimates = bh([num(r[p]) for r in rows])
    need(
        all(
            (
                isclose(num(r[adj]), a, rel_tol=1e-07, abs_tol=1e-12)
                for r, a in zip(rows, estimates)
            )
        ),
        f"{label}: BH from raw p-values",
    )


# 同順位には平均順位を与える。
def rank(x):
    order = sorted(range(len(x)), key=x.__getitem__)
    r = [0.0] * len(x)
    i = 0
    while i < len(x):
        j = i + 1
        while j < len(x) and x[order[j]] == x[order[i]]:
            j += 1
        mid = (i + 1 + j) / 2
        for k in range(i, j):
            r[order[k]] = mid
        i = j
    return r


def spearman(x, y):
    x, y = (rank(x), rank(y))
    m = (len(x) + 1) / 2
    x, y = ([a - m for a in x], [b - m for b in y])
    return fsum((a * b for a, b in zip(x, y))) / sqrt(
        fsum(a * a for a in x) * fsum(b * b for b in y)
    )


def save_tsv(out, name, rows):
    p = out / (name + ".tsv")
    with p.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def gene_tables(resolve):
    edge_r, voom = {}, {}
    overlaps, genes = [], []
    design = index(
        read(resolve("three_harmonized_cohort_summary.tsv")), "cohort"
    )
    for c in COHORTS:
        er, vr = (
            read(resolve(f"harmonized_{c}_{kind}.tsv"))
            for kind in ("edgeR", "voom")
        )
        check_bh(er, "PValue", "FDR", c + " edgeR")
        check_bh(vr, "P.Value", "adj.P.Val", c + " voom")
        edge_r[c], voom[c] = (index(er, "gene_id"), index(vr, "gene_id"))
        need(
            len(edge_r[c]) == 13415
            and edge_r[c].keys()
            == voom[c].keys()
            == edge_r[COHORTS[0]].keys(),
            c + " stable ID universe",
        )
        need(TGFA not in edge_r[c], c + " TGFA absent from tested universe")
        e_set = {g for g, r in edge_r[c].items() if num(r["FDR"]) < 0.05}
        v_set = {g for g, r in voom[c].items() if num(r["adj.P.Val"]) < 0.05}
        both, union = (e_set & v_set, e_set | v_set)
        counts = tuple(
            map(len, (e_set, v_set, both, e_set - v_set, v_set - e_set))
        )
        need(
            all(
                num(edge_r[c][g]["logFC"]) * num(voom[c][g]["logFC"]) > 0
                for g in both
            ),
            c + " direction agreement",
        )
        st = design[c]
        expected_design = {
            "GESTALT_group": (35, 17, 18, 0.722),
            "Mayo": (52, 29, 23, 0.254),
            "Wageningen": (38, 20, 18, 0.263),
        }
        need(
            (
                int(st["samples"]),
                int(st["Young"]),
                int(st["Old"]),
                round(num(st["median_logCPM_residual_SD"]), 3),
            )
            == expected_design[c],
            c + " published cohort design and residual SD",
        )
        need(
            tuple(map(int, (st["edgeR_FDR05"], st["voom_FDR05"])))
            == counts[:2],
            c + " upstream summary",
        )
        overlaps.append(
            {
                "cohort": c,
                "edgeR": counts[0],
                "voom": counts[1],
                "both": counts[2],
                "edgeR_only": counts[3],
                "voom_only": counts[4],
                "union": len(union),
                "jaccard": len(both) / len(union),
                "same_direction_in_both": len(both),
            }
        )
        for key, g in KEYS.items():
            r = voom[c][g]
            genes.append(
                {
                    "cohort": c,
                    "gene": key,
                    "gene_id": g,
                    "log2FC": num(r["logFC"]),
                    "ci_low": num(r["CI.L"]),
                    "ci_high": num(r["CI.R"]),
                    "bh_fdr": num(r["adj.P.Val"]),
                }
            )
    return design, overlaps, genes, edge_r, voom


def cohort_effects(edge_r, voom):
    ids = sorted(edge_r[COHORTS[0]])
    rank_rows = []
    for (a, b), target in zip(combinations(COHORTS, 2), (0.34, 0.344, 0.651)):
        rho = spearman(
            [num(edge_r[a][g]["logFC"]) for g in ids],
            [num(edge_r[b][g]["logFC"]) for g in ids],
        )
        need(round(rho, 3) == target, f"{a}/{b} rank agreement")
        rank_rows.append({"cohort_a": a, "cohort_b": b, "spearman_rho": rho})
    h = []
    for g in ids:
        ys = [num(voom[c][g]["logFC"]) for c in COHORTS]
        ses = [num(voom[c][g]["SE_moderated"]) for c in COHORTS]
        need(min(ses) > 0, "positive moderated SE")
        ws = [1 / s**2 for s in ses]
        avg = fsum((w * y for w, y in zip(ws, ys))) / fsum(ws)
        q = fsum((w * (y - avg) ** 2 for w, y in zip(ws, ys)))
        h.append(
            {
                "gene_id": g,
                "Q": q,
                "df": 2,
                "I2_percent": 100 * max(0.0, 1 - 2 / q) if q else 0.0,
                "p_value": exp(-q / 2),
            }
        )
    for row, fdr in zip(h, bh([r["p_value"] for r in h])):
        row["bh_fdr"] = fdr
    h_count = sum(r["bh_fdr"] < 0.05 for r in h)
    m = index(h, "gene_id")[KEYS["MYH8"]]
    need(
        h_count == 41
        and round(m["Q"], 2) == 45.31
        and (round(m["I2_percent"], 1) == 95.6)
        and isclose(m["bh_fdr"], 1.95e-06, rel_tol=0.003),
        "heterogeneity headline (MYH8 and BH family)",
    )
    return rank_rows, h, m, h_count


def pathway_table(resolve):
    report_path = []
    pathways = read(resolve("harmonized_hallmark_comparison.tsv"))
    for c in COHORTS:
        src = index((r for r in pathways if r["cohort"] == c), "pathway")
        cam = index(read(resolve(f"harmonized_{c}_camera.tsv")), "pathway")
        need(
            src.keys() == cam.keys() and len(cam) == 50, c + " Hallmark family"
        )
        for k in src:
            r = src[k]
            need(
                r["camera_direction"] == cam[k]["Direction"]
                and isclose(
                    num(r["camera_FDR"]), num(cam[k]["FDR"]), rel_tol=1e-12
                ),
                c + " camera equality " + k,
            )
        for k in PATHS:
            r = src["HALLMARK_" + k]
            report_path.append(
                {
                    field: r[field]
                    for field in (
                        "cohort",
                        "pathway",
                        "NES",
                        "GSEA_FDR",
                        "camera_direction",
                        "camera_FDR",
                    )
                }
            )
    return report_path


def network_table(resolve):
    grp = index(
        read(resolve("three_module_group_harmonized.tsv")), "cohort", "module"
    )
    preserve = {
        c: index(read(resolve(fn)), "module")
        for c, fn in [
            ("Mayo", "wgcna_preservation_summary.tsv"),
            ("Wageningen", "three_GSE159217_preservation_summary.tsv"),
        ]
    }
    net = []
    for c in COHORTS[1:]:
        check_bh(
            [grp[c, k] for k in MODULES], "PValue", "FDR", c + " fixed modules"
        )
        for k in sorted(MODULES):
            net.append(
                {
                    "cohort": c,
                    "module": k,
                    "group_fdr": num(grp[c, k]["FDR"]),
                    "Z_preservation": num(preserve[c][k]["Zsummary.pres"]),
                }
            )
    return net


def sampling_table(resolve):
    iterations = defaultdict(list)
    for r in read(resolve("module_iterations.tsv")):
        need(int(r["n"]) == 24, "sampling n=24")
        iterations[r["cohort"], int(r["iteration"])].append(r)
    need(
        set(iterations)
        == {(c, i) for c in COHORTS[1:] for i in range(1, 501)},
        "500 distinct draws per cohort",
    )
    tally = defaultdict(int)
    for (c, i), rows in iterations.items():
        need(
            len(rows) == 7 and {r["module"] for r in rows} == MODULES,
            f"{c}/{i} module family",
        )
        check_bh(rows, "PValue", "FDR", f"{c}/{i} BH")
        for r in rows:
            tally[c, r["module"]] += num(r["FDR"]) < 0.05
    orig = index(
        read(resolve("three_module_downsampling_summary.tsv")),
        "cohort",
        "module",
    )
    sample_rows = []
    for (c, k), n in sorted(tally.items()):
        need(
            int(orig[c, k]["iterations"]) == 500
            and isclose(
                num(orig[c, k]["FDR05_fraction"]), n / 500, abs_tol=1e-12
            ),
            f"{c}/{k} archived summary",
        )
        sample_rows.append(
            {
                "cohort": c,
                "module": k,
                "significant": n,
                "iterations": 500,
                "significant_fraction": n / 500,
            }
        )
    return sample_rows


def audit(resolve, out):
    out.mkdir(parents=True, exist_ok=True)
    design, overlaps, genes, edge_r, voom = gene_tables(resolve)
    rank_rows, heterogeneity, myh8, count = cohort_effects(edge_r, voom)
    for name, rows in [
        ("fig1_cohort_data", [design[c] for c in COHORTS]),
        ("fig2_call_overlap", overlaps),
        ("fig3_key_gene_intervals", genes),
        ("fig4_hallmark", pathway_table(resolve)),
        ("fig5_structure_and_scores", network_table(resolve)),
        ("fig6_sampling", sampling_table(resolve)),
        ("edgeR_rank_correlations", rank_rows),
        ("voom_heterogeneity", heterogeneity),
    ]:
        save_tsv(out, name, rows)
    result = {
        "status": "PASS",
        "starting_point": "model and permutation tables",
        "common_genes": len(heterogeneity),
        "TGFA_in_common_universe": False,
        "heterogeneity_BH_FDR_below_0.05": count,
        "MYH8": myh8,
        "downsampling_draws_per_cohort": 500,
        "figures_with_extracted_or_calculated_tables": 6,
    }
    (out / "verification.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )
    print(f"検算した共通遺伝子数 {len(heterogeneity):,}")
