"""3段階のFDR閾値でedgeRとvoomの有意遺伝子集合を比較する。"""

import csv
from statistics import median

from .summarize import COHORTS, index, read


def assess(resolve):
    for cohort in COHORTS:
        edge_r = index(
            read(resolve(f"harmonized_{cohort}_edgeR.tsv")), "gene_id"
        )
        voom = index(read(resolve(f"harmonized_{cohort}_voom.tsv")), "gene_id")
        if len(edge_r) != 13415 or edge_r.keys() != voom.keys():
            raise ValueError(f"検定対象遺伝子の不一致: {cohort}")
        for cutoff in (0.01, 0.05, 0.1):
            edge_hits = {
                gene
                for gene, row in edge_r.items()
                if float(row["FDR"]) < cutoff
            }
            voom_hits = {
                gene
                for gene, row in voom.items()
                if float(row["adj.P.Val"]) < cutoff
            }
            union = edge_hits | voom_hits
            discordant = edge_hits ^ voom_hits
            differences = []
            opposite = 0
            for gene in discordant:
                x, y = float(edge_r[gene]["logFC"]), float(voom[gene]["logFC"])
                differences.append(abs(x - y))
                opposite += (x > 0) - (x < 0) != (y > 0) - (y < 0)
            percent = 100 * (len(discordant) / len(union)) if union else None
            delta_text = f"{median(differences):.5f}" if differences else "NA"
            yield {
                "cohort": cohort,
                "FDR_cutoff": cutoff,
                "edgeR": len(edge_hits),
                "voom": len(voom_hits),
                "both": len(edge_hits & voom_hits),
                "edgeR_only": len(edge_hits - voom_hits),
                "voom_only": len(voom_hits - edge_hits),
                "union": len(union),
                "discordant": len(discordant),
                "discordant_pct_union": f"{percent:.4f}"
                if percent is not None
                else "NA",
                "discordant_different_sign": opposite,
                "discordant_median_abs_log2FC_difference": delta_text,
            }


def write_sensitivity(stream, rows):
    rows = list(rows)
    writer = csv.DictWriter(
        stream, rows[0], delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)
