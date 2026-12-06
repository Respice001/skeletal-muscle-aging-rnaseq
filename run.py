"""骨格筋の加齢解析と保存済み結果の検算を実行する。"""

import argparse
import fcntl
import os
import subprocess
from pathlib import Path

from sources.prepare import prepare

ROOT = Path(__file__).resolve().parent
STAGES = (
    "gestalt",
    "mayo",
    "wageningen",
    "compare_cohorts",
    "diagnostics",
    "discovery_network",
    "mayo_network",
    "wageningen_network",
    "module_sampling",
)


def render(tables, output, network=False):
    subprocess.run(
        ["Rscript", "--vanilla", "figures/render_figures.R", tables, output],
        check=True,
    )
    if network:
        subprocess.run(
            [
                "Rscript",
                "--vanilla",
                "figures/render_wgcna.R",
                "data/derived/wgcna/discovery.rds",
                output,
            ],
            check=True,
        )

    names = ["2", "3", "4", "S1", "S2"]
    if network:
        names.append("S3")
    for name in names:
        path = Path(output) / f"figure_{name}_R.pdf"
        with path.open("rb") as stream:
            if stream.read(5) != b"%PDF-":
                raise ValueError(f"PDFの生成を確認できません: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "command",
        nargs="?",
        default="all",
        choices=["all", "inputs", "reference", "figures", "verify"],
    )
    args = parser.parse_args()
    os.chdir(ROOT)
    os.environ.update(
        LC_ALL="C.UTF-8",
        TZ="UTC",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    if args.command == "inputs":
        prepare()
        return
    Path("results").mkdir(exist_ok=True)
    directory = os.open("results", os.O_RDONLY)
    try:
        try:
            fcntl.flock(directory, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit(
                "このディレクトリでは別の解析が実行中です。"
            ) from None
        execute(args.command)
    finally:
        os.close(directory)


def execute(command):
    if command == "all":
        prepare()
        Path("results/tables").mkdir(parents=True, exist_ok=True)
        Path("results/figures").mkdir(parents=True, exist_ok=True)
        for stage in STAGES:
            print(f"\n{stage}", flush=True)
            subprocess.run(
                ["Rscript", "--vanilla", f"analysis/{stage}.R"], check=True
            )

    from checks.compare import verify_results

    archived = command == "reference"
    tables = verify_results(archived)
    if command != "verify":
        output = (
            "results/reference_figures"
            if archived
            else "results/report_figures"
        )
        render(tables, output, network=not archived)


if __name__ == "__main__":
    main()
