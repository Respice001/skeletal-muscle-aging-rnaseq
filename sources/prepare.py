"""配布ファイルとその派生入力を、記録したハッシュに基づいて準備する。"""

import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import tarfile
from contextlib import contextmanager
from pathlib import Path
from tempfile import NamedTemporaryFile

SOURCES = Path(__file__).resolve().parent
GESTALT = Path("data/metadata.csv")
WAGENINGEN = Path("data/external/GSE159217")


def verify(path, record):
    if Path(record["path"]) == GESTALT:
        # 既存CSVの行順と改行コードに依存せず、参加者と属性を照合する。
        reference = json.loads(
            (SOURCES / "gestalt_metadata_semantic.json").read_text()
        )
        with path.open(encoding="utf-8-sig", newline="") as stream:
            rows = sorted(
                tuple(row[field] for field in reference["fields"])
                for row in csv.DictReader(stream)
            )
        canonical = json.dumps(rows, separators=(",", ":")).encode()
        if (
            len(rows) == reference["rows"]
            and hashlib.sha256(canonical).hexdigest()
            == reference["canonical_sha256"]
        ):
            return
    elif path.stat().st_size == record["bytes"]:
        with path.open("rb") as stream:
            if (
                hashlib.file_digest(stream, "sha256").hexdigest()
                == record["sha256"]
            ):
                return
    raise ValueError(f"入力の照合に失敗: {record['path']}")


@contextmanager
def verified_target(record):
    target = Path(record["path"])
    if target.exists():
        verify(target, record)
        yield None
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=target.parent, delete=False) as stream:
        temporary = Path(stream.name)
    try:
        yield temporary
        verify(temporary, record)
        # 同時実行時も別プロセスが先に確定した入力を上書きしない。
        try:
            os.link(temporary, target)
        except FileExistsError:
            verify(target, record)
    finally:
        temporary.unlink(missing_ok=True)


def matrix_fields(path):
    with gzip.open(path, "rt") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def sample_field(matrix, key, prefix=""):
    return next(
        row[1:]
        for row in matrix
        if len(row) > 1 and row[0] == key and row[1].startswith(prefix)
    )


def characteristic(matrix, prefix):
    values = sample_field(matrix, "!Sample_characteristics_ch1", prefix)
    return [value.split(": ", 1)[1] for value in values]


def write_metadata(record, matrix_path):
    with verified_target(record) as target:
        if target is None:
            return
        matrix = matrix_fields(matrix_path)
        ids = sample_field(matrix, "!Sample_geo_accession")
        with target.open("w", newline="") as stream:
            writer = csv.writer(stream)
            if Path(record["path"]) == GESTALT:
                writer.writerow(["sample_id", "age", "gender"])
                writer.writerows(
                    zip(
                        ids,
                        map(int, characteristic(matrix, "age: ")),
                        characteristic(matrix, "gender: "),
                        strict=True,
                    )
                )
                return
            writer.writerow(
                [
                    "sample_id",
                    "title",
                    "group",
                    "sex",
                    "count_file",
                    "source_url",
                ]
            )
            for gsm, title, group, sex, url in zip(
                ids,
                sample_field(matrix, "!Sample_title"),
                characteristic(matrix, "age group: "),
                characteristic(matrix, "Sex: "),
                sample_field(matrix, "!Sample_supplementary_file_1"),
                strict=True,
            ):
                name = url.rsplit("/", 1)[-1]
                count_file = WAGENINGEN / "raw_counts" / name
                if not name.startswith(gsm + "_") or not count_file.is_file():
                    raise ValueError(f"カウントファイルの不一致: {name}")
                writer.writerow(
                    [
                        gsm,
                        title,
                        group.replace("Older", "Old"),
                        sex,
                        str(count_file),
                        url.replace("ftp://", "https://"),
                    ]
                )


def prepare():
    records = json.loads((SOURCES / "inputs.json").read_text())
    archives = {}
    matrices = {}
    urls = {}
    seen = set()
    for record in records:
        path = Path(record["path"])
        if path in seen or not path.resolve().is_relative_to(
            Path("data").resolve()
        ):
            raise ValueError(f"入力パスの重複または範囲外: {path}")
        seen.add(path)
        url, _, fragment = record["url"].partition("#")
        if not fragment:
            urls[url] = path
            with verified_target(record) as target:
                if target is not None:
                    print(f"取得中 {path}", flush=True)
                    subprocess.run(
                        [
                            "curl",
                            "--proto",
                            "=https",
                            "--proto-redir",
                            "=https",
                            "--fail",
                            "--location",
                            "--silent",
                            "--show-error",
                            "--retry",
                            "2",
                            "--connect-timeout",
                            "20",
                            "--max-time",
                            "420",
                            "--output",
                            str(target),
                            url,
                        ],
                        check=True,
                    )
        elif url.endswith(".tar"):
            archives.setdefault(url, {})[fragment] = record
        else:
            matrices[url] = record

    for url, members in archives.items():
        remaining = dict(members)
        with tarfile.open(urls[url]) as archive:
            for member in archive:
                if not member.isfile() or member.name not in remaining:
                    raise ValueError(f"未登録のアーカイブ項目: {member.name}")
                with verified_target(remaining.pop(member.name)) as target:
                    if target is not None:
                        with (
                            archive.extractfile(member) as source,
                            target.open("wb") as out,
                        ):
                            shutil.copyfileobj(source, out)
        if remaining:
            raise ValueError(f"アーカイブに不足: {sorted(remaining)}")

    for url, record in matrices.items():
        write_metadata(record, urls[url])
    print(f"照合完了 {len(records)} 件")
