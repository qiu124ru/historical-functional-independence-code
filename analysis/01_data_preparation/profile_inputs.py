#!/usr/bin/env python3
"""Stream-profile the seven source CSV files without changing source data."""

from __future__ import annotations

import csv
import json
import math
import re
from collections import Counter
import os
from pathlib import Path


SOURCE_DIR = Path(os.environ.get("HARMONIZED_CSV_DIR", "data/harmonized_csv"))
OUT_JSON = Path("work/input_profile.json")
OUT_COLUMNS = Path("work/source_variable_inventory.csv")

MISSING = {"", "na", "n/a", "nan", "null", ".", ".a", ".b", ".c", ".d"}
INTEREST_RE = re.compile(
    r"(?:^|_)(?:id|wave|country|iwy|iwindy|year|age|gender|sex|educ|weight|wt|"
    r"adl|iadl|depend|walk|dress|bath|eat|bed|toil|phone|meds|money|shop|meal|housewk|"
    r"grip|chair|speed|sight|vision|hear|cogn|memory|recall|orient|ser7|cesd|eurod|"
    r"depress|intrinsic|capacity)(?:$|_)|"
    r"标识|波|国家|年份|年龄|性别|教育|权重|功能|依赖|认知|记忆|定向|抑郁|视力|听力|握力|步速|穿衣|洗澡|吃饭|上床|厕所|购物|药物|理财",
    re.IGNORECASE,
)


def split_header(header: str) -> tuple[str, str]:
    header = header.strip().lstrip("\ufeff")
    match = re.match(r"^([^ ]+)\s*(?:\((.*)\))?$", header)
    if not match:
        return header, ""
    return match.group(1).strip(), (match.group(2) or "").strip()


def as_number(value: str) -> float | None:
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except ValueError:
        return None


def main() -> None:
    sources = sorted(p for p in SOURCE_DIR.glob("*.csv") if not p.name.startswith("._"))
    profiles: dict[str, dict] = {}
    inventory_rows: list[dict[str, object]] = []

    for path in sources:
        study = path.stem.lower()
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader(handle)
            raw_headers = next(reader)
            parsed = [split_header(h) for h in raw_headers]
            ncol = len(parsed)
            count = [0] * ncol
            missing = [0] * ncol
            numeric = [0] * ncol
            minimum = [None] * ncol
            maximum = [None] * ncol
            values = [Counter() for _ in range(ncol)]
            overflow = [False] * ncol
            row_count = 0
            bad_width = 0

            for row in reader:
                row_count += 1
                if len(row) != ncol:
                    bad_width += 1
                    if len(row) < ncol:
                        row.extend([""] * (ncol - len(row)))
                    else:
                        row = row[:ncol]
                for index, raw in enumerate(row):
                    count[index] += 1
                    val = raw.strip()
                    if val.lower() in MISSING:
                        missing[index] += 1
                        continue
                    num = as_number(val)
                    if num is not None:
                        numeric[index] += 1
                        minimum[index] = num if minimum[index] is None else min(minimum[index], num)
                        maximum[index] = num if maximum[index] is None else max(maximum[index], num)
                    if not overflow[index]:
                        values[index][val] += 1
                        if len(values[index]) > 50:
                            overflow[index] = True
                            values[index].clear()

        base_names = [item[0] for item in parsed]
        duplicate_base_names = sorted(name for name, n in Counter(base_names).items() if n > 1)
        key_candidates = [name for name, label in parsed if re.search(r"id|标识|编码", name + " " + label, re.I)]
        profiles[study] = {
            "source_path": str(path),
            "file_size_bytes": path.stat().st_size,
            "rows": row_count,
            "columns": ncol,
            "bad_width_rows": bad_width,
            "duplicate_base_names": duplicate_base_names,
            "key_candidates": key_candidates,
            "interest_columns": [
                {"name": name, "label": label}
                for name, label in parsed
                if INTEREST_RE.search(name + " " + label)
            ],
        }

        for index, (name, label) in enumerate(parsed):
            observed = count[index] - missing[index]
            numeric_share = numeric[index] / observed if observed else None
            enumerated = "" if overflow[index] else json.dumps(values[index].most_common(), ensure_ascii=False)
            inventory_rows.append(
                {
                    "study": study,
                    "column_position": index + 1,
                    "source_header": raw_headers[index],
                    "source_name": name,
                    "source_label": label,
                    "n_rows": count[index],
                    "n_missing_standard_tokens": missing[index],
                    "missing_share_standard_tokens": missing[index] / count[index] if count[index] else None,
                    "numeric_share_among_observed": numeric_share,
                    "min_numeric": minimum[index],
                    "max_numeric": maximum[index],
                    "enumerated_values_if_le_50": enumerated,
                    "research_keyword_match": int(bool(INTEREST_RE.search(name + " " + label))),
                }
            )

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(profiles, ensure_ascii=False, indent=2), encoding="utf-8")
    with OUT_COLUMNS.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(inventory_rows[0]))
        writer.writeheader()
        writer.writerows(inventory_rows)

    print(json.dumps({k: {x: v[x] for x in ("rows", "columns", "bad_width_rows", "duplicate_base_names", "key_candidates")} for k, v in profiles.items()}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
