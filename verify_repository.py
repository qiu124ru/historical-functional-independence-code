#!/usr/bin/env python3
"""Run lightweight integrity, privacy and structure checks on the release."""

from __future__ import annotations

import ast
import csv
import hashlib
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parent
TEXT_SUFFIXES = {".py", ".r", ".md", ".txt", ".csv", ".cff", ".env"}
PRIVATE_PATH_PATTERNS = (
    re.compile(r"(?<![A-Za-z0-9])/(?:Users|home)/[^/\\s\"']+"),
    re.compile(r"(?<![A-Za-z0-9])/Volumes/[^/\\s\"']+"),
    re.compile(r"(?<![A-Za-z0-9])/private/var/[^/\\s\"']+"),
    re.compile(r"[A-Za-z]:\\\\Users\\\\[^\\\\s]+"),
    re.compile(r"~/(?:Desktop|Documents|Downloads|Library)/[^\\s\"']+"),
)
FORBIDDEN_ARTIFACTS = {".DS_Store", ".Rhistory", ".RData"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check_python_syntax() -> None:
    for path in ROOT.rglob("*.py"):
        ast.parse(path.read_text(encoding="utf-8"), filename=str(path))


def check_private_paths() -> None:
    for path in ROOT.rglob("*"):
        if not path.is_file() or path.suffix.lower() not in TEXT_SUFFIXES:
            continue
        # The checker necessarily contains generic path-pattern definitions.
        if path.name == "verify_repository.py":
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        for pattern in PRIVATE_PATH_PATTERNS:
            match = pattern.search(text)
            if match:
                raise RuntimeError(
                    f"Machine-specific path found in {path.relative_to(ROOT)}"
                )


def check_repository_artifacts() -> None:
    for path in ROOT.rglob("*"):
        if path.is_file() and path.name in FORBIDDEN_ARTIFACTS:
            raise RuntimeError(
                f"Local workspace artifact found: {path.relative_to(ROOT)}"
            )
        if path.is_dir() and path.name in {"__MACOSX", ".Rproj.user"}:
            raise RuntimeError(
                f"Local workspace directory found: {path.relative_to(ROOT)}"
            )


def check_source_data() -> None:
    forbidden_columns = {
        "person_id", "person_id_source", "mergeid", "hhidpn", "idauniq", "id"
    }
    for path in (ROOT / "source_data").glob("*.csv"):
        with path.open(newline="", encoding="utf-8-sig") as stream:
            header = next(csv.reader(stream))
        collision = forbidden_columns.intersection(
            column.strip().lower() for column in header
        )
        if collision:
            raise RuntimeError(
                f"Identifier-like columns {sorted(collision)} found in {path.name}"
            )


def check_manifest() -> None:
    manifest = ROOT / "SHA256SUMS.txt"
    if not manifest.exists():
        raise RuntimeError("SHA256SUMS.txt is missing")
    for line in manifest.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        expected, relative = line.split("  ", 1)
        path = ROOT / relative
        if not path.exists():
            raise RuntimeError(f"Manifest entry is missing: {relative}")
        if sha256(path) != expected:
            raise RuntimeError(f"Checksum mismatch: {relative}")


def main() -> None:
    check_python_syntax()
    check_private_paths()
    check_repository_artifacts()
    check_source_data()
    check_manifest()
    print("Repository verification passed.")


if __name__ == "__main__":
    main()
