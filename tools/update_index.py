"""Refresh one source/result mapping while keeping the frozen hashes intact."""
import argparse
import csv
import os
from pathlib import Path, PurePosixPath
from archive import ROOT, rows, safe, checksum, ensure


def update(file, source=None):
    index = ROOT / "index/files.csv"
    data = rows(index)
    names = list(data[0])
    relative = Path(file).as_posix()
    parts = PurePosixPath(relative).parts
    path = safe(ROOT, relative)
    ensure(path.is_file() and not path.is_symlink(), "Use a regular file inside the repository")
    ensure(parts[0] in ("modules", "docs") and not set(parts) & {"archive", "manifest"} and
           not any(k.startswith(".") for k in parts), "Use a module source, result or document")
    ensure(path.stat().st_size < 50 * 2**20 and path.suffix.lower() not in
           {".pem", ".key", ".zst", ".pyc"}, "Check file type and size")
    record = next((r for r in data if r["repository"] == relative), None)
    if record is None:
        ensure(source is not None, "New entry needs --source ORIGINAL/RELATIVE/PATH")
        origin = Path(source).as_posix()
        safe(ROOT, origin)
        ensure(not any(r["source"].casefold() == origin.casefold() or
                       r["repository"].casefold() == relative.casefold() for r in data),
               "Duplicate mapping")
        record = dict(source=origin, repository=relative, source_sha256=checksum(path))
        data.append(record)
    else:
        ensure(source is None, "Cannot change an existing source mapping")
    record.update(bytes=str(path.stat().st_size), sha256=checksum(path))
    temp = index.with_suffix(".csv.tmp")
    with temp.open("x", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, names, lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(data, key=lambda row: row["source"]))
    os.replace(temp, index)
    print("Updated working index only:", relative, record["sha256"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", help="Path relative to the repository root")
    parser.add_argument("--source", help="Original relative path for a new entry")
    args = parser.parse_args()
    update(args.file, args.source)
