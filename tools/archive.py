"""Verify the frozen research archive or materialize its original relative paths.

Python 3.9+. The quick audit and working layout need only the standard library.
Archive verification and restoration require zstandard. Fetching requires gh.
"""
import argparse
import csv
import hashlib
import posixpath
import re
from pathlib import Path, PurePosixPath
from urllib.parse import unquote
import shutil
import subprocess
import sys
import tarfile

ROOT = Path(__file__).resolve().parents[1]
REMOTE = "z17834908-bot/alpha5beta1-peptide"
TAG = "archive-20261215"


def ensure(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src))


def safe(root, relative):
    parts = PurePosixPath(relative).parts
    ensure(parts and not relative.startswith("/") and ".." not in parts and
           "\\" not in relative and ":" not in relative, f"Unsafe name: {relative}")
    p = root.joinpath(*parts)
    ensure(root.resolve() in p.resolve().parents, f"Outside destination: {p}")
    return p


def checksum(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def verify(path, row):
    ensure(path.is_file() and not path.is_symlink(), f"Missing or linked file: {path}")
    ensure(path.stat().st_size == int(row["bytes"]) and checksum(path) == row["sha256"],
           f"Changed file: {path}")


def manifests(packages):
    sources = set()
    for a in packages:
        f = safe(ROOT, a["manifest"])
        ensure(checksum(f) == a["manifest_sha256"], f"Manifest changed: {f}")
        entries = rows(f)
        ensure(len(entries) == int(a["files"]) and
               sum(int(e["bytes"]) for e in entries) == int(a["raw_bytes"]),
               f"Invalid totals: {f}")
        for e in entries:
            key = e["source"].casefold()
            ensure(key not in sources, f"Duplicate archive member: {key}")
            sources.add(key)
    return len(sources)


def get_archive(a, external, fetch):
    dest = ROOT / "modules" / a["module"] / "archive"
    name = a["archive"]
    path = safe(dest, name)
    if external and (external / name).is_file():
        path = safe(external, name)
    if not path.exists() and fetch:
        dest.mkdir(parents=True, exist_ok=True)
        subprocess.run(["gh", "release", "download", TAG, "--repo", REMOTE,
                        "--pattern", name, "--dir", str(dest)], check=True)
    ensure(path.is_file(), f"Missing {name}. Use --from-dir or --fetch.")
    ensure(path.stat().st_size == int(a["packed_bytes"]) and
           checksum(path) == a["sha256"], f"Bad archive checksum: {name}")
    return path


def stream_archive(a, path, output=None):
    import zstandard

    wanted = {r["source"]: r for r in rows(safe(ROOT, a["manifest"]))}
    with path.open("rb") as fh, zstandard.ZstdDecompressor().stream_reader(fh) as reader:
        with tarfile.open(fileobj=reader, mode="r|", bufsize=1024 * 1024) as arc:
            for member in arc:
                rec = wanted.pop(member.name, None)
                ensure(rec is not None and member.isfile() and
                       int(rec["bytes"]) == member.size, f"Unexpected entry: {member.name}")
                target = safe(output, member.name) if output else None
                if target:
                    target.parent.mkdir(parents=True, exist_ok=True)
                writer = target.open("xb") if target else None
                h = hashlib.sha256()
                try:
                    with arc.extractfile(member) as content:
                        for chunk in iter(lambda: content.read(1024 * 1024), b""):
                            h.update(chunk)
                            if writer:
                                writer.write(chunk)
                finally:
                    if writer:
                        writer.close()
                ensure(h.hexdigest() == rec["sha256"], f"Corrupt entry: {member.name}")
    ensure(not wanted, f"Missing entries in {path.name}: {len(wanted)}")
    print("OK", a["archive"], a["files"], flush=True)


def work_copy(row, dest, by_repo):
    src = safe(ROOT, row["repository"])
    if src.suffix.lower() != ".md":
        with dest.open("xb") as h, src.open("rb") as initial:
            shutil.copyfileobj(initial, h)
        return

    # Git-readable notes are rebased once more for the old script layout.
    def link(m):
        href = m[1]
        if href.startswith(("http:", "https:", "mailto:", "#", "=")):
            return m.group()
        name, sep, section = href.partition("#")
        current = posixpath.dirname(row["repository"])
        name = posixpath.normpath(posixpath.join(current, unquote(name)))
        if name in by_repo:
            target = posixpath.relpath(by_repo[name], posixpath.dirname(row["source"]))
            return "](" + target.replace(" ", "%20") + sep + section + ")"
        linked = ROOT / name
        if linked.exists() and ROOT in linked.resolve().parents:
            return "](" + linked.as_uri() + sep + section + ")"
        return m.group()

    body = re.sub(r"\]\(([^)\n]+)\)", link, src.read_text(encoding="utf-8-sig"))
    with dest.open("x", encoding="utf-8") as h:
        h.write(body)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["check", "work", "verify", "restore", "list"])
    parser.add_argument("--module", action="append", default=[], help="e.g. 06 (repeatable)")
    parser.add_argument("--from-dir", type=Path, help="Flat folder of downloaded .tar.zst files")
    parser.add_argument("--fetch", action="store_true", help="Download missing assets with gh")
    parser.add_argument("--dest", type=Path, help="A new, nonexistent directory")
    args = parser.parse_args()
    archives = rows(ROOT / "index/archives.csv")
    selected = set(args.module)
    ensure(selected <= {a["module"][:2] for a in archives}, "Unknown module, use list")
    ensure(not selected or args.action in ("verify", "restore", "list"), "Module selector not supported")
    if selected:
        archives = [a for a in archives if a["module"][:2] in selected]
    if args.action == "list":
        for a in archives:
            print(a["module"], a["archive"], a["files"], a["packed_bytes"])
        return
    total = manifests(archives)
    files = rows(ROOT / "index/files.csv")
    if args.action in ("work", "restore"):
        ensure(args.dest and not args.dest.exists(), "Use --dest with a NEW directory")
        args.dest.parent.mkdir(parents=True, exist_ok=True)
    else:
        ensure(not args.dest, "--dest requires work or restore")
    if args.action in ("check", "work"):
        for row in files:
            verify(safe(ROOT, row["repository"]), row)
        print("OK", len(files), "Git source and result files,", total, "archive entries indexed")
        if args.action == "work":
            args.dest.mkdir()
            by_repo = {r["repository"]: r["source"] for r in files}
            for row in files:
                dest = safe(args.dest, row["source"])
                dest.parent.mkdir(parents=True, exist_ok=True)
                work_copy(row, dest, by_repo)
            print("Working layout (tracked subset only):", args.dest)
        return
    try:
        import zstandard  # noqa: F401
    except ImportError:
        parser.error("Install the zstandard package from tools/requirements-archive.txt")
    paths = [get_archive(a, args.from_dir, args.fetch) for a in archives]
    if args.action == "restore":
        required = sum(int(a["raw_bytes"]) + 4096 * int(a["files"]) for a in archives)
        ensure(shutil.disk_usage(args.dest.parent).free >= required, "Insufficient disk space")
        args.dest.mkdir()
    for a, path in zip(archives, paths):
        stream_archive(a, path, args.dest)
    print(f"Verified {len(archives)} archives and {total} files")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        sys.exit(str(exc))
