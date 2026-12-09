"""Build paper/simulation-supplement.zip from the repository, or check that it is current.

The archive holds supplement-README.txt (as README.txt), requirements.txt,
the Python scripts and tests in formal/, and the CSV files in
formal/figures/. Entries are sorted and carry fixed timestamps, so the
contents depend only on the files.
"""

import argparse
from pathlib import Path
import sys
import zipfile

ROOT = Path(__file__).resolve().parent.parent
ARCHIVE = ROOT / "paper" / "simulation-supplement.zip"
TIMESTAMP = (2026, 1, 1, 0, 0, 0)


def entries():
    files = {"README.txt": ROOT / "paper" / "supplement-README.txt",
             "requirements.txt": ROOT / "requirements.txt"}
    for path in sorted((ROOT / "formal").glob("*.py")) + sorted((ROOT / "formal" / "figures").glob("*.csv")):
        files[path.relative_to(ROOT).as_posix()] = path
    return {name: path.read_bytes() for name, path in sorted(files.items())}


def build(archive):
    with zipfile.ZipFile(archive, "w") as bundle:
        for name, data in entries().items():
            info = zipfile.ZipInfo(name, TIMESTAMP)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            bundle.writestr(info, data)


def stale_entries(archive):
    expected = entries()
    with zipfile.ZipFile(archive) as bundle:
        actual = {name: bundle.read(name) for name in bundle.namelist()}
    return sorted(name for name in expected.keys() | actual.keys() if expected.get(name) != actual.get(name))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="exit with status 1 if the archive is out of date")
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    args = parser.parse_args()
    if not args.check:
        build(args.archive)
        return
    stale = stale_entries(args.archive)
    for name in stale:
        print(f"out of date: {name}")
    if stale:
        sys.exit(f"Run python paper/build_supplement.py to rebuild {args.archive.name}.")


if __name__ == "__main__":
    main()
