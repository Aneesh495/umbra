"""Verify the independently distributed wheel carries the repository license."""
from pathlib import Path
import sys
from zipfile import ZipFile


def check_license(wheel: Path, license_file: Path) -> None:
    with ZipFile(wheel) as package:
        entries = [
            name for name in package.namelist()
            if name.endswith(".dist-info/licenses/LICENSE")
        ]
        if len(entries) != 1 or package.read(entries[0]) != license_file.read_bytes():
            raise SystemExit("Wheel must contain exactly one byte-for-byte MIT license")


if __name__ == "__main__":
    check_license(Path(sys.argv[1]), Path(sys.argv[2]))
