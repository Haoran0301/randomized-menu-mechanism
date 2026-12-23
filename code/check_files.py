"""Check the inventory pinned by the paper before running the verifier."""
from pathlib import Path
import hashlib
import os
import sys

ROOT = Path(__file__).resolve().parent
TARIFFS = "data/upper_tariffs.txt"


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    lines = (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines()
    for record in lines:
        expected, name = record.split("  ", 1)
        path = ROOT / name
        if name == TARIFFS and "MECHANISM_TARIFFS_PATH" in os.environ:
            path = Path(os.environ["MECHANISM_TARIFFS_PATH"])
        if not path.is_file() or digest(path) != expected:
            sys.exit(f"Missing or different file: {path}")
    print(f"PASS: checked all {len(lines)} entries in code/SHA256SUMS")


if __name__ == "__main__":
    main()
