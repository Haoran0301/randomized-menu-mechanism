#!/usr/bin/env python3
"""Pack or unpack data/upper_tariffs.txt into <1 GB gzip chunks for GitHub Releases.

Usage:
    python3 scripts/pack_upper_tariffs.py pack   --out-dir release_assets/
    python3 scripts/pack_upper_tariffs.py unpack --in-dir  release_assets/
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TARGET = REPO_ROOT / "data" / "upper_tariffs.txt"
EXPECTED_SHA256 = "f9ba6252dc61324eca5155d2eed1aab33e66e86d7406c64c2e739d16f654a4dc"
EXPECTED_BYTES = 446401059
CHUNK_BYTES = 512 * 1024 * 1024  # 512 MiB compressed-stream chunking


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(8 << 20), b""):
            h.update(block)
    return h.hexdigest()


def pack(target: Path, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_sha = sha256_file(target)
    raw_size = target.stat().st_size
    if raw_sha != EXPECTED_SHA256 or raw_size != EXPECTED_BYTES:
        raise ValueError("Source does not match the published tariff archive")
    parts = []
    part_idx = 0
    written_in_part = 0
    part_file = None

    def open_next_part():
        nonlocal part_idx, written_in_part, part_file
        if part_file is not None:
            part_file.close()
        part_idx += 1
        written_in_part = 0
        name = f"upper_tariffs.txt.gz.part{part_idx:02d}"
        p = out_dir / name
        parts.append(name)
        part_file = p.open("wb")

    open_next_part()

    class _ChunkWriter:
        def write(self, b: bytes) -> int:
            nonlocal written_in_part
            mv = memoryview(b)
            pos = 0
            while pos < len(mv):
                if written_in_part >= CHUNK_BYTES:
                    open_next_part()
                take = min(len(mv) - pos, CHUNK_BYTES - written_in_part)
                part_file.write(mv[pos : pos + take])
                written_in_part += take
                pos += take
            return len(b)

        def flush(self) -> None:
            if part_file is not None:
                part_file.flush()

    with target.open("rb") as src, gzip.GzipFile(filename="upper_tariffs.txt", mode="wb", fileobj=_ChunkWriter(), compresslevel=6, mtime=0) as gz:
        for block in iter(lambda: src.read(8 << 20), b""):
            gz.write(block)
    if part_file is not None:
        part_file.close()

    manifest = {
        "filename": "upper_tariffs.txt",
        "size_bytes": raw_size,
        "sha256": raw_sha,
        "parts": [{"name": name, "sha256": sha256_file(out_dir / name), "size_bytes": (out_dir / name).stat().st_size} for name in parts],
    }
    (out_dir / "upper_tariffs.manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Packed {target.name} ({raw_size:,} bytes, sha256={raw_sha}) into {len(parts)} part(s) in {out_dir}")


def unpack(in_dir: Path, target: Path) -> None:
    manifest = json.loads((in_dir / "upper_tariffs.manifest.json").read_bytes())
    if (manifest["filename"] != DEFAULT_TARGET.name or manifest["size_bytes"] != EXPECTED_BYTES
            or manifest["sha256"] != EXPECTED_SHA256 or not manifest["parts"]):
        raise ValueError("Manifest does not match the published tariff archive")
    part_paths = []
    for pinfo in manifest["parts"]:
        if pinfo["name"] != f"upper_tariffs.txt.gz.part{len(part_paths)+1:02d}":
            raise ValueError("Unexpected part name or order")
        p = in_dir / pinfo["name"]
        if p.is_symlink() or not p.is_file() or not 0 < p.stat().st_size == pinfo["size_bytes"] <= CHUNK_BYTES:
            raise ValueError(f"Invalid or missing compressed part {p.name}")
        if sha256_file(p) != pinfo["sha256"]:
            raise ValueError(f"SHA-256 mismatch on compressed part {p.name}")
        part_paths.append(p)

    class _MultiPartReader:
        def __init__(self, paths: list[Path]):
            self._paths = list(paths)
            self._idx = 0
            self._fh = self._paths[0].open("rb")

        def read(self, size: int = -1) -> bytes:
            if size < 0:
                chunks = [self._fh.read()]
                while self._idx + 1 < len(self._paths):
                    self._fh.close()
                    self._idx += 1
                    self._fh = self._paths[self._idx].open("rb")
                    chunks.append(self._fh.read())
                return b"".join(chunks)
            out = bytearray()
            while len(out) < size:
                chunk = self._fh.read(size - len(out))
                if chunk:
                    out.extend(chunk)
                elif self._idx + 1 < len(self._paths):
                    self._fh.close()
                    self._idx += 1
                    self._fh = self._paths[self._idx].open("rb")
                else:
                    break
            return bytes(out)

        def close(self) -> None:
            self._fh.close()

    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        staged = Path(tmp) / DEFAULT_TARGET.name
        reader = _MultiPartReader(part_paths)
        try:
            with gzip.GzipFile(mode="rb", fileobj=reader) as gz, staged.open("wb") as dst:
                for block in iter(lambda: gz.read(8 << 20), b""):
                    if dst.tell() + len(block) > EXPECTED_BYTES:
                        raise ValueError("Unexpected decompressed size")
                    dst.write(block)
        finally:
            reader.close()
        actual_sha = sha256_file(staged)
        if actual_sha != EXPECTED_SHA256 or staged.stat().st_size != EXPECTED_BYTES:
            raise ValueError("Unpacked tariff archive failed verification")
        staged.replace(target)
    print(f"Unpacked and verified {target} ({target.stat().st_size:,} bytes, sha256={actual_sha})")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p_pack = sub.add_parser("pack", help="compress upper_tariffs.txt into at most 512 MiB GitHub Release assets")
    p_pack.add_argument("--target", type=Path, default=DEFAULT_TARGET)
    p_pack.add_argument("--out-dir", type=Path, default=REPO_ROOT / "release_assets")

    p_unpack = sub.add_parser("unpack", help="unpack upper_tariffs.txt from downloaded GitHub Release assets")
    p_unpack.add_argument("--in-dir", type=Path, default=REPO_ROOT / "release_assets")
    p_unpack.add_argument("--target", type=Path, default=DEFAULT_TARGET)

    args = ap.parse_args()
    if args.cmd == "pack":
        pack(args.target, args.out_dir)
    else:
        unpack(args.in_dir, args.target)


if __name__ == "__main__":
    main()
