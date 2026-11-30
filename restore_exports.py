"""Rebuild the four audited AlphaGenome source ZIPs from the v39 distribution."""
import argparse
import hashlib
import json
import os
import tempfile
from pathlib import Path
from zipfile import BadZipFile, ZipFile

HERE = Path(__file__).resolve().parent


def sha256(path):
    with path.open("rb") as data:
        return hashlib.file_digest(data, "sha256").hexdigest()


def restore(record, parts_dir, output_dir):
    target = output_dir / record["filename"]
    if target.exists():
        if target.stat().st_size == record["bytes"] and sha256(target) == record["sha256"]:
            print(f"Verified existing {target.name}")
            return
        raise ValueError(f"A different file already exists at {target}. Choose another output directory.")

    archive_digest = hashlib.sha256()
    tmp = tempfile.NamedTemporaryFile(dir=output_dir, prefix=target.name + ".", delete=False)
    temporary_path = Path(tmp.name)
    try:
        with tmp:
            for part in record["parts"]:
                path = parts_dir / part["file"]
                if sha256(path) != part["sha256"]:
                    raise ValueError(f"Checksum mismatch for {path.name}. Download this part again.")
                with ZipFile(path) as zipped, zipped.open("chunk.bin") as source:
                    while block := source.read(1024 * 1024):
                        tmp.write(block)
                        archive_digest.update(block)
        if temporary_path.stat().st_size != record["bytes"] or archive_digest.hexdigest() != record["sha256"]:
            raise ValueError(f"Reconstruction failed validation for {target.name}.")
        os.replace(temporary_path, target)
        print(f"Verified {target.name}")
    finally:
        temporary_path.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parts-dir", type=Path, default=HERE, help="Directory containing the part ZIPs.")
    parser.add_argument("--output", type=Path, default=HERE / "alphagenome_exports", help="Directory for the original source ZIPs.")
    args = parser.parse_args()
    try:
        manifest = json.loads((HERE / "exports_manifest.json").read_text(encoding="utf-8"))
        args.output.mkdir(parents=True, exist_ok=True)
        for record in manifest["exports"]:
            restore(record, args.parts_dir, args.output)
    except (OSError, ValueError, KeyError, BadZipFile) as exc:
        parser.exit(1, f"Restore failed: {exc}\n")


if __name__ == "__main__":
    main()
