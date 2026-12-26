"""Pack only reportable LINX PNGs, including a valid empty ZIP for a negative result."""

import shutil
import sys
from pathlib import Path
from zipfile import ZipFile, ZipInfo


if __name__ == "__main__":
    with ZipFile(sys.argv[1], "w") as archive:
        for path in sorted(Path("reportable").glob("*.png")):
            if path.is_symlink() or not path.is_file():
                raise ValueError(f"Expected a plot file: {path}")
            with path.open("rb") as source:
                if source.read(8) != b"\x89PNG\r\n\x1a\n":
                    raise ValueError(f"Invalid PNG: {path}")
                source.seek(0)
                with archive.open(ZipInfo(path.name), "w") as target:
                    shutil.copyfileobj(source, target)
