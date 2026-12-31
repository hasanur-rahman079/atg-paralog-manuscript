"""Fetch the public GSE16011 CEL archive in independently verifiable ranges."""

import shutil
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen

from atg_atlas.audit import ROOT

URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE16nnn/GSE16011/suppl/GSE16011_RAW.tar"
SIZE = 1614684160
CHUNK = 32 * 1024**2


def get_range(cache: Path, start: int) -> Path:
    stop = min(start + CHUNK, SIZE) - 1
    part = cache / f"{start:012}.chunk"
    length = stop - start + 1
    if part.exists() and part.stat().st_size == length:
        return part
    tmp = part.with_suffix(".tmp")
    expected = f"bytes {start}-{stop}/{SIZE}"
    for attempt in range(3):
        try:
            request = Request(f"{URL}?offset={start}&attempt={attempt}", headers={"Range": f"bytes={start}-{stop}"})
            with urlopen(request, timeout=80) as src, tmp.open("wb") as dst:
                if src.status != 206 or src.headers["Content-Range"] != expected:
                    raise ValueError(f"GEO range response disagreed with request: {expected}")
                shutil.copyfileobj(src, dst)
            if tmp.stat().st_size != length:
                raise IOError(f"Truncated range: {expected}")
            tmp.replace(part)
            return part
        except OSError as error:
            last_error = error
            time.sleep(2**attempt)
        finally:
            tmp.unlink(missing_ok=True)
    raise RuntimeError(f"Range download failed: {expected}") from last_error


def main():
    raw = ROOT / "data/raw/cel"
    archive = raw / "GSE16011_RAW.tar"
    if archive.exists():
        if archive.stat().st_size != SIZE:
            raise ValueError("Existing raw GSE16011 archive has unexpected size")
        return
    cache = raw / ".GSE16011-ranges"
    cache.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=12) as pool:
        parts = list(pool.map(lambda i: get_range(cache, i), range(0, SIZE, CHUNK)))
    tmp = raw / "GSE16011_RAW.assembling"
    with tmp.open("wb") as dst:
        for part in parts:
            with part.open("rb") as src:
                shutil.copyfileobj(src, dst)
    if tmp.stat().st_size != SIZE:
        raise ValueError("Assembled archive size disagreed with GEO")
    tmp.chmod(0o444)
    tmp.replace(archive)
    print(f"Assembled {archive.name} from {len(parts)} verified byte ranges")


if __name__ == "__main__":
    main()
