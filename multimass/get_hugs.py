"""Fetch Nardiello et al.'s NGC 3201 HUGS method-1 catalogue from MAST."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
from urllib.request import Request, urlopen

URL = (
    "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/hugs/ngc3201/"
    "hlsp_hugs_hst_wfc3-uvis-acs-wfc_ngc3201_multi_v1_catalog-meth1.txt"
)
SIZE = 12153002  # v1, published 2018-06-29
SHA256 = "b3381c14451915108ba2fdef65ef0c4096ce5e786f017ea42cf337c8b5c3cc87"


def fetch(path, url=URL, size=SIZE, sha256=SHA256):
    if (
        path.is_file()
        and sha256
        and hashlib.sha256(path.read_bytes()).hexdigest() == sha256
    ):
        return
    cache = path.parent / (path.name + ".parts")
    cache.mkdir(parents=True, exist_ok=True)

    def piece(start):
        end = min(start + 131071, size - 1)
        part = cache / str(start)
        if part.exists() and part.stat().st_size == end + 1 - start:
            return part.read_bytes()
        for attempt in range(5):
            try:
                req = Request(url, headers={"Range": f"bytes={start}-{end}"})
                with urlopen(req, timeout=55) as response:
                    if (
                        response.headers.get("Content-Range")
                        != f"bytes {start}-{end}/{size}"
                    ):
                        raise ValueError("Archive returned an unexpected byte range")
                    data = response.read()
                if len(data) != end + 1 - start:
                    raise ValueError("Short archive response")
                part.write_bytes(data)
                return data
            except (OSError, ValueError):
                if attempt == 4:
                    raise

    with ThreadPoolExecutor(max_workers=6) as pool:
        data = b"".join(pool.map(piece, range(0, size, 131072)))
    if len(data) != size or (sha256 and hashlib.sha256(data).hexdigest() != sha256):
        raise ValueError("Unexpected Hubble catalogue")
    path.write_bytes(data)
    print(hashlib.sha256(data).hexdigest(), path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    fetch(parser.parse_args().path)
