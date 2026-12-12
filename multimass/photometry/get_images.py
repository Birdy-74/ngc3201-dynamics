"""Fetch the central rows of the NGC 3201 HUGS ACS stacks from MAST.

Only rows 2500..7499 and columns 2500..7499 of each 10,000-square
image are needed. Cache partial downloads and verify every byte range.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.request import Request, urlopen
import time
import hashlib
import numpy as np

SOURCES = [
    "https://archive.stsci.edu/hlsps/hugs/ngc3201/",
    "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/hugs/ngc3201/",
]
HEADER = 5760
TOTAL = 400006080
BANDS = (606, 814)
# SHA-256 of each cropped image in little-endian, row-major float32 order.
CROP_SHA = {
    606: "8e4820f52603d3ad054c2406c823056c94a11c72916e995a424c0faf34853145",
    814: "f077c5b6996bc67d87394391bcb79ed1cd63e61be2cd7ed6e6741a90b99d5d66",
}
STEP = 256 * 1024
START = HEADER + 2500 * 40000
STOP = HEADER + 7500 * 40000


def piece(job):
    band, dest, start, end = job
    path = dest / str(start)
    if path.is_file() and path.stat().st_size == end - start:
        return
    name = f"hlsp_hugs_hst_acs-wfc_ngc3201_f{band}w_v1_stack-0100s.fits"
    for i in range(6):
        try:
            url = SOURCES[(i + start // STEP) % 2] + name
            req = Request(url, headers={"Range": f"bytes={start}-{end - 1}"})
            with urlopen(req, timeout=40) as resp:
                if (
                    resp.headers.get("Content-Range")
                    != f"bytes {start}-{end - 1}/{TOTAL}"
                ):
                    raise ValueError(f"Unexpected byte range for {name}")
                data = resp.read()
            if len(data) != end - start:
                raise ValueError("Short response")
            path.write_bytes(data)
            return
        except (OSError, ValueError):
            if i == 5:
                raise
            time.sleep(1 + i)


def download(root, workers):
    jobs = []
    for band in BANDS:
        dest = root / f"stack{band}.parts"
        dest.mkdir(parents=True, exist_ok=True)
        jobs.append((band, dest, 0, HEADER))
        starts = sorted(
            range(START, STOP, STEP), key=lambda p: abs(p - (START + STOP) / 2)
        )
        jobs.extend((band, dest, k, min(STOP, k + STEP)) for k in starts)
    jobs.sort(key=lambda j: -1 if not j[2] else abs(j[2] - (START + STOP) / 2))
    with ThreadPoolExecutor(workers) as pool:
        items = [pool.submit(piece, job) for job in jobs]
        for k, item in enumerate(as_completed(items), 1):
            item.result()
            if k % 100 == 0:
                print(k, len(jobs), flush=True)
    for band in BANDS:
        dest = root / f"stack{band}.parts"
        header = (dest / "0").read_bytes()
        cards = {
            header[i : i + 8].strip().decode(): header[i + 10 : i + 30].strip().decode()
            for i in range(0, len(header), 80)
        }
        assert (
            cards["NAXIS1"] == cards["NAXIS2"] == "10000" and cards["BITPIX"] == "-32"
        )
        assert str(band) in cards["FILTER"]
        assert b"END     " in header[2880:]
        block = b"".join((dest / str(k)).read_bytes() for k in range(START, STOP, STEP))
        image = (
            np.frombuffer(block, dtype=">f4")
            .reshape(5000, 10000)[:, 2500:7500]
            .astype("<f4")
        )
        digest = hashlib.sha256(image.tobytes()).hexdigest()
        if digest != CROP_SHA[band]:
            raise ValueError(
                f"Unexpected F{band}W pixels. Check the cached pieces and the archive version."
            )
        print(band, digest, flush=True)
        np.save(root / f"stack{band}.npy", image)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    download(args.folder, args.workers)
