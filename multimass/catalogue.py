"""Read the full archived field, including stars absent from members.csv."""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = ROOT / "observed"
sys.path.insert(0, str(ROOT))
from prepare_observed import both_fields, member_links, correct_perspective
from fit_observed import select


def field():
    rows = list(both_fields(DATA, "field"))
    data = {
        k: np.array([float(r[k]) if r[k].strip() else np.nan for r in rows])
        for k in rows[0]
        if k != "source_id"
    }
    data["source_id"] = np.array([int(r["source_id"]) for r in rows], dtype=np.int64)
    links, _ = member_links(DATA)
    data["prob"] = np.array(
        [links.get(r["source_id"], (None, np.nan))[1] for r in rows]
    )
    projected, _ = correct_perspective(data)
    data.update(projected)
    return data


def astrometry_ok(s):
    return (
        np.isfinite(s["pmra"] + s["pmdec"] + s["pmra_pmdec_corr"])
        & (np.abs(s["pmra_pmdec_corr"]) < 1)
        & (s["pmra_error"] > 0)
        & (s["pmdec_error"] > 0)
        & (s["ruwe"] < 1.4)
        & (s["pmra_error"] < 0.20)
        & (s["pmdec_error"] < 0.20)
    )


def final_sample(s):
    return astrometry_ok(s) & select(s, threshold=0.90)


def write_rows(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
