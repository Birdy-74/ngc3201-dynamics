"""Evaluate the complete velocity distribution at matched moment-fit parameters.

Use identical quadrature within each comparison, then repeat it independently.
These checks do not maximise the full likelihood at every mass.
"""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from dynamics import HERE, HOSTS
from compare import Combined, VARIABLES, model_for
from catalogue import write_rows
from global_df import refined_profile


def inputs(bridge):
    path = HERE / ("bridge.csv" if bridge else "moment_fits.csv")
    with path.open() as stream:
        for row in csv.DictReader(stream):
            if row["host"] != HOSTS[0]:
                continue
            if bridge:
                if row["sample"] in ("floor", "omit_faint"):
                    yield row
                continue
            q = float(row["q"])
            if row["sample"] in ("fixed", "gaia") or (
                row["kind"] != "extended" and q in (0.0, 0.005, 0.01)
            ):
                yield row


def evaluate(row):
    design, host, kind = row["sample"], row["host"], row["kind"]
    q = float(row["q"])
    data = Combined(design)
    m = model_for(host, kind, q)
    x = np.array([float(row[key]) for key in VARIABLES])
    check = data.scores(m, x)
    assert abs(check.sum() - float(row["loglike"])) < 1.0e-5
    m = refined_profile(m)
    rows = []
    count = len(data.gaia.s)
    radius = data.gaia.s["radius_arcmin"] * 60
    if data.hst is not None:
        radius = np.r_[radius, data.hst.s["radius_arcsec"]]
    for power, seed in [(8, 14011), (9, 8711)]:
        values = data.scores(m, x, data.integrators(power, seed))
        assert np.isfinite(values).all()
        rows.append(
            dict(
                sample=design,
                host=host,
                kind=kind,
                q=q,
                draws=2**power,
                seed=seed,
                central_msun=float(row["central_msun"]),
                loglike=values.sum(),
                gaia_loglike=values[:count].sum(),
                hst_loglike=values[count:].sum(),
                inner6=values[radius < 6].sum(),
                inner24=values[radius < 24].sum(),
                outer90=values[radius >= 90].sum(),
            )
        )
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--bridge", action="store_true")
    args = parser.parse_args()
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for group in pool.map(evaluate, inputs(args.bridge)):
            rows.extend(group)
            r = group[-1]
            print(r["sample"], r["kind"], r["q"], round(r["loglike"], 2), flush=True)
    write_rows(HERE / ("bridge_full.csv" if args.bridge else "full_checks.csv"), rows)
