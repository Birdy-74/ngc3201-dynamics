"""Check numerical sensitivities using identical parameter vectors and random draws."""

import json
import argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from dynamics import HERE, HOSTS
from compare import Combined, Hubble, core, model_for
from global_df import Integrator, refined_profile
from joint_cluster import read_table, coordinates, ClusterData
from predict_core import simulate
from catalogue import write_rows


def old_score(row):
    """Re-evaluate the archived 4,096-draw comparison without re-optimising."""
    data = Combined("gaia").gaia
    m = model_for(row["family"], "previous", float(row["q"]))
    x = coordinates(row)
    work = Integrator(data, 12, int(row["seed"]))
    old = float(row["loglike"])
    new = work.stars(refined_profile(m), x).sum()
    print(row["family"], row["q"], round(new - old, 4), flush=True)
    return dict(
        host=row["family"],
        q=row["q"],
        draws=4096,
        seed=row["seed"],
        old_loglike=old,
        refined_loglike=new,
        change=new - old,
    )


def convergence():
    """Hold the sky, proposal seed, physical units and integration order fixed."""
    data = Combined("gaia").gaia
    old = next(
        r
        for r in read_table("global_df_check.csv")
        if r["family"] == HOSTS[0] and r["draws"] == "4096" and float(r["q"]) == 0.0
    )
    x = coordinates(old)
    work = Integrator(data, 8, 3207)
    out = {}
    for kind in ("previous", "none"):
        m = model_for(HOSTS[0], kind, 0.0)
        scores = [
            work.stars(m if n == 1 else refined_profile(m, n), x).sum()
            for n in (1, 8, 16, 32)
        ]
        out[kind] = scores
        assert abs(scores[-1] - scores[-2]) < 0.1
    assert abs(out["previous"][-1] - out["none"][-1]) < 0.1
    return out


def mock_check():
    """Verify independent samples against the projected proper-motion covariance."""
    h = core()
    selected = h[np.argsort(h["radius_arcsec"])[[0, 10, 64, 371, 2500]]]
    data = Hubble(selected)
    # Test intrinsic velocities only. No outliers, offsets or error in this test.
    data.evar[:] = 0.0
    data.nvar[:] = 0.0
    x = np.zeros(14)
    result = []
    for name, q in (("none", 0.0), ("point", 0.005), ("extended", 0.005)):
        m = model_for(HOSTS[0], name, q)
        p = ClusterData.prediction(data, m, x)
        (e, n), err = simulate(data, m, x, 150000, 77119)
        de = np.max(abs(np.mean(e**2, axis=0) / p.rr - 1))
        dn = np.max(abs(np.mean(n**2, axis=0) / p.nn - 1))
        cross = np.max(abs(np.mean(e * n, axis=0) - p.en) / np.sqrt(p.rr * p.nn))
        result.append(
            dict(
                kind=name,
                q=q,
                max_variance_error=max(de, dn),
                max_scaled_covariance_error=cross,
                max_density_error=err,
            )
        )
        assert max(de, dn, cross) < 0.025
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    rows = [row for row in read_table("global_df_check.csv") if row["draws"] == "4096"]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        work = [pool.submit(old_score, row) for row in rows]
        checks = dict(
            interpolation_factors=[1, 8, 16, 32],
            loglike_256=convergence(),
            intrinsic_hubble_checks=mock_check(),
        )
        print(checks, flush=True)
        write_rows(HERE / "audit.csv", [r.result() for r in work])
    (HERE / "audit.json").write_text(json.dumps(checks, indent=2) + "\n")
