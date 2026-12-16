"""Blind central recovery on the actual Hubble sky with random depths and velocities."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.special import expit

from measure import (
    HERE,
    STAGES,
    R_EDGES,
    G_EDGES,
    measure,
    load_models,
    write_rows,
    wilson,
)
from calibrate import fit_chain
from mock_survey import (
    FixedSightlines,
    Catalogue,
    local_velocities,
    speed_measure,
    SPEED,
    HALF_RADIUS,
    KM_PER_PM,
    BRIGHT,
    FAINT,
)
from recovery import fit, profiles


class Scene:
    """One parent per reference star. Keep the measured sky and draw new orbits."""

    def __init__(self, d):
        self.d = d
        self.base, self.slope, _ = fit_chain(d, np.ones(len(d.G), bool))
        flat, _, _ = fit_chain(d, np.ones(len(d.G), bool), motion=False)
        self.flat = flat[3:]
        self.R = d.radius / HALF_RADIUS
        self.group = np.where(d.G < 18, BRIGHT, FAINT)
        self.ring = np.searchsorted(R_EDGES, d.radius, side="right") - 1
        magbin = np.searchsorted(G_EDGES, d.G, side="right") - 1
        self.cell = 4 * self.ring + magbin
        # Resample errors BEFORE imposing the link and probability cuts.
        # Preserve the joint RR, TT, RT ellipse and RV availability of each donor.
        self.pools = []
        for k in range(12):
            parents = np.flatnonzero(self.cell == k)
            donors = parents[d.stages[2, parents]]
            assert len(donors)
            self.pools.append((parents, donors))
        s, i = d.s, d.index
        ez = s["errlos_kms"][i]
        rv = np.isfinite(s["vlos_kms"][i]) & (ez > 0) & (ez < 20)
        self.cov = np.array(
            [
                s["errR_kms"][i] ** 2,
                s["errT_kms"][i] ** 2,
                s["covRT_kms2"][i],
                np.where(rv, ez**2, np.nan),
            ]
        )
        # Average the two earlier independent-fold variance estimates per ring/group.
        en = np.zeros((2, len(i)))
        with (
            Path(__file__).resolve().parents[2] / "error_calibration.csv"
        ).open() as f:
            for row in csv.DictReader(f):
                use = (
                    (d.radius >= float(row["inner"]))
                    & (d.radius < float(row["outer"]))
                    & ((d.G < 18) == (row["bright"] == "True"))
                )
                axis = int(row["axis"] == "pmdec")
                en[axis, use] += 0.5 * (KM_PER_PM * float(row["extra_masyr"])) ** 2
        c, sn = (d.h / np.linalg.norm(d.h, axis=1)[:, None]).T
        e, n = en
        self.extra = np.array(
            [c * c * e + sn * sn * n, sn * sn * e + c * c * n, c * sn * (n - e)]
        )

    def observed(self):
        a = self.d.stages[-1]
        s, i = self.d.s, self.d.index[a]
        v = np.array([s[key][i] for key in ("vR_kms", "vT_kms", "vlos_kms")])
        v[2, ~np.isfinite(self.cov[3, a])] = np.nan
        return Catalogue(self.R[a], self.group[a], v, self.cov[:, a], self.extra[:, a])

    def prepare(self, model):
        self.model = model
        self.lines = {}
        for j in (BRIGHT, FAINT):
            indices = np.flatnonzero(self.group == j)
            self.lines[j] = indices, FixedSightlines(model, j, self.R[indices])

    def draw(self, rng):
        d = self.d
        uniforms = rng.random(self.base.shape)
        keep = np.logical_and.accumulate(uniforms[:3] < expit(self.base[:3]), axis=0)
        quality = keep[2]
        donor = np.empty(len(d.G), int)
        for parents, pool in self.pools:
            donor[parents] = rng.choice(pool, len(parents))
        cov = self.cov[:, donor]
        rr, tt, rt = cov[:3] + self.extra
        # Simulate every parent's velocity so the two experiments share every draw.
        motion = np.empty((3, len(d.G)))
        for j, (indices, lines) in self.lines.items():
            r, R, z = lines.positions(rng)
            vr, va, vt = local_velocities(self.model, j, r, rng).T * SPEED
            motion[:, indices] = ((R * vr + z * va) / r, vt, (z * vr - R * va) / r)
        x, y, z = rng.normal(size=(3, len(d.G)))
        motion[0] += np.sqrt(rr) * x
        motion[1] += rt / np.sqrt(rr) * x + np.sqrt(tt - rt**2 / rr) * y
        motion[2] += np.sqrt(cov[3]) * z
        u = speed_measure(*motion[:2], *cov[:3])
        # Same random numbers, with either the fitted dependence on noisy speed
        # or an independently re-fitted model omitting speed.
        for mode, logits in [
            ("no_speed", self.flat),
            ("speed", self.base[3:] + self.slope[3:, None] * u),
        ]:
            link, passed = uniforms[3:] < expit(logits)
            linked = quality & link
            a = linked & passed
            cat = Catalogue(
                self.R[a], self.group[a], motion[:, a], cov[:, a], self.extra[:, a]
            )
            counts = [*keep.sum(axis=1), linked.sum(), a.sum()]
            bins = np.bincount(self.cell[a], minlength=12)
            by_sep = np.bincount(
                np.searchsorted([0.5, 1.0, 2.001], d.rho[a], side="right"), minlength=4
            )
            yield mode, cat, counts, bins, by_sep


def batch(args):
    d, k, first, n = args
    models = load_models()
    scene = Scene(d)
    scene.prepare(models[k])
    rows = []
    for rep in range(first, first + n):
        rng = np.random.default_rng([320117, k, rep])
        for mode, cat, counts, bins, by_sep in scene.draw(rng):
            ll = profiles(fit(cat, models))["profiled"]
            rows.append(
                dict(
                    q=round(float(models[k].q), 6),
                    rep=rep,
                    mode=mode,
                    **dict(zip(STAGES, counts)),
                    **{f"cell{i}": v for i, v in enumerate(bins)},
                    **{f"sep{i}": v for i, v in enumerate(by_sep)},
                    best=round(float(models[ll.argmax()].q), 6),
                    statistic=2 * (ll.max() - ll[0]),
                )
            )
    return rows


def run(path, n, calibration, workers):
    d = measure(path)
    # Only the columns needed by the workers travel to each batch.
    d.s = {
        key: d.s[key]
        for key in ("errlos_kms", "vlos_kms", "errR_kms", "errT_kms", "covRT_kms2")
    }
    jobs = []
    for k in [0, 3, 5]:
        for start in range(0, n + (calibration if k == 0 else 0), 50):
            jobs.append(
                (d, k, start, min(50, n + (calibration if k == 0 else 0) - start))
            )
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = []
        for group in pool.map(batch, jobs):
            rows.extend(group)
            print(len(rows), "fits", flush=True)
    write_rows(HERE / "trials.csv", rows)
    summary = []
    for mode in ["no_speed", "speed"]:
        null = [
            r["statistic"]
            for r in rows
            if r["q"] == 0 and r["rep"] >= n and r["mode"] == mode
        ]
        cutoff = np.quantile(null, 0.95, method="higher")
        for q in [0.0, 0.005, 0.01]:
            use = [
                r
                for r in rows
                if r["mode"] == mode and r["rep"] < n and np.isclose(r["q"], q)
            ]
            assert len(use) == n and len(null) == calibration
            detections = sum(r["statistic"] > cutoff for r in use)
            low, high = wilson(detections, n)
            summary.append(
                dict(
                    mode=mode,
                    q=q,
                    calibration=calibration,
                    cutoff=cutoff,
                    trials=n,
                    detected=detections,
                    low95=low,
                    high95=high,
                    median_q=np.median([r["best"] for r in use]),
                    **{stage: np.mean([r[stage] for r in use]) for stage in STAGES},
                )
            )
    write_rows(HERE / "detection.csv", summary)
    scene = Scene(d)
    # Independent repetitions of the fixed scene only test simulation consistency.
    # Held-out spatial prediction is scored separately in calibrate.py.
    counts = []
    for j in range(12):
        values = [
            r[f"cell{j}"]
            for r in rows
            if r["mode"] == "speed" and r["q"] == 0 and r["rep"] < n
        ]
        a = scene.cell == j
        counts.append(
            dict(
                cell=j,
                parents=a.sum(),
                observed=d.stages[-1, a].sum(),
                mean=np.mean(values),
                low=np.quantile(values, 0.025),
                high=np.quantile(values, 0.975),
            )
        )
    write_rows(HERE / "counts.csv", counts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hugs", type=Path)
    parser.add_argument("--trials", type=int, default=500)
    parser.add_argument("--calibration", type=int, default=1000)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    run(args.hugs, args.trials, args.calibration, args.workers)
