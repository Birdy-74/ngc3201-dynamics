"""Choose nearby stellar masses and orbital shapes, then verify them at higher precision."""

import csv
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import minimize
from individual_fit import HERE, ALPHAS, MASSES, np


def shortlist(source, dest):
    with source.open() as f:
        rows = list(csv.DictReader(f))
    groups = list(rows[0])[4:]
    shapes = sorted({(r["family"], float(r["fraction"])) for r in rows})
    candidates = set()
    centres = {}
    for family, q in shapes:
        records = [r for r in rows if r["family"] == family and float(r["fraction"]) == q]
        records.sort(key=lambda r: (float(r["alpha"]), float(r["mass"])))
        for group in groups:
            ll = np.array([float(r[group]) for r in records]).reshape(len(ALPHAS), len(MASSES))
            i, j = np.unravel_index(ll.argmax(), ll.shape)
            candidates.add((family, q, ALPHAS[i], MASSES[j]))
            # Interpolation only proposes a point. Each proposal is re-evaluated
            # using the physical distribution function and fresh integration points.
            u = MASSES / 100000
            spline = RectBivariateSpline(ALPHAS, u, ll - ll.max())
            opt = minimize(
                lambda z: -spline.ev(*z),
                [ALPHAS[i], u[j]],
                bounds=[(min(ALPHAS), max(ALPHAS)), (u.min(), u.max())],
                method="Nelder-Mead",
                options={"xatol": 0.0003},
            )
            candidates.add((family, q, round(opt.x[0], 2), round(opt.x[1] * 200) * 500))
            centres[family, q, group] = (ll.max(), opt.x.copy())
    # Test intermediate fractions on either side of each group's best broad-grid
    # fraction. Interpolated nuisance parameters are only proposals here, too.
    for group in groups:
        for family in ("bh", "dark"):
            points = [(0.0, centres["stars", 0.0, group])] + sorted(
                (q, centres[k, q, group]) for k, q in shapes if k == family
            )
            j = max(range(len(points)), key=lambda i: points[i][1][0])
            for n in (j - 1, j + 1):
                if not 0 <= n < len(points):
                    continue
                q = round((points[j][0] + points[n][0]) / 2, 6)
                z = (points[j][1][1] + points[n][1][1]) / 2
                candidates.add((family, q, round(z[0], 2), round(z[1] * 200) * 500))
    with dest.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["family", "fraction", "alpha", "mass"])
        w.writerows(sorted(candidates))


if __name__ == "__main__":
    shortlist(HERE / "results/grid.csv", HERE / "shortlist.csv")
