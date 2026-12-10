"""Repeat the original annular analysis on exactly the individual-fit samples."""

import csv
import json
from individual_fit import HERE, load_stars, masks, Potential, Distribution, HALF_LIGHT, np
from fit_observed import profiles, score_shape


def main():
    out = HERE / "rings"
    out.mkdir(exist_ok=True)
    stars = load_stars(HERE.parent / "observed/members.csv")
    groups = masks(stars)
    measurements = {name: profiles(stars, keep, stars) for name, keep in groups.items()}
    radius = np.geomspace(0.00004, 12, 100)
    alphas = [-0.875, -0.75, -0.5, -0.25, 0, 0.25, 0.5, 0.75, 0.875]
    shapes = (
        [("stars", 0.0)]
        + [("bh", x) for x in [0.001, 0.003, 0.006, 0.01, 0.02, 0.035, 0.055, 0.08, 0.12]]
        + [("dark", x) for x in [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]]
    )
    best = {name: {} for name in groups}
    with (out / "grid.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["group", "family", "fraction", "alpha", "mass", "Q", "bins"])
        for family, fraction in shapes:
            p = Potential(**({family: fraction} if fraction else {}))
            for alpha in alphas:
                prediction = Distribution(p, alpha, resolution=88).projected_variances(radius)
                for name, (rows, radii) in measurements.items():
                    mass, Q = score_shape(radius, prediction, HALF_LIGHT, rows, radii)
                    writer.writerow([name, family, fraction, alpha, mass, Q, len(rows)])
                    for key in ["stars", "bh", "dark"] if not fraction else [family]:
                        if Q < best[name].get(key, {}).get("Q", np.inf):
                            best[name][key] = dict(
                                Q=Q, mass=mass, fraction=fraction, alpha=alpha, bins=len(rows)
                            )
    (out / "summary.json").write_text(json.dumps(best, indent=2))


if __name__ == "__main__":
    main()
