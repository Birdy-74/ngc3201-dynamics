"""Check the winners with a fresh integration and locate which stars drive the score."""

import csv
import json
from individual_fit import *
from report import best, load


def main():
    g = load(HERE / "confirmed/grid.csv")
    s = load_stars(HERE.parent / "observed/members.csv")
    groups = masks(s)
    rng = np.random.default_rng(5312)
    shifts = rng.random((len(s), 4))
    unit = qmc.Sobol(4, scramble=True, seed=5311).random_base2(12)
    # Include winners of both independent runs. The extra-precise check uses
    # direct DF evaluation and does not use the fast interpolated g tables.
    low = load(HERE / "refined/grid.csv")
    models = {}
    for name in groups:
        for rows in (g, low):
            for family, w in best(rows, name).items():
                kind = family if w["fraction"] else "stars"
                key = (kind, w["fraction"], w["alpha"], w["stellar_mass"])
                if key not in models:
                    p = Potential(**({kind: key[1]} if key[1] else {}))
                    models[key] = Distribution(p, key[2], resolution=128)
    logs = {k: np.empty(len(s)) for k in models}
    for start in range(0, len(s), 128):
        i = slice(start, start + 128)
        b = Draws(s[i], unit, shifts[i])
        for key, model in models.items():
            pred = conditional_scores(b, model, key[3])
            logs[key][i] = mixed_log(pred, b.log_broad)
    summary = {}
    with (HERE / "per_star_changes.csv").open("w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["source_id", "group", "R_arcmin", "BH_delta_loglike", "halo_delta_loglike"])
        for name, keep in groups.items():
            summary[name] = {}
            best_keys = {
                fam: max(
                    (k for k in logs if k[0] in ("stars", fam)), key=lambda k: logs[k][keep].sum()
                )
                for fam in ("stars", "bh", "dark")
            }
            changes = {}
            for fam, key in best_keys.items():
                delta = logs[key] - logs[best_keys["stars"]]
                changes[fam] = delta
                radii = s["radius_arcmin"]
                summary[name][fam] = dict(
                    fraction=key[1],
                    alpha=key[2],
                    stellar_mass=key[3],
                    delta_loglike=delta[keep].sum(),
                    largest_single_gain=delta[keep].max(),
                    by_radius=[
                        delta[keep & (radii >= a) & (radii < b)].sum()
                        for a, b in [(0, 0.8), (0.8, 2.5), (2.5, 6), (6, 12), (12, 22)]
                    ],
                )
            if name.endswith("0.90"):
                for idx in np.flatnonzero(keep):
                    wr.writerow(
                        [
                            s["source_id"][idx],
                            name,
                            s["radius_arcmin"][idx],
                            changes["bh"][idx],
                            changes["dark"][idx],
                        ]
                    )
    (HERE / "verified_winners.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
