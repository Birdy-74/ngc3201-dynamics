"""Independently evaluate the leading shared-gravity models on each group."""

from individual_fit import *
from report import load


def main():
    s = load_stars(HERE.parent / "observed/members.csv")
    groups = masks(s)
    grid = load(HERE / "shared/grid.csv")
    lookup = {
        (r["family"], float(r["fraction"]), float(r["mass"]), float(r["alpha"])): r
        for r in grid
    }
    pairs = load(HERE / "shared_pairs.csv")

    def key(r, group):
        return (
            r["family"],
            float(r["fraction"]),
            float(r["mass"]),
            float(r[group + "_alpha"]),
        )

    def joint(r):
        return sum(
            float(lookup[key(r, pop)][pop + "_0.90"]) for pop in ("bright", "faint")
        )

    chosen = {
        fam: max((r for r in pairs if r["family"] == fam), key=joint)
        for fam in ("stars", "bh", "dark")
    }
    unit = qmc.Sobol(4, scramble=True, seed=5023).random_base2(11)
    shifts = np.random.default_rng(5024).random((len(s), 4))
    scores = {fam: {} for fam in chosen}
    for pop in ("bright", "faint"):
        idx = np.flatnonzero(groups[pop + "_0.90"])
        for fam, pair in chosen.items():
            family, q, mass, a = key(pair, pop)
            pot = Potential(**({family: q} if q else {}))
            model = Distribution(pot, a, resolution=128)
            value = 0.0
            for start in range(0, len(idx), 192):
                i = idx[start : start + 192]
                b = Draws(s[i], unit, shifts[i])
                value += mixed_log(
                    conditional_scores(b, model, mass), b.log_broad
                ).sum()
            scores[fam][pop] = value
    out = {}
    for fam, row in chosen.items():
        delta = {
            pop: scores[fam][pop] - scores["stars"][pop] for pop in ("bright", "faint")
        }
        out[fam] = dict(**row, delta=delta, joint_delta=sum(delta.values()))
    (HERE / "shared/independent.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
