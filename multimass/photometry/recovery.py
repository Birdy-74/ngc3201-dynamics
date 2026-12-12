"""How many main-sequence stars did we miss at each projected radius?

Fit counts in narrow brightness bins first, allowing a noisy measurement to
move a star into the wrong bin. Only then combine bins into mass groups.
Neither the velocities nor the segregation of a dynamical model enter here.
"""

import numpy as np

from profiles import HERE, EDGES, LABELS, read, save
from colours import Calibration, DISTANCE, ms_mag
from images import RINGS, MAG_RANGE


def photometry_bins(tag="acs", distance=DISTANCE, step=0.36):
    """Bracket all three mass groups with extra bins for stars scattering in."""
    cuts = ms_mag(EDGES[::-1], tag, distance)
    limits = np.r_[MAG_RANGE[0], cuts, MAG_RANGE[1]]
    if np.any(np.diff(limits) <= 0):
        raise ValueError("Chosen mass scale exceeds artificial-star range")
    edges = [limits[0]]
    codes = []
    for i, (lo, hi) in enumerate(zip(limits, limits[1:])):
        n = max(1, round((hi - lo) / step))
        edges.extend(np.linspace(lo, hi, n + 1)[1:])
        # Increasing magnitude means decreasing mass. -1 denotes a guard bin.
        codes.extend([(-1, 2, 1, 0, -1)[i]] * n)
    return np.array(edges), np.equal.outer(np.arange(3), codes).astype(float)


def select(v, c, halo, cal, width=1.0, isolation=0.70, side=False):
    """Identical colour and neighbour cuts on real and artificial objects."""
    residual = abs(c - cal.colour(v))
    window = width * np.clip(0.090 + 0.016 * (v - 21).clip(0), 0.09, 0.135)
    # Two side strips of the same total width as the main selection. These
    # can also contain red binaries. Use only as a contamination stress test.
    inside = (
        ((residual >= 0.20) & (residual < 0.20 + window)) if side else residual < window
    )
    return (halo < isolation) & inside


def response(true_mag, measured_mag, kept, edges):
    """Columns are planted brightness bins, rows are measured bins."""
    n = np.histogram(true_mag, edges)[0]
    hits = np.histogram2d(measured_mag[kept], true_mag[kept], bins=(edges, edges))[0]
    if np.any(n == 0) or np.any(hits.sum(axis=0) == 0):
        raise ValueError("A bin is uncalibrated. Use more trials or wider bins.")
    return hits / n, n


def infer(y, matrix, iterations=20):
    """Poisson fit with nonnegative counts. Supports stacks of repeated trials."""
    seen = matrix.sum(axis=-2)
    transpose = matrix.swapaxes(-1, -2)
    x = np.maximum(y, 1.0) / seen
    # Imagine distributing each observed bin among true bins in proportion
    # to their current predicted contributions, then replacing missing stars.
    for _ in range(iterations):
        prediction = (matrix @ x[..., None])[..., 0]
        observed_over_expected = y / np.maximum(prediction, 1.0e-15)
        x = x * (transpose @ observed_over_expected[..., None])[..., 0] / seen
    return x


def replicate(rng, y, matrix, n, draws):
    """Repeat counts and each column's outcomes, including non-detections."""
    boot = np.empty((draws, *matrix.shape))
    for j, p in enumerate(matrix.T):
        freq = rng.multinomial(n[j], np.r_[p, max(0.0, 1 - p.sum())], size=draws)
        boot[:, :, j] = freq[:, :-1] / n[j]
    return infer(rng.poisson(y, (draws, len(y))), boot)


def ratio(counts):
    return counts[..., 2] / np.maximum(counts[..., 0], 1.0e-12)


def compare(counts):
    """0-40 versus 40-90 arcseconds, pooling stars rather than ring ratios."""
    inside = ratio(counts[:3].sum(axis=0))
    outside = ratio(counts[3:].sum(axis=0))
    return inside, outside, inside / outside


def holdout(true, v, keep, edges, groups):
    # Use half for calibration. Challenge it on the other half, giving fainter
    # bins more weight. The injected mass spectrum has no radial gradient.
    train = np.arange(len(v)) % 2 == 0
    M, _ = response(true[train], v[train], keep[train], edges)
    # Enforce *exactly* the same input mix in each ring of the test set.
    planted = np.histogram(true[~train], edges)[0]
    target = np.linspace(0.5, 1.5, len(planted)) * planted.mean()
    weight = target / planted
    w = weight[
        np.clip(np.searchsorted(edges, true, side="right") - 1, 0, len(weight) - 1)
    ]
    truth = groups @ np.histogram(true[~train], edges, weights=w[~train])[0]
    seen = ~train & keep
    y = np.histogram(v[seen], edges, weights=w[seen])[0]
    return truth, groups @ y, groups @ infer(y, M)


def fit(
    sources,
    trials,
    cal,
    *,
    draws=0,
    gain=4,
    detected=False,
    subtract=False,
    step=0.36,
    tag="acs",
    distance=DISTANCE,
    binaries=(0.0, 0.0),
    zero_shift=False,
    **cuts,
):
    edges, groups = photometry_bins(tag, distance, step)
    rng = np.random.default_rng(7345)
    profiles, efficiency, transfer, checks = [], [], [], []
    raw, corrected, replicas = [], [], []
    tests = trials[(trials[:, 8] == gain) & (trials[:, 9] == 0)]
    if draws and any(binaries):
        raise ValueError("The bootstrap is for the single-star reference only")
    pairs = trials[(trials[:, 8] == gain) & (trials[:, 9] > 0)]
    for lo, hi in zip(RINGS, RINGS[1:]):
        real = sources[(sources[:, 2] >= lo) & (sources[:, 2] < hi)]
        v, c, h = real[:, 3:6].T
        if zero_shift:
            # Explore a possible offset between real and simulated faint stars.
            scale = np.clip((v - 19.0) / 4.0, 0.0, 1.0)
            v, c = v - 0.04 * scale, c - 0.02 * scale
        use = select(v, c, h, cal, **cuts)
        y = np.histogram(v[use], edges)[0].astype(float)
        if subtract:
            off = select(v, c, h, cal, side=True, **cuts)
            y = np.maximum(y - np.histogram(v[off], edges)[0], 0.0)

        # The radius is the planted position, including locations in gaps.
        t = tests[(tests[:, 0] >= lo) & (tests[:, 0] < hi)]
        truth, m, col, halo = t[:, [1, 3, 4, 5]].T
        kept = (t[:, 6 if detected else 7] > 0) & select(m, col, halo, cal, **cuts)
        M, n = response(truth, m, kept, edges)
        fraction = binaries[0 if lo < 40 else 1]
        if fraction:
            # Condition on the primary's light, even when the pair is measured
            # as a single, brighter source. Correction is per system.
            b = pairs[(pairs[:, 0] >= lo) & (pairs[:, 0] < hi)]
            accepted = (b[:, 7] > 0) & select(b[:, 3], b[:, 4], b[:, 5], cal, **cuts)
            binary, _ = response(b[:, 1], b[:, 3], accepted, edges)
            M = (1 - fraction) * M + fraction * binary
        x = infer(y, M)
        observed = groups @ y
        adjusted = groups @ x
        raw.append(observed)
        corrected.append(adjusted)
        if not draws:
            continue

        expect, seen_test, recover = holdout(truth, m, kept, edges, groups)
        area = np.pi * (hi**2 - lo**2) / 3600
        boot = replicate(rng, y, M, n, draws) @ groups.T
        replicas.append(boot)
        bounds = np.quantile(ratio(boot), [0.025, 0.975])
        row = dict(
            inner_arcsec=lo,
            outer_arcsec=hi,
            area_arcmin2=area,
            raw_ratio=ratio(observed),
            ratio=ratio(adjusted),
            ratio_p025=bounds[0],
            ratio_p975=bounds[1],
        )
        for j, label in enumerate(LABELS):
            row[label + "_observed"] = int(observed[j])
            row[label + "_corrected"] = adjusted[j]
            row[label + "_per_arcmin2"] = adjusted[j] / area
            row[label + "_error_per_arcmin2"] = np.std(boot[:, j]) / area
            row[label + "_recovery"] = (groups[j] @ (M.sum(axis=0) * n)) / (
                groups[j] @ n
            )
            checks.append(
                dict(
                    inner_arcsec=lo,
                    outer_arcsec=hi,
                    group=label,
                    planted_weight=expect[j],
                    counted_weight=seen_test[j],
                    recovered_weight=recover[j],
                    fractional_error=recover[j] / expect[j] - 1,
                )
            )
        profiles.append(row)
        for j, (left, right) in enumerate(zip(edges, edges[1:])):
            label = LABELS[groups[:, j].argmax()] if groups[:, j].any() else "guard"
            efficiency.append(
                dict(
                    inner_arcsec=lo,
                    outer_arcsec=hi,
                    group=label,
                    bright=left,
                    faint=right,
                    planted=n[j],
                    fraction_kept=M[:, j].sum(),
                    fraction_same_bin=M[j, j],
                    measured=y[j],
                    corrected=x[j],
                    predicted=M[j] @ x,
                )
            )
            for k in np.flatnonzero(M[:, j]):
                transfer.append(
                    dict(
                        inner_arcsec=lo,
                        outer_arcsec=hi,
                        true_bin=j,
                        observed_bin=k,
                        fraction=M[k, j],
                    )
                )
    if draws:
        save("image_profiles.csv", profiles)
        save("recovery.csv", efficiency)
        save("response.csv", transfer)
        save("holdout.csv", checks)
        for key in ("planted_weight", "counted_weight", "recovered_weight"):
            totals = np.array([row[key] for row in checks]).reshape(-1, 3)
            print("No-segregation test", key, round(compare(totals)[2], 4))
    return np.array(raw), np.array(corrected), np.array(replicas)


def check_against_publication(counts):
    """Compare both absolute counts and profile shapes, without rescaling either data set."""
    p = read("corrected_profiles.csv")[:4]
    np.testing.assert_allclose(60 * p["outer_arcmin"], [20, 40, 60, 90], atol=0.03)
    reference = np.column_stack([p[k + "_N"] for k in LABELS])
    # Reunite our two innermost bins to match the published 0-20 arcsec bin.
    local = np.vstack([counts[:2].sum(axis=0), counts[2:]])
    rows = []
    for j, label in enumerate(LABELS):
        for lo, hi, x, y in zip(
            [0, 20, 40, 60, 0],
            [20, 40, 60, 90, 90],
            np.r_[local[:, j], local[:, j].sum()],
            np.r_[reference[:, j], reference[:, j].sum()],
        ):
            rows.append(
                dict(
                    group=label,
                    inner_arcsec=lo,
                    outer_arcsec=hi,
                    image_count=x,
                    published_count=y,
                    ratio=x / y,
                    image_fraction=x / local[:, j].sum(),
                    published_fraction=y / reference[:, j].sum(),
                )
            )
    save("profile_check.csv", rows)


def run():
    cal = Calibration()
    with np.load(HERE / "stack_trials.npz") as data:
        real, t = data["sources"], data["trials"]
    rows = []

    def add(label, x, boot=None):
        inside, outside, factor = compare(x)
        lower, upper = (
            ("", "") if boot is None else np.quantile(compare(boot)[2], [0.025, 0.975])
        )
        rows.append(
            dict(
                test=label,
                ratio_0_40=inside,
                ratio_40_90=outside,
                ratio_of_ratios=factor,
                p025=lower,
                p975=upper,
            )
        )
        print(label, np.round([inside, outside, factor], 4), lower, upper)

    raw, corrected, boot = fit(real, t, cal, draws=2000)
    check_against_publication(corrected)
    add("uncorrected", raw)
    add("base", corrected, boot)
    for name, settings in [
        ("narrow_colour", dict(width=0.75)),
        ("wide_colour", dict(width=1.3)),
        ("isolated", dict(isolation=0.45)),
        ("relaxed", dict(isolation=0.90)),
        ("extra_photon_noise", dict(gain=1)),
        ("allow_blends", dict(detected=True)),
        ("subtract_sidebands", dict(subtract=True)),
        ("broader_bins", dict(step=0.60)),
        ("narrower_bins", dict(step=0.25)),
        ("near", dict(distance=4.64)),
        ("far", dict(distance=5.05)),
        ("metal_poor", dict(tag="poor")),
        ("faint_zero_point", dict(zero_shift=True)),
        ("pairs_8pct", dict(binaries=(0.08, 0.08))),
        ("pairs_20pct", dict(binaries=(0.20, 0.20))),
        ("pairs_inner_20pct", dict(binaries=(0.20, 0.0))),
        ("pairs_outer_20pct", dict(binaries=(0.0, 0.20))),
    ]:
        _, counts, _ = fit(real, t, cal, **settings)
        add(name, counts)
    save("image_contrasts.csv", rows)


if __name__ == "__main__":
    run()
