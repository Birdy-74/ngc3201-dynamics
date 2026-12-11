"""Fit all eight continuous parameters to the individual-star DF likelihood.

Two-sided numerical derivatives give each star's score. Their outer products
estimate the Fisher information. A trial step must improve the likelihood.
The same integration draws are reused on either side of a derivative.
"""

import argparse
import json
import numpy as np
from scipy.stats import chi2
from catalogue import HERE, write_rows
from fit_king import G_TO_PM, df_scores, star_scores, row
from refine_king import observations, parameters, read
from models import library

NAMES = [
    "ln(velocity_unit/distance)",
    "ln(rh_arcmin)",
    "ln(distance_kpc)",
    "pmra_offset_masyr",
    "pmdec_offset_masyr",
    "rv_offset_kms",
    "east_arcsec",
    "north_arcsec",
]
STEP = np.array([0.008, 0.018, 0.02, 0.002, 0.002, 0.15, 0.8, 0.8])


def move(p, offset):
    """Offsets apply to angular speed, angular size, distance and observer-frame motion."""
    a = offset * STEP
    q = p.copy()
    q[:3] = p[:3] * np.exp([a[0] + a[2], a[1], a[2]])
    q[3:5] = (p[3:5] / (G_TO_PM * p[2]) + a[3:5]) * G_TO_PM * q[2]
    q[5:] += a[5:]
    return q


def inside(q, m, obs):
    return (
        5 < q[0] < 25
        and 1.5 < q[1] < 12
        and 3.5 < q[2] < 6.5
        and np.all(abs(q[3:6]) < 8)
        and np.all(abs(q[6:]) < 15)
        and q[1] * m.rt > obs.geometry(q)[0].max()
    )


def logprob(obs, m, p, power, seed):
    return np.concatenate(
        [s[0] for s, _ in star_scores(obs, m, p, [p[:2]], power, seed)]
    )


def information(obs, m, p, power, seed, active=None):
    directions = np.eye(len(p)) if active is None else np.eye(len(p))[active]
    scores = np.column_stack(
        [
            (
                logprob(obs, m, move(p, d), power, seed)
                - logprob(obs, m, move(p, -d), power, seed)
            )
            / 2
            for d in directions
        ]
    )
    return scores.sum(axis=0), scores.T @ scores


def improve(obs, m, p, power, seed, active=None):
    if active is None:
        active = np.arange(len(p))
    gradient, info = information(obs, m, p, power, seed, active)
    step = np.zeros(len(p))
    step[active] = np.linalg.solve(info, gradient)
    step /= max(1.0, np.max(abs(step)) / 3)
    start = logprob(obs, m, p, power, seed).sum()
    for fraction in (1.0, 0.5, 0.25, 0.125):
        q = move(p, fraction * step)
        if inside(q, m, obs) and logprob(obs, m, q, power, seed).sum() > start:
            return q
    return p


def fit():
    obs, models = observations(), library()
    rows = [r for r in read("refined.csv") if int(r["power"]) == 10]
    if len(rows) != 10:
        raise RuntimeError(
            "Complete the two-template refinement at all five delta values first"
        )
    best_by_delta = {}
    for r in sorted(rows, key=lambda x: float(x["loglike"]), reverse=True):
        best_by_delta.setdefault(float(r["delta"]), r)
    results = []
    for r in best_by_delta.values():
        i = int(r["model"])
        m, p = models[i], parameters(r)
        for power, seed in [(7, 2191), (8, 3359)]:
            p = improve(obs, m, p, power, seed)
        for power, seed in [(9, 7291), (10, 8923), (11, 4711)]:
            bright, faint = df_scores(obs, m, p, [p[:2]], power, seed)[0]
            results.append(
                dict(
                    **row(i, m, p, bright + faint),
                    bright_loglike=bright,
                    faint_loglike=faint,
                    power=power,
                    seed=seed,
                )
            )
        write_rows(HERE / "joint_fits.csv", results)
        print("Refit centre, distance, motion and scales for model", i, flush=True)


def local_family():
    obs, models = observations(), library()
    r = max(
        (r for r in read("joint_fits.csv") if int(r["power"]) == 11),
        key=lambda x: float(x["loglike"]),
    )
    i = int(r["model"])
    m, p = models[i], parameters(r)
    # Re-centre the local approximation at higher resolution.
    p = improve(obs, m, p, 9, 2153)
    gradient, info = information(obs, m, p, 9, 5107)
    covariance = np.linalg.inv(info)
    if np.linalg.eigvalsh(covariance).min() <= 0:
        raise ValueError("The sample does not constrain a local full-rank ellipsoid")
    nominal = float(chi2.ppf(0.95, 8))
    # Extremise log M along the 8-D ellipsoid. M scales as
    # (v/D)^2 * angular_radius * D^3. Similarly extremise distance and radius.
    directions = {
        "mass": [2, 1, 3, 0, 0, 0, 0, 0],
        "distance": [0, 0, 1, 0, 0, 0, 0, 0],
        "radius": [0, 1, 0, 0, 0, 0, 0, 0],
    }
    for ix, name in enumerate(NAMES[3:], start=3):
        directions[name] = np.eye(8)[ix]
    scores = []
    base = logprob(obs, m, p, 10, 8551).sum()
    for name, d in directions.items():
        a = np.array(d) * STEP
        direction = covariance @ a / np.sqrt(a @ covariance @ a)
        for sign in (-1, 1):
            q = move(p, sign * np.sqrt(nominal) * direction)
            inside_box = bool(inside(q, m, obs))
            ll = logprob(obs, m, q, 10, 8551).sum() if inside_box else None
            scores.append(
                dict(
                    extreme=name,
                    sign=sign,
                    inside_fit_bounds=inside_box,
                    **row(i, m, q, ll),
                    actual_twice_loglike_loss=None if ll is None else 2 * (base - ll),
                )
            )
    write_rows(HERE / "ellipsoid_examples.csv", scores)
    sd = np.sqrt(np.diag(covariance))
    payload = dict(
        centre=row(i, m, p, base),
        coordinates=NAMES,
        coordinate_covariance=(covariance * np.outer(STEP, STEP)).tolist(),
        correlation=(covariance / np.outer(sd, sd)).tolist(),
        chi2_95_8=nominal,
        score_distance_in_local_sigma=float(np.sqrt(gradient @ covariance @ gradient)),
        systemic_pmra_pmdec_rv=(
            obs.base + np.r_[p[3:5] / (G_TO_PM * p[2]), p[5]]
        ).tolist(),
    )
    (HERE / "ellipsoid.json").write_text(json.dumps(payload, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--family-only", action="store_true")
    if not parser.parse_args().family_only:
        fit()
    local_family()
