"""Re-rank the global multimass fits using the full distribution of velocities."""

from dataclasses import replace

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import ndtri, roots_legendre
from scipy.stats import qmc
from equilibrium import HERE, FAMILIES, Equilibrium, load_models, velocity_integrals
from catalogue import write_rows
from cluster_likelihood import _velocity_proposal
from individual.individual_fit import REF, restore_density, mixed_log
from mock_survey import Survey, sky_covariance
from joint_cluster import ClusterData, NAMES, physical_row, read_table, coordinates
from recovery import velocity_log


def refined_profile(model, factor=16):
    """Resolve curvature before using fast linear lookups in the star integral.

    A fractional interpolation error of 0.001 in projected density can shift
    a sum over 12,000 log probabilities by 12. Refine both the potential in
    the numerator and the projected density in the denominator. Keep all the
    original knots and leave the original equilibrium and analytic core alone.
    """
    if factor < 1 or int(factor) != factor:
        raise ValueError("Expected an integer refinement factor >= 1")
    factor = int(factor)
    old = np.log(model.r)
    new = np.interp(
        np.arange((len(old) - 1) * factor + 1) / factor, np.arange(len(old)), old
    )
    r = np.exp(new)
    r[::factor] = model.r

    def smooth(values):
        return CubicSpline(old, values, axis=-1)(new)

    fine = replace(
        model,
        r=r,
        stellar_phi=smooth(model.stellar_phi),
        surface=np.maximum(0, smooth(model.surface)),
        variance=np.maximum(0, smooth(model.variance)),
        enclosed=smooth(model.enclosed),
    )
    if isinstance(model, Equilibrium):
        # The original archive projected a piecewise linear potential. A
        # smoother interpolant changes that integral slightly, so recompute it.
        rho = velocity_integrals(
            r, fine.potential(r), fine.join, fine.s2, fine.ra, fine.A, power=fine.power
        ).T
        fine.surface = project_density(r, rho)
    return fine


def project_density(r, rho, order=112):
    """Both sides of each line of sight, using dz = r du for z = R sinh u."""
    stride = max(1, (len(r) - 1) // 3000)
    R = r[:-1:stride, None]
    x, w = roots_legendre(order)
    umax = np.arccosh(r[-1] / R)
    rr = R * np.cosh(umax * (x + 1) / 2)
    density = CubicSpline(np.log(r), rho, axis=1)
    sigma = np.sum(umax * rr * w * np.maximum(0, density(np.log(rr))), axis=-1)
    profile = CubicSpline(
        np.log(np.r_[R[:, 0], r[-1]]),
        np.column_stack((sigma, np.zeros(len(rho)))),
        axis=1,
    )
    return np.maximum(0, profile(np.log(r)))


class Integrator:
    def __init__(self, data, power, seed):
        self.data = data
        self.unit = qmc.Sobol(4, scramble=True, seed=seed).random_base2(power)
        self.shifts = np.random.default_rng(seed + 1).random((len(data.s), 4))

    def stars(self, m, x, *, members_only=False):
        """Log densities in the observation frame, optionally before adding contaminants."""
        d = self.data
        mean, R, c, s, sky, physical = d.geometry(x)
        # Convert the two sky components to physical km/s at this trial distance.
        scale = physical / sky
        e, n, z = d.y - mean
        y = np.array([scale * (c * e + s * n), scale * (c * n - s * e), z])
        rr, tt, cross = scale**2 * sky_covariance(
            d.evar + x[8] * d.extra[:, 0], d.nvar + x[8] * d.extra[:, 1], d.en, c, s
        )
        broad = velocity_log(y, (rr, tt, d.zvar), cross, d.rv, [80.0**2] * 3)
        ratio = (physical / REF.kms) ** 2
        k = REF.kms / REF.masyr
        ll = np.empty(len(R))
        if np.max(R) >= m.r[-1]:
            raise ValueError("The stellar model must cover every observed sky position")
        for start in range(0, len(R), 96):
            ix = slice(start, start + 96)
            rsky = R[ix, None]
            u = np.clip(
                (self.unit[None, :, :] + self.shifts[ix, None, :]) % 1.0,
                1e-12,
                1 - 1e-12,
            )
            umax = np.arccosh(m.r[-1] / rsky)
            depth = rsky * np.sinh((2 * u[:, :, 0] - 1) * umax)
            r = np.hypot(rsky, depth)
            group = d.group[ix]
            surface = np.empty(len(group))
            prop = np.empty(len(group))
            for j in np.unique(group):
                same = group == j
                surface[same] = np.interp(R[ix][same], m.r, m.surface[j])
                prop[same] = ratio * np.interp(R[ix][same], m.r, m.variance[j, 2])
            # This reference Gaussian is divided out after sampling true velocities.
            proposal = dict(
                pm_e_masyr=y[0, ix] / k,
                pm_n_masyr=y[1, ix] / k,
                err_e_masyr=np.sqrt(rr[ix]) / k,
                err_n_masyr=np.sqrt(tt[ix]) / k,
                pm_corr=cross[ix] / np.sqrt(rr[ix] * tt[ix]),
                rv_kms=y[2, ix],
                err_rv_kms=np.sqrt(d.zvar[ix]),
            )
            v, evidence = _velocity_proposal(proposal, REF, prop, ndtri(u[:, :, 1:]))
            vx, vy, vz = v.transpose(2, 0, 1)
            kinetic = (vx**2 + vy**2 + vz**2) / 2
            L2 = (r * vy) ** 2 + (depth * vx - rsky * vz) ** 2
            logprior = (
                -1.5 * np.log(2 * np.pi * prop[:, None]) - kinetic / prop[:, None]
            )
            logw = (
                evidence[:, None]
                - logprior
                + np.log(2 * umax * r)
                - np.log(len(self.unit))
                - (2 + d.rv[ix].astype(int))[:, None] * np.log(REF.kms)
            )
            offset = logw.max(axis=1)
            f = m.phase_density(group[:, None], r, kinetic / ratio, L2 / ratio)
            prob = restore_density(
                (f * np.exp(logw - offset[:, None])).sum(axis=1), offset, surface, ratio
            )
            if members_only:
                with np.errstate(divide="ignore"):
                    ll[ix] = np.log(prob) + 2 * np.log(scale)
            else:
                ll[ix] = mixed_log(prob, broad[ix], 0.01 * x[9]) + 2 * np.log(scale)
        return ll


def improve(integrator, m, x):
    bounds = np.array(integrator.data.bounds(m))
    steps = np.array(
        [0.005, 0.012, 0.015, 0.015, 0.015, 0.12, 0.075, 0.075, 0.035, 0.035]
    )
    base = integrator.stars(m, x)
    deriv = []
    for i, step in enumerate(steps):
        delta = np.eye(len(x))[i] * step
        plus = np.minimum(x + delta, bounds[:, 1])
        minus = np.maximum(x - delta, bounds[:, 0])
        deriv.append(
            (integrator.stars(m, plus) - integrator.stars(m, minus))
            * step
            / (plus[i] - minus[i])
        )
    D = np.array(deriv)
    step = np.linalg.solve(D @ D.T + 0.03 * np.eye(len(x)), D.sum(axis=1))
    step /= max(1.0, np.max(np.abs(step)) / 3)
    for fraction in (1.0, 0.5, 0.25):
        trial = np.clip(x + fraction * steps * step, *bounds.T)
        if integrator.stars(m, trial).sum() > base.sum():
            return trial
    return x


def run():
    survey = Survey()
    data = ClusterData(survey)
    models = {label: load_models(label) for label, *_ in FAMILIES}
    rows = []

    def add(label, idx, x, integrator, draws, seed, stage):
        m = models[label][idx]
        ll = integrator.stars(m, x).sum()
        rows.append(
            dict(
                family=label,
                model=idx,
                stage=stage,
                draws=draws,
                seed=seed,
                loglike=ll,
                **physical_row(survey, m, x),
                **dict(zip(NAMES, x)),
            )
        )

    screen = Integrator(data, 8, 5622)
    for row in read_table("joint_cluster_fits.csv"):
        if row["sample"] == "all":
            add(
                row["family"],
                int(row["model"]),
                coordinates(row),
                screen,
                256,
                5622,
                "screen",
            )
    write_rows(HERE / "global_df_fits.csv", rows)
    # Carry the leading shape at every q and every shape's leading q forward.
    selected = {}
    for group in ("family", "q"):
        for value in {r[group] for r in rows}:
            choice = max(
                (r for r in rows if r[group] == value), key=lambda r: r["loglike"]
            )
            selected[choice["family"], choice["model"]] = choice
    integ = [
        Integrator(data, p, s)
        for p, s in [(6, 2011), (7, 3187), (10, 6407), (11, 9221)]
    ]
    for (label, idx), r in sorted(selected.items()):
        m = models[label][idx]
        x = coordinates(r)
        for work in integ[:2]:
            x = improve(work, m, x)
        add(label, idx, x, integ[2], 1024, 6407, "refit")
        add(label, idx, x, integ[3], 2048, 9221, "refit")
        write_rows(HERE / "global_df_fits.csv", rows)
        print(label, idx, flush=True)


def polish():
    """Refine and independently check the leading zero- and low-mass solutions."""
    # An independent, higher-resolution check of the small difference between
    # the best zero and nonzero masses. Also challenge them with the two best
    # populations from the original screen at each of the two lowest fractions.
    source = read_table("global_df_fits.csv")
    full = [r for r in source if r["draws"] == "2048"]
    screen = [r for r in source if r["stage"] == "screen"]
    choices = {}
    for fraction in (0.0, 0.001):
        for r in sorted(
            (r for r in screen if float(r["q"]) == fraction),
            key=lambda r: -float(r["loglike"]),
        )[:2]:
            choices[r["family"], int(r["model"])] = r
    for group in (
        [r for r in full if float(r["q"]) == 0],
        [r for r in full if float(r["q"]) > 0],
    ):
        r = max(group, key=lambda r: float(r["loglike"]))
        choices[r["family"], int(r["model"])] = r
    survey = Survey()
    data = ClusterData(survey)
    runs = [
        Integrator(data, p, s)
        for p, s in [(8, 1177), (9, 8729), (11, 3207), (12, 6871)]
    ]
    result = []
    for (label, idx), r in sorted(choices.items()):
        previous = next(
            (a for a in full if a["family"] == label and int(a["model"]) == idx), r
        )
        x = coordinates(previous)
        m = load_models(label)[idx]
        for opt in runs[:2]:
            x = improve(opt, m, x)
        for check, draws, seed in zip(runs[2:], (2048, 4096), (3207, 6871)):
            result.append(
                dict(
                    family=label,
                    model=idx,
                    stage="polished",
                    draws=draws,
                    seed=seed,
                    loglike=check.stars(m, x).sum(),
                    **physical_row(survey, m, x),
                    **dict(zip(NAMES, x)),
                )
            )
        write_rows(HERE / "global_df_check.csv", result)
        print("Checked", label, idx, flush=True)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--polish-only",
        action="store_true",
        help="Use the existing global DF screening and refits",
    )
    if not parser.parse_args().polish_only:
        run()
    polish()
