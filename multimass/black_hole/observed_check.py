"""Check the central velocity fit against the full, non-Gaussian stellar DF.

The mock recovery experiment fits moments for speed. Here we also integrate
the DF over each star's unknown depth and velocity. A second scrambled Sobol
sequence independently checks the numerical precision of the likelihood ratios.
"""

import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc
from equilibrium import HERE, FAMILIES, energy_df, load_models
from catalogue import write_rows
from individual.individual_fit import REF, restore_density, mixed_log
from cluster_likelihood import _velocity_proposal
from mock_survey import Survey, Catalogue, HALF_RADIUS, SPEED, STELLAR_MASS, REFERENCE
from recovery import ERROR_SHARES, MASS_FACTORS, fit, velocity_log
from models import BRIGHT, FAINT


def subset(cat, take):
    return Catalogue(*(value[..., take] for value in vars(cat).values()))


def df_grid(cat, models, power, seed):
    scores = np.zeros((len(models), len(ERROR_SHARES), len(MASS_FACTORS)))
    unit = qmc.Sobol(5, scramble=True, seed=seed).random_base2(power)
    shifts = np.random.default_rng(seed + 1).random((len(cat.R), 5))
    ratios = MASS_FACTORS * (SPEED / REF.kms) ** 2
    # The old integration routine uses a reference unit for angles and for km/s.
    k = REF.kms / REF.masyr
    for start in range(0, len(cat.R), 64):
        take = slice(start, start + 64)
        block = subset(cat, take)
        u = np.clip((unit[None, :, :] + shifts[take, None, :]) % 1.0, 1e-12, 1 - 1e-12)
        normal = ndtri(u[:, :, 1:4])
        los = np.isfinite(block.motion[2])
        # This Gaussian only proposes integration points. Its density is divided
        # out below, so the sampled model retains its own escape speed and tails.
        proposal_var = np.full(len(block.R), (6.0 / REF.kms) ** 2)
        # A second, wider proposal samples the long velocity tails possible near
        # a point mass. Both conditional proposal densities enter every weight.
        wide_var = (11.0**2 + 0.06 * SPEED**2 / np.maximum(block.R, 0.001)) / REF.kms**2
        proposals = []
        for eta in ERROR_SHARES:
            rr, tt, cross = block.covariance[:3] + eta * block.extra
            data = dict(
                pm_e_masyr=block.motion[0] / k,
                pm_n_masyr=block.motion[1] / k,
                err_e_masyr=np.sqrt(rr) / k,
                err_n_masyr=np.sqrt(tt) / k,
                pm_corr=cross / np.sqrt(rr * tt),
                rv_kms=block.motion[2],
                err_rv_kms=np.sqrt(block.covariance[3]),
            )
            narrow, narrow_evidence = _velocity_proposal(
                data, REF, proposal_var, normal
            )
            wide, wide_evidence = _velocity_proposal(data, REF, wide_var, normal)
            v = np.where(u[:, :, 4, None] < 0.5, narrow, wide)
            kinetic = (v * v).sum(axis=2) / 2

            def log_proposal_over_measurement(var, evidence):
                return (
                    -1.5 * np.log(2 * np.pi * var[:, None])
                    - kinetic / var[:, None]
                    - evidence[:, None]
                )

            log_mix = np.logaddexp(
                log_proposal_over_measurement(proposal_var, narrow_evidence),
                log_proposal_over_measurement(wide_var, wide_evidence),
            ) - np.log(2.0)
            log_w = (
                -log_mix
                - np.log(len(unit))
                - (2 + los.astype(int))[:, None] * np.log(REF.kms)
            )
            offset = log_w.max(axis=1)
            weights = np.exp(log_w - offset[:, None])
            broad = velocity_log(
                block.motion, (rr, tt, block.covariance[3]), cross, los, [80.0**2] * 3
            )
            proposals.append((v, kinetic, offset, weights, broad))
        for ki, model in enumerate(models):
            R = block.R[:, None]
            umax = np.arccosh(model.r[-1] / R)
            z = R * np.sinh((2 * u[:, :, 0] - 1) * umax)
            r = np.hypot(R, z)
            jac = 2 * umax * r  # dz/du, including both sides of the cluster
            phi = model.potential(r)
            j = block.group
            surface = np.empty(len(j))
            for group in np.unique(j):
                same = j == group
                surface[same] = np.interp(block.R[same], model.r, model.surface[group])
            s2 = model.s2[j, None]
            for ei, (v, kinetic, offset, weights, broad) in enumerate(proposals):
                vx, vy, vz = v.transpose(2, 0, 1)
                L2 = (r * vy) ** 2 + (z * vx - R * vz) ** 2
                angular = L2 / (2 * model.ra[j, None] ** 2 * s2)
                w = weights * jac * model.A[j, None]
                for mi, ratio in enumerate(ratios):
                    f = energy_df(
                        phi - kinetic / ratio, model.join, s2, model.power
                    ) * np.exp(-angular / ratio)
                    # Dividing the depth integral by the tracer surface density
                    # conditions on the measured sky position; counts do not enter.
                    core = restore_density((w * f).sum(axis=1), offset, surface, ratio)
                    scores[ki, ei, mi] += mixed_log(core, broad).sum()
    return scores


def record(rows, data, model_label, method, models, grid, size=1.0, seed=0):
    if isinstance(grid, tuple):
        grid, masses = grid
    else:
        masses = np.broadcast_to(MASS_FACTORS, grid.shape)
    for setting in ("quoted", "profiled"):
        table = grid[:, :1] if setting == "quoted" else grid
        best = table.max()
        for index, model in enumerate(models):
            cell = table[index]
            ei, mi = np.unravel_index(cell.argmax(), cell.shape)
            mstar = STELLAR_MASS * masses[index, ei, mi] * size
            rows.append(
                dict(
                    sample=data,
                    family=model_label,
                    statistic=method,
                    noise_fit=setting,
                    seed=seed,
                    q=round(float(model.q), 6),
                    fitted_stellar_msun=mstar,
                    fitted_bh_msun=mstar * model.q,
                    gaia_excess_share=ERROR_SHARES[ei],
                    loglike=cell[ei, mi],
                    loss=2 * (best - cell[ei, mi]),
                )
            )


def run():
    survey = Survey()
    models = load_models()
    real = survey.observed()
    offset = [float(REFERENCE[k]) for k in ("centre_e_arcsec", "centre_n_arcsec")]
    variations = [
        ("Gaia", real, 1.0),
        ("Gaia_bright", subset(real, real.group == BRIGHT), 1.0),
        ("Gaia_faint", subset(real, real.group == FAINT), 1.0),
        ("Gaia_shifted_centre", survey.observed(offset), 1.0),
    ]
    for size in (0.85, 1.15):
        variations.append(
            (f"Gaia_size_{size}", survey.observed(half_radius=size * HALF_RADIUS), size)
        )
    rows = []
    for name, cat, size in variations:
        record(rows, name, "baseline", "moments", models, fit(cat, models), size)
    for label, *_ in FAMILIES[1:]:
        alternate = load_models(label)
        record(rows, "Gaia", label, "moments", alternate, fit(real, alternate))
    # These validation mocks were excluded from every calibration and power table.
    samples = [("Gaia", real)]
    for i in (0, 5):
        cat = survey.draw(
            models[i], "extra", np.random.default_rng(430 + int(i)), fixed=True
        )
        name = f"validation_mock_q{float(models[i].q):.3f}"
        samples.append((name, cat))
        record(rows, name, "baseline", "moments", models, fit(cat, models))
    for name, cat in samples:
        for power, seed in [(10, 7261), (11, 9241), (12, 3427)]:
            record(
                rows,
                name,
                "baseline",
                f"full_DF_{2**power}",
                models,
                df_grid(cat, models, power, seed),
                seed=seed,
            )
            print(f"Integrated {name}, {2**power} draws per star", flush=True)
    write_rows(HERE / "central_profiles.csv", rows)


if __name__ == "__main__":
    run()
