"""How much do the innermost stars, centre and assumed stellar profile matter?

Use the same training and test stars throughout. These are conditional predictions
at specified centres, not a fit of the centre to the 372 test stars.
"""

import numpy as np
from dynamics import HERE, HOSTS
from compare import Hubble, core, model_for
from predict_core import INNER, train
from global_df import Integrator, refined_profile
from catalogue import write_rows


def assignments():
    for dx, dy in [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)]:
        yield HOSTS[0], 6.0, False, dx, dy
    yield HOSTS[0], 8.0, False, 0, 0
    yield HOSTS[0], 6.0, True, 0, 0
    for host in HOSTS[1:]:
        yield host, 6.0, False, 0, 0


def run():
    h = core()
    rows = []
    grids = {}
    for host, size, raw, dx, dy in assignments():
        training = Hubble(h[h["radius_arcsec"] >= INNER], raw=raw)
        data = Hubble(h[h["radius_arcsec"] < INNER], raw=raw)
        if host not in grids:
            grids[host] = [("none", 0.0, model_for(host, "none", 0.0))]
            for kind in ("point", "extended"):
                grids[host].append((kind, 0.005, model_for(host, kind, 0.005)))
        radius = data.s["radius_arcsec"]
        estimates = {}
        for kind, q, m in grids[host]:
            x = train(training, m, size, (dx, dy))
            approx = data.score(m, x)
            fine = refined_profile(m)
            ll = [
                data.score(fine, x, Integrator(data, power, seed))
                for power, seed in [(10, 9925), (11, 3812)]
            ]
            if not q:
                reference = [approx, *ll]
                continue
            losses = [2 * (a - b) for a, b in zip(reference, [approx, *ll])]
            estimates[kind] = losses[-1].sum()
            rows.append(
                dict(
                    host=host,
                    size_arcmin=size,
                    raw=raw,
                    east_arcsec=dx,
                    north_arcsec=dy,
                    kind=kind,
                    q=q,
                    moments=losses[0].sum(),
                    full1024=losses[1].sum(),
                    full2048=losses[2].sum(),
                    inner6=losses[2][radius < 6].sum(),
                    annulus6_24=losses[2][radius >= 6].sum(),
                    no_nearest=losses[2].sum() - losses[2][np.argmin(radius)],
                )
            )
        print(host, size, raw, dx, dy, estimates, flush=True)
    write_rows(HERE / "centre.csv", rows)


if __name__ == "__main__":
    run()
