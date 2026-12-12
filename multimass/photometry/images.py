"""Count stars on the ACS images and repeat the measurement with planted stars.

A real star and an injected star must pass exactly the same detection, aperture
photometry and colour cuts. These tests calibrate OUR stack measurements only.
HUGS and HACKS used different software and their own exposure-level cuts.
"""

import argparse
from pathlib import Path
import json
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.spatial import cKDTree

from colours import Calibration, hugs, reliable, ms_mass, ms_mag
from profiles import HERE, save

RINGS = np.array([0.0, 6.0, 20.0, 40.0, 60.0, 90.0])
SIZE = 8
DY, DX = np.mgrid[-SIZE : SIZE + 1, -SIZE : SIZE + 1]
R2 = DX**2 + DY**2
APERTURE = R2 <= 6
SKY = (R2 >= 25) & (R2 <= 64)
HALO = (R2 >= 9) & (R2 < 49)
# The first retained FITS pixel has catalogue coordinate 2501 in each axis.
FIRST = 2501
MAG_RANGE = (17.75, 24.35)


def patches(images, xy, margin=0):
    """Return shape (bands, stars, height, width) centred on integer pixel xy."""
    x, y = xy.T
    s = SIZE + margin
    yy, xx = np.mgrid[-s : s + 1, -s : s + 1]
    return images[:, y[:, None, None] + yy, x[:, None, None] + xx]


def measure(stamps):
    """Measure both filters with one centre, even when the motion is unknown."""
    background = np.median(stamps[:, :, SKY], axis=-1)
    flux = stamps[:, :, APERTURE].sum(axis=-1) - APERTURE.sum() * background
    peak = stamps[:, :, SIZE, SIZE] - background
    # Reject a very sharp or broad core, saturation and bright neighbours.
    # Save the neighbour ratio separately so we can vary the isolation cut.
    halo = (stamps[:, :, HALO].max(axis=-1) - background) / np.maximum(1.0, peak)
    concentration = peak / np.maximum(1.0, flux)
    ok = (
        (peak > 40)
        & (concentration > 0.085)
        & (concentration < 0.19)
        & (stamps[:, :, APERTURE].max(axis=-1) < 60000)
    ).all(axis=0)
    return flux, halo.max(axis=0), ok


def find(images, cal, origin):
    """All strict local peaks above threshold in the sum of the two images."""
    combined = images[0] + images[1]
    neighbours = np.ones((3, 3), bool)
    neighbours[1, 1] = False
    peak = maximum_filter(combined, footprint=neighbours)
    y, x = np.nonzero((combined > peak) & (combined > 100))
    ny, nx = combined.shape
    # Leave the extra border needed when an isolated source becomes a donor.
    margin = SIZE + 1
    inside = (y >= margin) & (x >= margin) & (y < ny - margin) & (x < nx - margin)
    xy = np.column_stack([x[inside], y[inside]])
    xy = xy[np.linalg.norm(cal.sky(xy + origin), axis=1) < RINGS[-1]]
    values = []
    for start in range(0, len(xy), 2048):
        pos = xy[start : start + 2048]
        f, h, ok = measure(patches(images, pos))
        values.append(np.column_stack([pos, f.T, h])[ok])
    table = np.concatenate(values)
    return table[:, :2].astype(int), table[:, 2:4], table[:, 4]


def photometer(images, xy, flux, halo, origin):
    """Fit zero points on half of the HUGS anchors. Test on the other half."""
    h = hugs()
    centres = np.column_stack([h["x"], h["y"]])
    dist, j = cKDTree(centres).query(xy + origin)
    nearest = cKDTree(xy + origin).query(centres)[1]
    paired = (dist < 0.9) & (nearest[j] == np.arange(len(j)))
    H = h[j]
    magnitudes = np.column_stack([H["F606W"], H["F814W"]])
    quality = paired & reliable(H) & (halo < 0.35)
    anchors = quality & (H["F606W"] > 18.0) & (H["F606W"] < 20.8)
    train = np.random.default_rng(423).integers(2, size=len(h))[j] == 0
    zp = np.median((magnitudes + 2.5 * np.log10(flux))[anchors & train], axis=0)
    residual = zp - 2.5 * np.log10(flux) - magnitudes
    test = quality & ~train
    validation = []
    for lo, hi in [(18, 20), (20, 22), (22, 23.2), (23.2, 24)]:
        use = test & (H["F606W"] >= lo) & (H["F606W"] < hi)
        errors = residual[use]
        validation.append(
            dict(
                lo=lo,
                hi=hi,
                n=int(use.sum()),
                delta606=np.median(errors[:, 0]),
                delta814=np.median(errors[:, 1]),
                median_abs606=np.median(abs(errors[:, 0])),
                median_abs814=np.median(abs(errors[:, 1])),
                median_abs_colour=np.median(abs(errors[:, 0] - errors[:, 1])),
            )
        )
    # Build a library of real two-band star shapes with random subpixel
    # phases. Each template is indexed by the catalogue magnitude, so the
    # simulated stars retain variations in light falling outside our aperture.
    use = anchors & train & (halo < 0.225) & (np.max(abs(residual), axis=1) < 0.12)
    stamps = patches(images, xy[use], 1)
    sky = np.median(stamps[:, :, 1:-1, 1:-1][:, :, SKY], axis=-1)
    yy, xx = np.mgrid[-9:10, -9:10]
    taper = np.clip((7.0 - np.hypot(xx, yy)) / 2.0, 0.0, 1.0)
    templates = np.maximum(0.0, stamps - sky[:, :, None, None]) * taper
    templates /= 10 ** (-0.4 * (magnitudes[use] - zp).T[:, :, None, None])
    if use.sum() < 80:
        raise ValueError("Too few isolated images for injection")
    report = dict(
        zero_points=zp.tolist(),
        training_n=int((anchors & train).sum()),
        templates=int(use.sum()),
        matches=int(paired.sum()),
    )
    return (
        zp,
        templates.astype("f4"),
        np.where(paired, H["p_member"], -1),
        validation,
        report,
    )


def random_sky(cal, rng, n, lo, hi):
    # Draw uniformly in *area*, including any gaps, bright stars and bad pixels.
    r = np.sqrt(rng.uniform(lo**2, hi**2, n))
    theta = rng.uniform(0, 2 * np.pi, n)
    xy = cal.pixels(r[:, None] * np.column_stack([np.cos(theta), np.sin(theta)]))
    return np.rint(xy).astype(int), r


def inject(images, cal, zp, templates, positions, truth, colour, rng, gain, origin):
    """One artificial source at a time. Only a 19-pixel cutout can affect it."""
    n = len(truth)
    local = positions - origin
    stamps = patches(images, local, 1)
    dust = cal.dust(positions)
    apparent = np.array([truth + dust, truth - colour + (1 - cal.ratio) * dust])
    donor = templates[:, rng.integers(0, templates.shape[1], n)]
    expected = donor * 10 ** (-0.4 * (apparent - zp[:, None]))[:, :, None, None]
    stamps += rng.poisson(gain * expected) / gain
    # Find the strongest strict local maximum within one pixel in each axis
    # of the nominal injected peak. Use the same 3x3 comparison as find().
    patch = stamps[:, :, 7:12, 7:12].sum(axis=0)
    neighbours = np.ones((1, 3, 3), bool)
    neighbours[0, 1, 1] = False
    maxima = (patch > maximum_filter(patch, footprint=neighbours)) & (patch > 100)
    maxima = maxima[:, 1:4, 1:4].reshape(n, 9)
    peaks = patch[:, 1:4, 1:4].reshape(n, 9)
    k = np.argmax(np.where(maxima, peaks, -np.inf), axis=1)
    yy, xx = k // 3, k % 3
    centred = stamps[
        :,
        np.arange(n)[:, None, None],
        yy[:, None, None] + DY + SIZE,
        xx[:, None, None] + DX + SIZE,
    ]
    flux, halo, ok = measure(centred)
    mag = zp[:, None] - 2.5 * np.log10(np.maximum(1, flux))
    v, c = cal.correct(positions, mag[0], mag[1])
    detected = maxima.any(axis=1) & ok
    # A random pre-existing star can be identified as the target. Demand
    # compatible light in both filters as well as the positional agreement.
    matched = detected & (np.max(abs(mag - apparent), axis=0) < 0.30)
    return np.column_stack([v, c, halo, detected, matched])


def unresolved(primary, cal, q):
    """Apparent brightness and colour of pairs whose two fluxes add."""
    other = ms_mag(q * ms_mass(primary))
    if not np.isfinite(other).all():
        raise ValueError("Companion is outside the mass grid")
    v = np.stack([primary, other])
    i = v - cal.colour(v)

    def combine(mag):
        return -2.5 * np.log10((10 ** (-0.4 * mag)).sum(axis=0))

    bright = combine(v)
    return bright, bright - combine(i)


def trial(images, cal, zp, templates, lo, hi, n, seed, gain, origin, pairs=False):
    rng = np.random.default_rng(seed)
    pos, r = random_sky(cal, rng, n, lo, hi)
    # Go beyond both ends of the useful main sequence to measure bin leakage.
    primary = rng.uniform(*MAG_RANGE, n)
    q = rng.choice([0.60, 0.80, 0.95], n) if pairs else np.zeros(n)
    truth, colour = (
        unresolved(primary, cal, q) if pairs else (primary, cal.colour(primary))
    )
    colour = colour + rng.normal(0.0, 0.012, n)
    results = []
    for start in range(0, n, 512):
        i = slice(start, start + 512)
        results.append(
            inject(
                images,
                cal,
                zp,
                templates,
                pos[i],
                truth[i],
                colour[i],
                rng,
                gain,
                origin,
            )
        )
    return np.column_stack(
        [r, primary, colour, np.concatenate(results), np.full(n, gain), q, truth]
    ).astype("f4")


def main(root, stars):
    cal = Calibration()
    images = np.stack([np.load(root / f"stack{b}.npy") for b in (606, 814)])
    assert images.shape == (2, 5000, 5000) and np.isfinite(images).all()
    origin = np.array([FIRST, FIRST])
    xy, flux, halo = find(images, cal, origin)
    zp, templates, membership, validation, report = photometer(
        images, xy, flux, halo, origin
    )
    positions = xy + origin
    v, i = (zp - 2.5 * np.log10(flux)).T
    corrected, c = cal.correct(positions, v, i)
    r = np.linalg.norm(cal.sky(positions), axis=1)
    real = np.column_stack([positions, r, corrected, c, halo, membership]).astype("f4")
    print(len(real), report, flush=True)
    save("aperture_check.csv", validation)
    report.update(measured=len(real), trials_per_ring=stars)
    results = []
    for j, (lo, hi) in enumerate(zip(RINGS, RINGS[1:])):
        # Four long exposures contribute. Also test one effective exposure
        # to see how sensitive the correction is to the photon-noise model.
        for gain, n, pairs in [
            (4, stars, False),
            (1, stars // 3, False),
            (4, stars // 2, True),
        ]:
            test = trial(
                images,
                cal,
                zp,
                templates,
                lo,
                hi,
                n,
                30490 + 10 * j + gain + int(pairs),
                gain,
                origin,
                pairs,
            )
            results.append(test)
            print(lo, hi, gain, n, pairs, round(test[:, 7].mean(), 4), flush=True)
    (HERE / "image_check.json").write_text(json.dumps(report, indent=2) + "\n")
    np.savez_compressed(
        HERE / "stack_trials.npz",
        sources=real,
        trials=np.concatenate(results),
        source_columns="x y radius v colour halo hugs_probability",
        trial_columns="radius primary_v true_colour v colour halo detected matched gain q true_v",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--stars", type=int, default=30000)
    args = parser.parse_args()
    main(args.folder, args.stars)
