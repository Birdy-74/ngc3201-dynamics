"""Calibrate the ACS colour sequence and estimate relative dust extinction.

Positions here are HUGS pixels, 1-based as in its catalogue. Extinction is in
magnitudes in F606W. A positive local offset means a star looks dimmer and
redder than it would behind the median amount of dust in this field.
"""

import json
from functools import lru_cache

import numpy as np
from scipy.spatial import cKDTree
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter1d

from profiles import HERE, read, save

DISTANCE = 4.8  # kpc, reference used in the earlier Gaia photometry exercise
MU = 5 * np.log10(100 * DISTANCE)
CENTRE = (154.4034, -46.4125)  # same centre as the motion analysis


def xy_offsets(ra, dec):
    """Tangent-plane offsets in arcseconds from the catalogue centre."""
    lon, lat = np.radians(CENTRE)
    a, b = np.radians(ra), np.radians(dec)
    den = np.sin(b) * np.sin(lat) + np.cos(b) * np.cos(lat) * np.cos(a - lon)
    e = np.cos(b) * np.sin(a - lon) / den
    n = (np.sin(b) * np.cos(lat) - np.cos(b) * np.sin(lat) * np.cos(a - lon)) / den
    return np.rad2deg(np.column_stack([e, n])) * 3600


@lru_cache(None)
def track(tag="acs"):
    path = (
        HERE.parent / "parsec_ngc3201.dat"
        if tag == "gaia"
        else HERE / f"parsec_{tag}.dat"
    )
    return np.loadtxt(path)


def main_sequence(tag="acs"):
    tab = track(tag)
    keep = tab[:, 9] == 1
    return tab[keep, 5], tab[keep, -4] + MU, tab[keep, -4] - tab[keep, -1]


def ms_mass(mag, tag="acs", distance=DISTANCE):
    mass, m, _ = main_sequence(tag)
    return np.interp(
        mag - 5 * np.log10(distance / DISTANCE),
        m[::-1],
        mass[::-1],
        left=np.nan,
        right=np.nan,
    )


def ms_mag(mass, tag="acs", distance=DISTANCE):
    raw, m, _ = main_sequence(tag)
    return np.interp(mass, raw, m, left=np.nan, right=np.nan) + 5 * np.log10(
        distance / DISTANCE
    )


def theory(mag):
    _, m, c = main_sequence()
    return np.interp(mag, m[::-1], c[::-1])


def reddening_ratio():
    """ACS E(606-814)/A606 from the same stellar models with and without dust."""
    a, b = track(), track("clear")
    np.testing.assert_allclose(a[:, 3], b[:, 3])
    keep = (a[:, 9] == 1) & (a[:, 5] > 0.35)
    ratio = 1 - (a[keep, -1] - b[keep, -1]) / (a[keep, -4] - b[keep, -4])
    return float(np.median(ratio))


@lru_cache(None)
def hugs():
    h = read("hugs.csv.gz")
    # The public file lists R0000905 twice, 0.006 pixels apart. Keep the
    # first measurement only and check that repeated IDs identify one object.
    _, first, inverse = np.unique(h["hugs_id"], return_index=True, return_inverse=True)
    for key, tol in [("x", 0.1), ("y", 0.1), ("F606W", 0.02), ("F814W", 0.02)]:
        if np.any(abs(h[key] - h[key][first[inverse]]) > tol):
            raise ValueError(
                f"Conflicting entries with the same HUGS identifier ({key})"
            )
    return h[np.sort(first)]


def reliable(h):
    return (
        (h["F606W"] > 13)
        & (h["F606W"] < 25)
        & (h["F814W"] > 11)
        & (h["good606"] >= 1)
        & (h["good814"] >= 1)
        & (h["n606"] >= 2)
        & (h["n814"] >= 2)
        & (h["n606"] < 99)
        & (h["n814"] < 99)
        & (h["good606"] < 99)
        & (h["good814"] < 99)
        & (h["q606"] > 0.85)
        & (h["q814"] > 0.85)
        & (h["rms606"] < 0.12)
        & (h["rms814"] < 0.12)
    )


def arcsec_matrix(h):
    pos = xy_offsets(h["ra"], h["dec"])
    design = np.column_stack([h["x"] - 5000, h["y"] - 5000, np.ones(len(h))])
    return np.linalg.lstsq(design, pos, rcond=None)[0]


def ridge(v, c, keep):
    """Empirical median main-sequence colour. Limit the effect of red binaries."""
    bins = np.arange(17.9, 24.31, 0.2)
    offset = []
    for m in bins:
        delta = c - theory(v)
        take = keep & (abs(v - m) < 0.14) & (abs(delta) < 0.20)
        selected = delta[take]
        if len(selected) < 20:
            raise ValueError("Insufficient main-sequence anchors")
        med = np.median(selected)
        offset.append(np.median(selected[abs(selected - med) < 0.10]))
    return bins, gaussian_filter1d(offset, 1.2)


def map_dust(xy, v, c, reference, axis, ratio):
    # A displacement along the reddening vector moves the star both across
    # and along the sequence. Divide by the component across the sequence.
    knots = np.arange(18.1, 20.61, 0.25)
    median = np.array(
        [np.median((c - theory(v))[reference & (abs(v - k) < 0.18)]) for k in knots]
    )
    residual = c - theory(v) - np.interp(v, knots, median)
    slope = (theory(v + 0.1) - theory(v - 0.1)) / 0.2
    shift = residual[reference] / (ratio - slope[reference])
    xx, yy = np.meshgrid(axis, axis, indexing="ij")
    neighbours = cKDTree(xy[reference]).query(
        np.column_stack([xx.ravel(), yy.ravel()]), k=75
    )[1]
    result = np.median(shift[neighbours], axis=1).reshape(xx.shape)
    result -= np.median(shift)
    return RegularGridInterpolator(
        (axis, axis), result, bounds_error=False, fill_value=0.0
    )


class Calibration:
    def __init__(self):
        h = hugs()
        self.matrix = arcsec_matrix(h)
        xy = np.column_stack([h["x"], h["y"]])
        radius = np.linalg.norm(self.sky(xy), axis=1)
        v = h["F606W"]
        c = v - h["F814W"]
        ok = reliable(h) & (radius < 99)
        ref = (
            ok
            & (h["p_member"] >= 90)
            & (v > 18)
            & (v < 20.8)
            & (abs(c - theory(v)) < 0.095)
        )
        self.ref = ref
        self.axis = np.linspace(2400, 7600, 81)
        self.ratio = reddening_ratio()
        self.dust = map_dust(xy, v, c, ref, self.axis, self.ratio)
        dv = self.dust(xy)
        self.knots, self.shift = ridge(v - dv, c - self.ratio * dv, ok)

    def sky(self, xy):
        return (xy - 5000) @ self.matrix[:2] + self.matrix[2]

    def pixels(self, sky):
        return (sky - self.matrix[2]) @ np.linalg.inv(self.matrix[:2]) + 5000

    def correction(self, v):
        return np.interp(v, self.knots, self.shift)

    def colour(self, v):
        return theory(v) + self.correction(v)

    def correct(self, xy, v, i):
        dv = self.dust(xy)
        return v - dv, (v - i) - self.ratio * dv


def run():
    cal = Calibration()
    h = hugs()
    xy = np.column_stack([h["x"], h["y"]])
    v = h["F606W"]
    c = v - h["F814W"]
    fold = np.random.default_rng(713).integers(2, size=len(h))
    # Do reference stars omitted from the local map also get closer to the ridge?
    offsets = []
    for group in [0, 1]:
        use = cal.ref & (fold != group)
        test = cal.ref & (fold == group)
        dust = map_dust(xy, v, c, use, cal.axis, cal.ratio)
        dv = dust(xy[test])
        for delta in [0 * dv, dv]:
            m = v[test] - delta
            error = c[test] - cal.ratio * delta - cal.colour(m)
            offsets.append(float(1.4826 * np.median(abs(error - np.median(error)))))
    r = np.linalg.norm(cal.sky(xy), axis=1)
    summary = dict(
        reference_count=int(cal.ref.sum()),
        ratio=cal.ratio,
        differential_f606w_percentile_5_50_95=np.percentile(
            cal.dust(xy[r < 90]), [5, 50, 95]
        ).tolist(),
        split_colour_scatter_before_after=np.reshape(offsets, (2, 2)).tolist(),
        pixel_to_arcsec=cal.matrix.tolist(),
    )
    print(summary)
    (HERE / "calibration.json").write_text(json.dumps(summary, indent=2) + "\n")
    save(
        "sequence.csv",
        [
            dict(
                F606W=m,
                model_colour=theory(m),
                empirical_colour=cal.colour(m),
                mass_msun=ms_mass(m),
            )
            for m in cal.knots
        ],
    )


if __name__ == "__main__":
    run()
