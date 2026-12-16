"""Fetch central comparison fields without a magnitude or motion cut from ESA."""

from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from download_gaia import RA, DEC, fetch_table


def fetch():
    info = {}
    for dr in (3, 4):
        columns = "g.ra, g.dec, g.phot_g_mean_mag, g.pmra, g.pmdec"
        if dr == 3:
            columns += ", g.astrometric_matched_transits"
        # Leave extra sky around the 90 arcsec aperture for epoch propagation.
        info[str(dr)] = fetch_table(
            HERE,
            f"central_dr{dr}",
            f"gaiadr{dr}.gaia_source AS g",
            columns,
            f"1 = CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{RA},{DEC},0.03))",
        )
        print(dr, info[str(dr)], flush=True)
    info["validation"] = fetch_table(
        HERE,
        "validation_dr4",
        "gaiadr4.gaia_source AS g",
        columns,
        f"1 = CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{RA},{DEC},0.03))"
        " AND g.phot_g_n_obs > 1 AND g.astrometry_origin <> 'crowded_field_source'",
    )
    (HERE / "fields.json").write_text(json.dumps(info, indent=2) + "\n")


if __name__ == "__main__":
    fetch()
