"""A one-minute introduction. Run this before following the full experiment."""

import numpy as np

from cluster_model import Distribution, Potential
from mock_gaia import Scales


def main():
    cluster = Potential()  # gravity from the Plummer stars alone
    isotropic = Distribution(cluster, alpha=0)
    radial = Distribution(cluster, alpha=0.65)  # same density; different orbital mix
    r = np.array([0.1, 0.5, 1.0, 2.0, 5.0])  # 3D radius, in units of the Plummer radius b

    # Integrating each DF over velocities returns rho and the two intrinsic variances.
    rho_iso, _, _ = isotropic.moments(r)
    rho, sigma_r2, sigma_t2 = radial.moments(r)
    beta = 1 - sigma_t2 / sigma_r2  # sigma_t2 is ONE tangential component
    print("  r/b    rho(radial)/rho(isotropic)      beta")
    for radius, ratio, anisotropy in zip(r, rho / rho_iso, beta):
        print(f"{radius:5.1f}{ratio:24.7f}{anisotropy:13.4f}")

    # An observer can measure the projected separation R but lacks the depth z.
    # At R=b, average local velocity moments along the entire line of sight.
    R = 1.0
    variances = radial.projected_variances(R)[:, 0]
    sigma = Scales().kms * np.sqrt(variances)
    print("\nAt projected R=b, the predicted dispersions in km/s are")
    for name, value in zip(
        ["sky-radial proper motion", "sky-tangential proper motion", "line-of-sight velocity"],
        sigma,
    ):
        print(f"  {name:31s}{value:.3f}")


if __name__ == "__main__":
    main()
