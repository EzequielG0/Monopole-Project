"""
sim_b_field_integral.py
-----------------------
Part 2 — Simulation B: Numerical referee for the static charge-monopole
electromagnetic field angular momentum integral (plus Optional Bonus:
total field linear momentum P_field = 0 and origin-shift invariance).

Course: Electromagnetic Theory (FIS 4601E), USFQ
Author: Martin Ezequiel Guerrero (ID: 00335767)

Setup (dimensionless coupling g = mu0 * q * q_m / (4 * pi) = 1):
    - Magnetic monopole q_m fixed at the origin (0, 0, 0).
    - Electric charge q fixed on the z-axis at (0, 0, d), with d > 0.
    - Exact analytic prediction from Part 1:
          L_field = (0, 0, -1), strictly independent of d > 0.
    - Optional bonus prediction:
          P_field = (0, 0, 0), so L_field is independent of the choice of origin.

Integrand in cylindrical coordinates (rho, phi, z), with
r = sqrt(rho^2 + z^2) and s = sqrt(rho^2 + (z - d)^2):
    L_z = -(1/2) * int_0^inf drho int_-inf^inf dz [ rho^3 * d / (r^3 * s^3) ]

Singularity and infinite-domain handling:
    1. Excised finite spherical domain V_{delta, R} in cylindrical coordinates:
       - Exclude the axial core rho < delta around the singular points (0, 0)
         and (0, d).
       - Truncate to the sphere r <= R with exact limits z in [-sqrt(R^2-rho^2),
         +sqrt(R^2-rho^2)] (zero staircase error).
       - Use logarithmically graded composite Gauss-Legendre panels in rho and
         source-aligned panels in z (split at z = 0 and z = d).
       Analytic theory (Part 1 + Legendre orthogonality) predicts:
         * Exact outer spherical cutoff error: L_z(R) - (-1) = +(2/3) * (d / R)
           for all R > d (all l >= 2 multipoles integrate to zero against P_1).
         * Axial core excision error: O((delta / d)^2).
    2. Compactified infinite-domain mapping (cross-check with no cutoff R):
       rho = tan(u), z = tan(v) maps [0, inf) x (-inf, inf) onto a finite
       rectangle independent of d (no rescaling trick), evaluated with
       geometrically graded open Gauss-Legendre panels split at z = 0 and z = d.

Outputs (saved in ./figures/):
    - sim_b_d_independence.png : L_z vs separation d and density heatmap
    - sim_b_convergence.png    : Convergence vs grid resolution N, cutoff R, and core delta
"""

import os
import numpy as np
import matplotlib.pyplot as plt
from numpy.polynomial.legendre import leggauss

# Output directory for figures
FIG_DIR = "figures"
os.makedirs(FIG_DIR, exist_ok=True)


# =============================================================================
# 1. COMPOSITE GAUSS-LEGENDRE QUADRATURE HELPERS
# =============================================================================
def gauss_legendre_interval(a, b, n_nodes):
    """Return Gauss-Legendre nodes and weights mapped from [-1, 1] to [a, b]."""
    xi, wi = leggauss(n_nodes)
    x = 0.5 * (b - a) * xi + 0.5 * (b + a)
    w = 0.5 * (b - a) * wi
    return x, w


def composite_gl(breakpoints, n_per_panel):
    """
    Build a composite Gauss-Legendre rule across a sorted list of breakpoints,
    placing n_per_panel interior nodes on each subinterval [a, b].
    """
    xs, ws = [], []
    for a, b in zip(breakpoints[:-1], breakpoints[1:]):
        if b > a:
            x, w = gauss_legendre_interval(a, b, n_per_panel)
            xs.append(x)
            ws.append(w)
    return np.concatenate(xs), np.concatenate(ws)


def log_graded_breaks(a, b, n_panels):
    """
    Generate geometrically (logarithmically) spaced panel breakpoints from
    a > 0 to b > a so that small radii near the z-axis and large radii near
    the outer cutoff are resolved with uniform relative accuracy.
    """
    return list(np.geomspace(a, b, n_panels + 1))


# =============================================================================
# 2. INTEGRAND DEFINITIONS (DIMENSIONLESS g = 1)
# =============================================================================
def integrand_Lz_2d(rho, z, d):
    """
    2D cylindrical integrand for L_z after integrating over phi in [0, 2*pi):
        f_Lz(rho, z) = -(1/2) * rho^3 * d / (r^3 * s^3)
    where r = sqrt(rho^2 + z^2) and s = sqrt(rho^2 + (z - d)^2).
    """
    r3 = (rho**2 + z**2) ** 1.5
    s3 = (rho**2 + (z - d) ** 2) ** 1.5
    return -0.5 * (rho**3) * d / (r3 * s3)


# =============================================================================
# 3. METHOD 1: EXCISED FINITE SPHERICAL DOMAIN V_{delta, R}
# =============================================================================
def integrate_Lz_excised_sphere(d, R, delta, n_rho_panel=12, n_z_panel=18):
    """
    Compute L_z on the excised spherical domain:
        rho in [delta, R],   z in [-sqrt(R^2 - rho^2), +sqrt(R^2 - rho^2)]
    using exact z-boundaries (zero staircase error), logarithmically graded
    radial panels from delta to R, and z-panels adapted to the source locations
    z = 0 and z = d.
    """
    if R <= d + delta:
        raise ValueError("Cutoff radius R must satisfy R > d + delta.")

    # Logarithmically graded radial panels resolve both rho ~ delta and rho ~ R
    n_decades = max(6, int(np.ceil(2.5 * np.log10(R / delta))))
    rho_breaks = log_graded_breaks(delta, R, n_decades)
    rho_nodes, rho_weights = composite_gl(rho_breaks, n_rho_panel)

    total = 0.0
    for rho, w_rho in zip(rho_nodes, rho_weights):
        z_lim = np.sqrt(max(R**2 - rho**2, 0.0))
        if z_lim <= 0.0:
            continue

        # Place z-panel breakpoints around z = 0 and z = d on scale ~ rho
        # so the localized peaks of width ~ rho near the sources are resolved.
        h = min(rho, 0.25 * d)
        candidates = [
            -z_lim, z_lim,
            0.0, d, 0.5 * d,
            -h, h, -4.0 * h, 4.0 * h,
            d - h, d + h, d - 4.0 * h, d + 4.0 * h,
            -2.0 * d, 3.0 * d, -10.0 * d, 10.0 * d,
        ]
        breaks = sorted(set(z for z in candidates if -z_lim <= z <= z_lim))
        z_nodes, z_weights = composite_gl(breaks, n_z_panel)

        vals = integrand_Lz_2d(rho, z_nodes, d)
        total += w_rho * np.dot(z_weights, vals)

    return total


# =============================================================================
# 4. METHOD 2: INFINITE-DOMAIN COMPACTIFICATION (NO CUTOFF R)
# =============================================================================
def integrate_Lz_infinite(d, n_panel=20):
    """
    Compute L_z over the full infinite domain rho in [0, inf), z in (-inf, inf)
    via the smooth trigonometric compactification (fixed scale, independent of d):
        rho = tan(u),   u in [0, pi/2),     drho = sec^2(u) du
        z   = tan(v),   v in (-pi/2, pi/2), dz   = sec^2(v) dv

    Using geometrically graded panels near u = 0 and splitting v at the source
    locations v = 0 (z = 0) and v = arctan(d) (z = d) avoids evaluating the
    integrand at any singular point while providing a genuine test of
    d-independence (d does NOT scale out of the grid).
    """
    u_breaks = [0.0, 1e-5, 1e-4, 1e-3, 1e-2, 0.05, 0.2, 0.6, 1.1, 0.5 * np.pi]
    u_nodes, u_weights = composite_gl(u_breaks, n_panel)
    rho_nodes = np.tan(u_nodes)
    w_rho = u_weights / (np.cos(u_nodes) ** 2)

    v_d = np.arctan(d)
    total = 0.0
    for rho, wr in zip(rho_nodes, w_rho):
        # Adapt v-breakpoints around z = 0 and z = d on scale ~ rho
        h = min(rho, 0.25 * d)
        z_pts = [0.0, d, 0.5 * d, -h, h, -4.0 * h, 4.0 * h,
                 d - h, d + h, d - 4.0 * h, d + 4.0 * h]
        v_breaks = sorted(set([-0.5 * np.pi, 0.5 * np.pi] + [np.arctan(zp) for zp in z_pts]))
        v_nodes, v_weights = composite_gl(v_breaks, n_panel)
        z_nodes = np.tan(v_nodes)
        w_z = v_weights / (np.cos(v_nodes) ** 2)

        vals = integrand_Lz_2d(rho, z_nodes, d)
        total += wr * np.dot(w_z, vals)

    return total


# =============================================================================
# 5. FULL 3D COMPONENT CHECK: L_x, L_y, L_z AND BONUS P_field + ORIGIN SHIFT
# =============================================================================
def verify_3d_components_and_bonus(d=1.0, n_panel=18, n_phi=32, r0_shift=None):
    """
    Perform a full 3D cylindrical quadrature over (rho, phi, z) using the
    infinite-domain compactified (u, v) grid and uniform azimuthal nodes
    phi_k = 2*pi*k/n_phi (periodic trapezoidal rule).

    Verifies numerically:
      1. L_field = (L_x, L_y, L_z) -> L_x = L_y = 0, L_z = -1.
      2. Optional Bonus: total field linear momentum
             P_field = eps0 * int (E x B) d^3r = (0, 0, 0).
      3. Origin-shift invariance:
             L_field(about r0) = eps0 * int (r - r0) x (E x B) d^3r = L_field(about 0).
    """
    if r0_shift is None:
        r0_shift = np.array([0.7, -1.3, 2.1])

    u_breaks = [0.0, 1e-4, 1e-3, 1e-2, 0.05, 0.2, 0.6, 1.1, 0.5 * np.pi]
    u_nodes, u_weights = composite_gl(u_breaks, n_panel)
    rho_nodes = np.tan(u_nodes)
    w_rho = u_weights / (np.cos(u_nodes) ** 2)

    phi = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    w_phi = (2.0 * np.pi / n_phi) * np.ones(n_phi)

    # Accumulate the three (rho, z) integrals needed for P_field and L_field:
    # g_EM = eps0 * (E x B) = -(1/(4*pi)) * (rho * d / (r^3 * s^3)) * phi_hat
    # With d^3r = rho drho dphi dz, phi_hat = (-sin phi, cos phi, 0),
    # and r x phi_hat = (-z cos phi, -z sin phi, rho).
    I_base = 0.0   # int g_phi * rho drho dz
    I_z = 0.0      # int z * g_phi * rho drho dz
    I_rho = 0.0    # int rho * g_phi * rho drho dz

    for rho, wr in zip(rho_nodes, w_rho):
        h = min(rho, 0.25 * d)
        z_pts = [0.0, d, 0.5 * d, -h, h, -4.0 * h, 4.0 * h,
                 d - h, d + h, d - 4.0 * h, d + 4.0 * h]
        v_breaks = sorted(set([-0.5 * np.pi, 0.5 * np.pi] + [np.arctan(zp) for zp in z_pts]))
        v_nodes, v_weights = composite_gl(v_breaks, n_panel)
        z_nodes = np.tan(v_nodes)
        w_z = v_weights / (np.cos(v_nodes) ** 2)

        r3 = (rho**2 + z_nodes**2) ** 1.5
        s3 = (rho**2 + (z_nodes - d) ** 2) ** 1.5
        g_phi_vol = -(1.0 / (4.0 * np.pi)) * (rho**2) * d / (r3 * s3)

        I_base += wr * np.dot(w_z, g_phi_vol)
        I_z += wr * np.dot(w_z, z_nodes * g_phi_vol)
        I_rho += wr * np.dot(w_z, rho * g_phi_vol)

    # Explicit azimuthal integration via periodic trapezoidal quadrature
    int_cos = float(np.dot(w_phi, np.cos(phi)))
    int_sin = float(np.dot(w_phi, np.sin(phi)))
    int_one = float(np.sum(w_phi))

    P_vec = np.array([-int_sin * I_base, +int_cos * I_base, 0.0])
    L_vec = np.array([-int_cos * I_z, -int_sin * I_z, +int_one * I_rho])
    L_shifted = L_vec - np.cross(r0_shift, P_vec)

    return L_vec, P_vec, L_shifted


# =============================================================================
# 6. VISUALIZATION FUNCTIONS
# =============================================================================
def plot_d_independence_and_density(d_vals, Lz_vals, filename):
    """
    Two-panel figure:
      Left  : L_z vs separation d showing complete independence of d (L_z = -1).
      Right : Spatial density |rho * L_z(rho, z)| for d = 1 showing where field
              angular momentum is concentrated in the (rho, z) plane.
    """
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6))

    # Panel 1: d-independence
    ax1.axhline(-1.0, color="black", linestyle="--", linewidth=1.3, label=r"Analytic ($L_z / g = -1$)")
    ax1.plot(d_vals, Lz_vals, "o", color="#D62728", markersize=7.5, label="Numerical 2D integral")
    ax1.set_xscale("log")
    ax1.set_ylim(-1.005, -0.995)
    ax1.set_xlabel(r"Charge-monopole separation $d$")
    ax1.set_ylabel(r"Normalized $L_z / g$")
    ax1.set_title(r"Independence of $L_{\mathrm{field}}$ on Separation $d$")
    ax1.grid(True, which="both", alpha=0.3)
    ax1.legend(fontsize=8.5)

    # Panel 2: Log-magnitude heatmap of the integrand |f_Lz(rho, z)| for d = 1
    d_ref = 1.0
    rho_g = np.linspace(0.01, 2.5, 250)
    z_g = np.linspace(-1.2, 2.2, 300)
    RHO, Z = np.meshgrid(rho_g, z_g)
    density = np.abs(integrand_Lz_2d(RHO, Z, d_ref))

    im = ax2.pcolormesh(RHO, Z, np.log10(np.maximum(density, 1e-6)),
                        shading="auto", cmap="inferno")
    ax2.scatter([0.0, 0.0], [0.0, d_ref], color="cyan", edgecolor="black",
                s=65, zorder=5, label=r"Sources: $q_m$ at $z=0$, $q$ at $z=d$")
    cbar = fig.colorbar(im, ax=ax2)
    cbar.set_label(r"$\log_{10}|\rho\,\mathcal{L}_z(\rho,z)/g|$")
    ax2.set_xlabel(r"Cylindrical radius $\rho / d$")
    ax2.set_ylabel(r"Axial coordinate $z / d$")
    ax2.set_title(r"Field Angular Momentum Integrand ($d = 1$)")
    ax2.legend(loc="upper right", fontsize=8)

    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close(fig)


def plot_convergence_studies(grid_ns, grid_errs, R_vals, R_errs, delta_vals, delta_errs, filename):
    """
    Three-panel convergence study:
      1. Grid resolution convergence (infinite-domain Gauss-Legendre).
      2. Outer spherical cutoff R convergence vs exact Part 1 asymptote (2/3)*(d/R).
      3. Singularity core excision delta convergence vs O((delta/d)^2).
    """
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.3))
    floor = 1e-16

    # Panel 1: Grid resolution
    axes[0].semilogy(grid_ns, np.maximum(grid_errs, floor), "o-", color="#1F77B4", linewidth=1.8)
    axes[0].set_xlabel(r"Gauss-Legendre nodes per panel $N$")
    axes[0].set_ylabel(r"$|L_z^{\mathrm{num}} - (-1)|$")
    axes[0].set_title("Grid Resolution Convergence")
    axes[0].grid(True, which="both", alpha=0.3)

    # Panel 2: Outer spherical cutoff R (d = 1)
    axes[1].loglog(R_vals, np.maximum(R_errs, floor), "s-", color="#D62728",
                   linewidth=1.8, label=r"Numerical $|L_z(R) + 1|$")
    axes[1].loglog(R_vals, (2.0 / 3.0) / R_vals, "k--", linewidth=1.3,
                   label=r"Part 1 exact $\frac{2}{3}\frac{d}{R}$")
    axes[1].set_xlabel(r"Outer spherical cutoff $R / d$")
    axes[1].set_ylabel(r"Truncation error $|L_z(R) - (-1)|$")
    axes[1].set_title(r"Outer Cutoff Convergence ($R \to \infty$)")
    axes[1].grid(True, which="both", alpha=0.3)
    axes[1].legend(fontsize=8)

    # Panel 3: Core excision radius delta (d = 1, fixed R)
    axes[2].loglog(delta_vals, np.maximum(delta_errs, floor), "^-", color="#2CA02C",
                   linewidth=1.8, label=r"Numerical $|L_z(\delta) - L_z(10^{-7})|$")
    ref_scale = delta_errs[2] / (delta_vals[2] ** 2)
    axes[2].loglog(delta_vals, ref_scale * (delta_vals**2), "k:",
                   linewidth=1.3, label=r"Reference slope $\propto (\delta/d)^2$")
    axes[2].invert_xaxis()  # Smaller delta to the right
    axes[2].set_xlabel(r"Axial excision radius $\delta / d$")
    axes[2].set_ylabel("Core excision error")
    axes[2].set_title(r"Singularity Excision ($\delta \to 0$)")
    axes[2].grid(True, which="both", alpha=0.3)
    axes[2].legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close(fig)


# =============================================================================
# 7. MAIN EXECUTION AND VALIDATION REPORT
# =============================================================================
def main():
    print("=" * 74)
    print("SIMULATION B: STATIC FIELD ANGULAR MOMENTUM INTEGRAL (VALIDATION REPORT)")
    print("=" * 74)

    # 7.1 Full 3D check: L_x = L_y = 0, L_z = -1, plus Bonus P_field = 0 & origin shift
    r0_test = np.array([0.7, -1.3, 2.1])
    L_vec, P_vec, L_shifted = verify_3d_components_and_bonus(d=1.0, n_panel=20, n_phi=32, r0_shift=r0_test)

    print("\n--- 3D Cylindrical Verification & Optional Bonus (d = 1.0, g = 1) ---")
    print(f"L_field (origin)       = ({L_vec[0]:+.3e}, {L_vec[1]:+.3e}, {L_vec[2]:+.13f})")
    print(f"Error |L_z - (-1)|     = {abs(L_vec[2] + 1.0):.3e}")
    print(f"P_field (Bonus)        = ({P_vec[0]:+.3e}, {P_vec[1]:+.3e}, {P_vec[2]:+.3e})")
    print(f"L_field (shifted r0)   = ({L_shifted[0]:+.3e}, {L_shifted[1]:+.3e}, {L_shifted[2]:+.13f})")
    print(f"Origin-shift diff      = {np.linalg.norm(L_shifted - L_vec):.3e}")

    # 7.2 Independence of separation d (using fixed physical tan-mapping)
    d_vals = np.array([0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0])
    Lz_vals = np.array([integrate_Lz_infinite(d, n_panel=20) for d in d_vals])

    print("\n--- Independence of Charge-Monopole Separation d ---")
    print(f"{'d':>8s} | {'L_z / g (num)':>18s} | {'|L_z/g - (-1)|':>14s}")
    print("-" * 48)
    for d, val in zip(d_vals, Lz_vals):
        print(f"{d:8.2f} | {val:18.13f} | {abs(val + 1.0):14.3e}")

    # 7.3 Convergence Study 1: Grid resolution (infinite-domain mapping, d = 1)
    grid_ns = np.array([4, 6, 8, 10, 12, 16, 20, 24])
    grid_errs = np.array([abs(integrate_Lz_infinite(1.0, n_panel=int(n)) + 1.0) for n in grid_ns])

    print("\n--- Convergence Study 1: Grid Resolution (d = 1.0, infinite mapping) ---")
    for n, err in zip(grid_ns, grid_errs):
        print(f"  N_panel = {n:2d} -> |L_z - (-1)| = {err:.3e}")

    # 7.4 Convergence Study 2: Outer spherical cutoff R (d = 1, tiny delta = 1e-6)
    R_vals = np.array([5.0, 10.0, 25.0, 50.0, 100.0, 250.0, 500.0])
    R_vals_num = np.array([integrate_Lz_excised_sphere(1.0, R=R, delta=1e-6, n_rho_panel=12, n_z_panel=16)
                           for R in R_vals])
    R_errs = np.abs(R_vals_num + 1.0)

    print("\n--- Convergence Study 2: Outer Spherical Cutoff R (d = 1.0, delta = 1e-6) ---")
    print(f"{'R':>8s} | {'L_z(R)':>15s} | {'|L_z(R) + 1|':>13s} | {'(2/3)*(d/R)':>13s} | {'Ratio':>9s}")
    print("-" * 70)
    for R, val, err in zip(R_vals, R_vals_num, R_errs):
        asymp = (2.0 / 3.0) / R
        print(f"{R:8.1f} | {val:15.10f} | {err:13.3e} | {asymp:13.3e} | {err / asymp:9.6f}")

    # 7.5 Convergence Study 3: Core excision radius delta (d = 1, fixed R = 500)
    R_fixed = 500.0
    ref_small_delta = integrate_Lz_excised_sphere(1.0, R=R_fixed, delta=1e-7, n_rho_panel=14, n_z_panel=18)
    delta_vals = np.array([1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4])
    delta_errs = np.array([
        abs(integrate_Lz_excised_sphere(1.0, R=R_fixed, delta=dl, n_rho_panel=14, n_z_panel=18) - ref_small_delta)
        for dl in delta_vals
    ])

    print("\n--- Convergence Study 3: Core Excision Radius delta (d = 1.0, fixed R = 500) ---")
    for dl, err in zip(delta_vals, delta_errs):
        print(f"  delta = {dl:8.1e} -> |L_z(delta) - L_z(1e-7)| = {err:.3e}")

    # 7.6 Generate and save figures
    plot_d_independence_and_density(d_vals, Lz_vals, os.path.join(FIG_DIR, "sim_b_d_independence.png"))
    plot_convergence_studies(grid_ns, grid_errs, R_vals, R_errs, delta_vals, delta_errs,
                             os.path.join(FIG_DIR, "sim_b_convergence.png"))

    print(f"\nFigures saved in ./{FIG_DIR}/:")
    print("  - sim_b_d_independence.png")
    print("  - sim_b_convergence.png")


if __name__ == "__main__":
    main()
