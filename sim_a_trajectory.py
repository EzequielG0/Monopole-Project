"""
sim_a_trajectory.py
-------------------
Part 2 — Simulation A: Numerical referee for a point charge moving in the
magnetic field of a fixed magnetic monopole.

Course: Electromagnetic Theory (FIS 4601E), USFQ
Author: Martin Ezequiel Guerrero (ID: 00335767 -> N = 67)

Dimensionless units:
    m = 1, r0 = 1, v0 = 1
    kappa  = (mu0 * q * q_m) / (4 * pi * m * r0 * v0) = 0.5 + N / 100 = 1.17
    theta0 = 30 deg + (N / 2) deg = 63.5 deg

Equation of motion (dimensionless):
    dr/dt = v
    dv/dt = kappa * (v x r) / |r|^3

Outputs (saved in ./figures/):
    - sim_a_3d_cone.png      : 3D trajectory on the predicted Poincare cone
    - sim_a_conservation.png : Conservation of |v|, J, |L|, r(t) vs precession of L(t)
    - sim_a_convergence.png  : Integrator tolerance study (RK45 vs DOP853)
"""

import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

# =============================================================================
# 1. PHYSICAL PARAMETERS (STUDENT ID: 00335767 -> N = 67)
# =============================================================================
STUDENT_N = 67
KAPPA = 0.5 + STUDENT_N / 100.0            # Dimensionless coupling: 1.17
THETA0_DEG = 30.0 + STUDENT_N / 2.0        # Initial angle between v0 and r0_hat: 63.5 deg
THETA0_RAD = np.deg2rad(THETA0_DEG)

# Initial conditions in dimensionless units (m = r0 = v0 = 1):
# Place r0 along +x and v0 in the xy-plane making angle theta0 with +x.
R0_VEC = np.array([1.0, 0.0, 0.0])
V0_VEC = np.array([np.cos(THETA0_RAD), np.sin(THETA0_RAD), 0.0])

# Output directory for figures
FIG_DIR = "figures"
os.makedirs(FIG_DIR, exist_ok=True)


# =============================================================================
# 2. ANALYTIC PREDICTIONS FROM PART 1
# =============================================================================
def analytic_invariants(r0, v0, kappa):
    """
    Compute the exact conserved quantities and Poincare cone parameters
    derived in Part 1 of the report:
        L0      = r0 x v0
        J0      = L0 - kappa * r0_hat
        n_hat   = -sign(kappa) * J0 / |J0|   (unit cone axis)
        theta_c = arccos(|kappa| / |J0|)     (cone half-angle)
    """
    r0_hat = r0 / np.linalg.norm(r0)
    L0 = np.cross(r0, v0)
    J0 = L0 - kappa * r0_hat
    J_mag = np.linalg.norm(J0)
    L_mag = np.linalg.norm(L0)

    if abs(kappa) > 0:
        n_hat = -np.sign(kappa) * J0 / J_mag
        theta_c = np.arccos(abs(kappa) / J_mag)
    else:
        # Limiting case kappa = 0: free particle in a plane (theta_c = pi/2)
        n_hat = L0 / L_mag if L_mag > 0 else np.array([0.0, 0.0, 1.0])
        theta_c = np.pi / 2.0

    return {
        "L0": L0,
        "J0": J0,
        "L_mag": L_mag,
        "J_mag": J_mag,
        "n_hat": n_hat,
        "theta_c": theta_c,
    }


def exact_radius(t, r0, v0):
    """
    Exact radial law from Part 1, Eq. (15):
        r(t)^2 = r0^2 + 2*(r0 . v0)*t + v0^2 * t^2
    Independent of kappa because the magnetic force has no radial component.
    """
    r0_sq = np.dot(r0, r0)
    v0_sq = np.dot(v0, v0)
    r0_dot_v0 = np.dot(r0, v0)
    return np.sqrt(r0_sq + 2.0 * r0_dot_v0 * t + v0_sq * t**2)


# =============================================================================
# 3. ODE SYSTEM AND INTEGRATOR WRAPPER
# =============================================================================
def lorentz_monopole_ode(t, y, kappa):
    """
    Right-hand side of the dimensionless equation of motion:
        dr/dt = v
        dv/dt = kappa * (v x r) / |r|^3
    State vector y = [x, y, z, vx, vy, vz].
    """
    r = y[:3]
    v = y[3:]
    r_norm = np.linalg.norm(r)
    a = kappa * np.cross(v, r) / (r_norm**3)
    return np.concatenate((v, a))


def integrate_trajectory(r0, v0, kappa, t_span=(0.0, 15.0), n_eval=3000,
                         method="DOP853", rtol=1e-10, atol=1e-12):
    """
    Integrate the charge trajectory using scipy.integrate.solve_ivp and
    compute diagnostic observables along the solution.
    """
    y0 = np.concatenate((r0, v0))
    t_eval = np.linspace(t_span[0], t_span[1], n_eval)

    sol = solve_ivp(
        fun=lambda t, y: lorentz_monopole_ode(t, y, kappa),
        t_span=t_span,
        y0=y0,
        method=method,
        t_eval=t_eval,
        rtol=rtol,
        atol=atol,
    )
    if not sol.success:
        raise RuntimeError(f"Integration failed: {sol.message}")

    # Extract position and velocity arrays of shape (N, 3)
    t = sol.t
    r = sol.y[:3].T
    v = sol.y[3:].T

    # Compute norms and angular momenta at every time step
    r_mag = np.linalg.norm(r, axis=1)
    v_mag = np.linalg.norm(v, axis=1)
    r_hat = r / r_mag[:, None]

    L = np.cross(r, v)
    L_mag = np.linalg.norm(L, axis=1)
    J = L - kappa * r_hat

    inv = analytic_invariants(r0, v0, kappa)

    # Error diagnostics relative to exact analytic values
    err_v = np.abs(v_mag - np.linalg.norm(v0))
    err_J = np.linalg.norm(J - inv["J0"], axis=1)
    err_L_vec = np.linalg.norm(L - inv["L0"], axis=1)      # Should NOT be zero
    err_L_mag = np.abs(L_mag - inv["L_mag"])               # Should be zero
    err_r = np.abs(r_mag - exact_radius(t, r0, v0))

    # Cone angle error: |arccos(n_hat . r_hat) - theta_c|
    cos_angle = np.clip(r_hat @ inv["n_hat"], -1.0, 1.0)
    err_cone = np.abs(np.arccos(cos_angle) - inv["theta_c"])

    return {
        "t": t,
        "r": r,
        "v": v,
        "r_mag": r_mag,
        "v_mag": v_mag,
        "L": L,
        "L_mag": L_mag,
        "J": J,
        "inv": inv,
        "err_v": err_v,
        "err_J": err_J,
        "err_L_vec": err_L_vec,
        "err_L_mag": err_L_mag,
        "err_r": err_r,
        "err_cone": err_cone,
        "nfev": sol.nfev,
    }


# =============================================================================
# 4. VISUALIZATION FUNCTIONS
# =============================================================================
def build_cone_mesh(n_hat, theta_c, r_max, n_rad=40, n_phi=80):
    """
    Construct a 3D surface mesh (X, Y, Z) for a circular cone with apex at
    the origin, symmetry axis n_hat, half-angle theta_c, and slant radius r_max.
    """
    ref = np.array([0.0, 0.0, 1.0]) if abs(n_hat[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(n_hat, ref)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n_hat, e1)

    s_vals = np.linspace(0.0, r_max, n_rad)
    phi_vals = np.linspace(0.0, 2.0 * np.pi, n_phi)
    S, PHI = np.meshgrid(s_vals, phi_vals)

    # Parametric cone surface: r(s, phi) = s * [cos(theta_c) n_hat + sin(theta_c)(cos phi e1 + sin phi e2)]
    X = S * (np.cos(theta_c) * n_hat[0] + np.sin(theta_c) * (np.cos(PHI) * e1[0] + np.sin(PHI) * e2[0]))
    Y = S * (np.cos(theta_c) * n_hat[1] + np.sin(theta_c) * (np.cos(PHI) * e1[1] + np.sin(PHI) * e2[1]))
    Z = S * (np.cos(theta_c) * n_hat[2] + np.sin(theta_c) * (np.cos(PHI) * e1[2] + np.sin(PHI) * e2[2]))
    return X, Y, Z


def plot_3d_trajectory(res_fwd, res_bwd, filename):
    """
    Two-panel 3D figure:
      Left  : Full forward trajectory (t in [0, 15]) on the Poincare cone.
      Right : Close-up near the cone apex (t in [-3, 3.5]) highlighting the
              geodesic wrapping around the monopole and closest approach r_min.
    """
    inv = res_fwd["inv"]
    r_fwd = res_fwd["r"]
    r_bwd = res_bwd["r"]

    fig = plt.figure(figsize=(12.2, 5.6))

    # --- Panel 1: Full trajectory ---
    ax1 = fig.add_subplot(121, projection="3d")
    r_max_full = np.max(res_fwd["r_mag"]) * 1.03
    X1, Y1, Z1 = build_cone_mesh(inv["n_hat"], inv["theta_c"], r_max_full)

    ax1.plot_surface(X1, Y1, Z1, color="#4C72B0", alpha=0.18, edgecolor="none")
    ax1.plot_wireframe(X1, Y1, Z1, color="#4C72B0", alpha=0.14, rstride=8, cstride=8, linewidth=0.5)
    axis_end1 = r_max_full * np.cos(inv["theta_c"]) * inv["n_hat"]
    ax1.plot([0, axis_end1[0]], [0, axis_end1[1]], [0, axis_end1[2]],
             color="black", linestyle="--", linewidth=1.2, label=r"Cone axis $\hat{n} = -\hat{J}$")
    ax1.plot(r_bwd[:, 0], r_bwd[:, 1], r_bwd[:, 2],
             color="#666666", linestyle=":", linewidth=1.5, label=r"Past extension ($t < 0$)")
    ax1.plot(r_fwd[:, 0], r_fwd[:, 1], r_fwd[:, 2],
             color="#D62728", linewidth=2.2, label=r"Forward ($t \in [0, 15]$)")
    ax1.scatter([0], [0], [0], color="black", s=50, label="Monopole")
    ax1.scatter([r_fwd[0, 0]], [r_fwd[0, 1]], [r_fwd[0, 2]], color="#2CA02C", s=45, label=r"$\mathbf{r}_0$")
    ax1.set_xlabel("$x/r_0$")
    ax1.set_ylabel("$y/r_0$")
    ax1.set_zlabel("$z/r_0$")
    ax1.set_title("Full Trajectory on Poincaré Cone")
    ax1.legend(loc="upper left", fontsize=7.8)
    ax1.view_init(elev=22, azim=38)

    # --- Panel 2: Zoomed apex view ---
    ax2 = fig.add_subplot(122, projection="3d")
    mask_zoom = res_fwd["t"] <= 3.5
    r_zoom = r_fwd[mask_zoom]
    r_max_zoom = max(np.max(np.linalg.norm(r_zoom, axis=1)),
                     np.max(np.linalg.norm(r_bwd, axis=1))) * 1.05
    X2, Y2, Z2 = build_cone_mesh(inv["n_hat"], inv["theta_c"], r_max_zoom)

    ax2.plot_surface(X2, Y2, Z2, color="#4C72B0", alpha=0.20, edgecolor="none")
    ax2.plot_wireframe(X2, Y2, Z2, color="#4C72B0", alpha=0.18, rstride=8, cstride=8, linewidth=0.5)
    axis_end2 = r_max_zoom * np.cos(inv["theta_c"]) * inv["n_hat"]
    ax2.plot([0, axis_end2[0]], [0, axis_end2[1]], [0, axis_end2[2]],
             color="black", linestyle="--", linewidth=1.2)
    ax2.plot(r_bwd[:, 0], r_bwd[:, 1], r_bwd[:, 2],
             color="#666666", linestyle=":", linewidth=1.8, label=r"Past ($t \in [-3, 0]$)")
    ax2.plot(r_zoom[:, 0], r_zoom[:, 1], r_zoom[:, 2],
             color="#D62728", linewidth=2.4, label=r"Forward ($t \in [0, 3.5]$)")

    # Mark global closest approach (occurs at t* = -cos(theta0) < 0)
    idx_min = np.argmin(res_bwd["r_mag"])
    r_ca = r_bwd[idx_min]
    ax2.scatter([0], [0], [0], color="black", s=60)
    ax2.scatter([r_fwd[0, 0]], [r_fwd[0, 1]], [r_fwd[0, 2]], color="#2CA02C", s=55, label=r"$\mathbf{r}_0$ ($t=0$)")
    ax2.scatter([r_ca[0]], [r_ca[1]], [r_ca[2]], color="#FF7F0E", s=55, marker="D",
                label=rf"Closest approach ($t_* = {-np.cos(THETA0_RAD):.2f}$)")
    ax2.set_xlabel("$x/r_0$")
    ax2.set_ylabel("$y/r_0$")
    ax2.set_zlabel("$z/r_0$")
    ax2.set_title("Close-Up Near Cone Apex (Geodesic Wrapping)")
    ax2.legend(loc="upper left", fontsize=7.8)
    ax2.view_init(elev=26, azim=125)

    fig.suptitle(
        rf"Charge-Monopole Motion ($\kappa = {KAPPA:.2f}$, $\theta_0 = {THETA0_DEG:.1f}^\circ$, "
        rf"$\theta_c = {np.rad2deg(inv['theta_c']):.2f}^\circ$)",
        fontsize=12,
    )
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close(fig)


def plot_conservation_diagnostics(res, filename):
    """
    Two-panel figure:
      Top    : Non-conservation of vector L(t) (components precess) while |L(t)| stays constant.
      Bottom : Conservation errors of |v|, J, |L|, r(t), and cone angle on a log scale.
    """
    t = res["t"]
    L = res["L"]
    floor = 1e-16

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.2, 6.8), sharex=True)

    # Panel 1: Components of mechanical angular momentum L(t) and its magnitude |L|
    ax1.plot(t, L[:, 0], label=r"$L_x(t)$", linewidth=1.6)
    ax1.plot(t, L[:, 1], label=r"$L_y(t)$", linewidth=1.6)
    ax1.plot(t, L[:, 2], label=r"$L_z(t)$", linewidth=1.6)
    ax1.plot(t, res["L_mag"], "k--", linewidth=1.4, label=r"$|\mathbf{L}(t)| = \sin\theta_0$ (const.)")
    ax1.set_ylabel(r"Mechanical $\mathbf{L}$ (dim. units)")
    ax1.set_title(r"Precession of $\mathbf{L}(t)$ vs. Conservation of $|\mathbf{v}|$, $\mathbf{J}$, $|\mathbf{L}|$, and $r(t)$")
    ax1.grid(True, alpha=0.3)
    ax1.legend(ncol=2, fontsize=8.5)

    # Panel 2: Log-scale errors of all conserved quantities and analytic radial law
    ax2.semilogy(t, np.maximum(res["err_v"], floor), label=r"$||\mathbf{v}(t)| - v_0|$")
    ax2.semilogy(t, np.maximum(res["err_J"], floor), label=r"$|\mathbf{J}(t) - \mathbf{J}_0|$")
    ax2.semilogy(t, np.maximum(res["err_L_mag"], floor), label=r"$||\mathbf{L}(t)| - |\mathbf{L}_0||$")
    ax2.semilogy(t, np.maximum(res["err_r"], floor), linestyle="--", label=r"$|r(t) - r_{\mathrm{exact}}(t)|$")
    ax2.semilogy(t, np.maximum(res["err_cone"], floor), linestyle=":", label=r"$|\theta_c(t) - \theta_{c,\mathrm{exact}}|$")
    ax2.set_xlabel(r"Dimensionless time $t$")
    ax2.set_ylabel("Absolute error")
    ax2.grid(True, which="both", alpha=0.3)
    ax2.legend(ncol=2, fontsize=8.5)

    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close(fig)


def plot_tolerance_study(rtols, errors_rk45, errors_dop853, filename):
    """
    Log-log plot showing how maximum conservation errors in |v| and J scale
    with the integrator relative tolerance rtol for RK45 and DOP853.
    """
    fig, ax = plt.subplots(figsize=(7.5, 5.2))

    ax.loglog(rtols, errors_rk45["J"], "o-", color="#1F77B4", label=r"RK45: $\max|\Delta \mathbf{J}|$")
    ax.loglog(rtols, errors_rk45["v"], "s--", color="#1F77B4", alpha=0.75, label=r"RK45: $\max|\Delta |\mathbf{v}||$")
    ax.loglog(rtols, errors_dop853["J"], "^-", color="#D62728", label=r"DOP853: $\max|\Delta \mathbf{J}|$")
    ax.loglog(rtols, errors_dop853["v"], "v--", color="#D62728", alpha=0.75, label=r"DOP853: $\max|\Delta |\mathbf{v}||$")
    ax.loglog(rtols, rtols, "k:", linewidth=1.2, label=r"Reference slope $\propto \mathrm{rtol}$")

    ax.invert_xaxis()  # Tighter tolerances to the right
    ax.set_xlabel(r"Relative tolerance $\mathrm{rtol}$ (with $\mathrm{atol} = 10^{-2}\,\mathrm{rtol}$)")
    ax.set_ylabel(r"Maximum conservation error on $t \in [0, 15]$")
    ax.set_title("Integrator Tolerance Convergence Study (Simulation A)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8.5)

    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close(fig)


# =============================================================================
# 5. MAIN EXECUTION AND VALIDATION REPORT
# =============================================================================
def main():
    print("=" * 72)
    print("SIMULATION A: CHARGE IN A FIXED MONOPOLE FIELD (VALIDATION REPORT)")
    print("=" * 72)
    print(f"Student ID suffix N = {STUDENT_N}")
    print(f"kappa               = {KAPPA:.4f}")
    print(f"theta_0             = {THETA0_DEG:.2f} deg ({THETA0_RAD:.6f} rad)")

    # 5.1 High-precision forward trajectory (t in [0, 15]) and short past extension (t in [-3, 0])
    res_fwd = integrate_trajectory(R0_VEC, V0_VEC, KAPPA, t_span=(0.0, 15.0),
                                   n_eval=3000, method="DOP853", rtol=1e-12, atol=1e-14)
    res_bwd = integrate_trajectory(R0_VEC, V0_VEC, KAPPA, t_span=(0.0, -3.0),
                                   n_eval=600, method="DOP853", rtol=1e-12, atol=1e-14)
    inv = res_fwd["inv"]

    print("\n--- Analytic Predictions (Part 1) ---")
    print(f"|L| exact           = {inv['L_mag']:.10f}")
    print(f"|J| exact           = {inv['J_mag']:.10f}")
    print(f"Cone axis n_hat     = {inv['n_hat']}")
    print(f"Cone half-angle     = {np.rad2deg(inv['theta_c']):.6f} deg")
    print(f"Closest approach t* = {-np.cos(THETA0_RAD):.6f} (< 0 => r(t) increases for t >= 0)")
    print(f"r_min (global)      = {np.sin(THETA0_RAD):.6f},  r_min (t >= 0) = 1.000000")

    print("\n--- Conservation & Analytic Checks on t in [0, 15] (DOP853, rtol=1e-12) ---")
    print(f"max ||v(t)| - v0|          = {np.max(res_fwd['err_v']):.3e}")
    print(f"max |J(t) - J0|            = {np.max(res_fwd['err_J']):.3e}")
    print(f"max ||L(t)| - |L0||        = {np.max(res_fwd['err_L_mag']):.3e}  (magnitude IS constant)")
    print(f"max |L(t) - L0|            = {np.max(res_fwd['err_L_vec']):.6f}  (vector is NOT conserved)")
    print(f"max |r(t) - r_exact(t)|    = {np.max(res_fwd['err_r']):.3e}")
    print(f"max |theta_c(t) - theta_c| = {np.max(res_fwd['err_cone']):.3e} rad")

    # 5.2 Limiting cases validation
    print("\n--- Limiting Cases Validation ---")
    res_free = integrate_trajectory(R0_VEC, V0_VEC, kappa=0.0, t_span=(0.0, 10.0),
                                    method="DOP853", rtol=1e-12, atol=1e-14)
    r_free_exact = R0_VEC + res_free["t"][:, None] * V0_VEC
    print(f"Limit kappa = 0 (free particle): max |r - (r0 + v0*t)| = "
          f"{np.max(np.linalg.norm(res_free['r'] - r_free_exact, axis=1)):.3e}, "
          f"max |L - L0| = {np.max(res_free['err_L_vec']):.3e}")

    res_rad = integrate_trajectory(R0_VEC, np.array([1.0, 0.0, 0.0]), kappa=KAPPA,
                                   t_span=(0.0, 10.0), method="DOP853", rtol=1e-12, atol=1e-14)
    r_rad_exact = R0_VEC + res_rad["t"][:, None] * np.array([1.0, 0.0, 0.0])
    print(f"Limit theta_0 = 0 (radial ray) : max |r - (1+t)x_hat|  = "
          f"{np.max(np.linalg.norm(res_rad['r'] - r_rad_exact, axis=1)):.3e}, "
          f"max |L| = {np.max(res_rad['L_mag']):.3e}")

    th_in = np.deg2rad(120.0)
    v0_in = np.array([np.cos(th_in), np.sin(th_in), 0.0])
    res_in = integrate_trajectory(R0_VEC, v0_in, kappa=KAPPA, t_span=(0.0, 5.0),
                                  n_eval=5001, method="DOP853", rtol=1e-12, atol=1e-14)
    idx_min = np.argmin(res_in["r_mag"])
    print(f"Limit theta_0 = 120 deg (in)   : num r_min = {res_in['r_mag'][idx_min]:.8f} "
          f"(exact {np.sin(th_in):.8f}) at t = {res_in['t'][idx_min]:.4f} (exact 0.5000)")

    # 5.3 Tolerance convergence study
    rtols = np.array([1e-4, 1e-6, 1e-8, 1e-10, 1e-12])
    errors_rk45 = {"v": [], "J": [], "nfev": []}
    errors_dop853 = {"v": [], "J": [], "nfev": []}

    print("\n--- Tolerance Convergence Study (t in [0, 15]) ---")
    print(f"{'rtol':>10s} | {'RK45 max|dJ|':>13s} {'RK45 max|dv|':>13s} {'nfev':>6s} | "
          f"{'DOP853 max|dJ|':>14s} {'DOP853 max|dv|':>14s} {'nfev':>6s}")
    print("-" * 88)
    for rtol in rtols:
        atol = 1e-2 * rtol
        r_rk = integrate_trajectory(R0_VEC, V0_VEC, KAPPA, method="RK45", rtol=rtol, atol=atol)
        r_dp = integrate_trajectory(R0_VEC, V0_VEC, KAPPA, method="DOP853", rtol=rtol, atol=atol)

        errors_rk45["J"].append(np.max(r_rk["err_J"]))
        errors_rk45["v"].append(np.max(r_rk["err_v"]))
        errors_rk45["nfev"].append(r_rk["nfev"])

        errors_dop853["J"].append(np.max(r_dp["err_J"]))
        errors_dop853["v"].append(np.max(r_dp["err_v"]))
        errors_dop853["nfev"].append(r_dp["nfev"])

        print(f"{rtol:10.1e} | {errors_rk45['J'][-1]:13.3e} {errors_rk45['v'][-1]:13.3e} {r_rk['nfev']:6d} | "
              f"{errors_dop853['J'][-1]:14.3e} {errors_dop853['v'][-1]:14.3e} {r_dp['nfev']:6d}")

    # 5.4 Generate and save all figures
    plot_3d_trajectory(res_fwd, res_bwd, os.path.join(FIG_DIR, "sim_a_3d_cone.png"))
    plot_conservation_diagnostics(res_fwd, os.path.join(FIG_DIR, "sim_a_conservation.png"))
    plot_tolerance_study(rtols, errors_rk45, errors_dop853, os.path.join(FIG_DIR, "sim_a_convergence.png"))

    print(f"\nFigures saved in ./{FIG_DIR}/:")
    print("  - sim_a_3d_cone.png")
    print("  - sim_a_conservation.png")
    print("  - sim_a_convergence.png")


if __name__ == "__main__":
    main()
