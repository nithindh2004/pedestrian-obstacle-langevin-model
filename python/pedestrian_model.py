"""
Data-free Langevin model of a pedestrian crossing a platform diagonally around a bench.
Python / NumPy port of the MATLAB implementation in ../src (same equations, parameters and
numerical schemes).

  slow (tactical) path : explicit Euler on  dx_s/dt = v0 * n(x_s),
                         n ~ F_att + F_rep + F_bias  (artificial-potential-field planning rule)
  fast (operational)   : Euler-Maruyama on the moving-frame Langevin equations
                         du_par  = -2 alpha (u_par - |u_s|) dt + sigma dW
                         du_perp = (-2 nu u_perp - 2 beta eta) dt + sigma dW

Usage (from this folder):
  python pedestrian_model.py              # Figures 1-3 + validation statistics
  python pedestrian_model.py --figures    # figures only
  python pedestrian_model.py --validate   # validation statistics only
  python pedestrian_model.py --seed 7     # different random realisations
Figures are written to ./figures_python/.
"""
import argparse
import os
from dataclasses import dataclass

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "figures_python")

BLUE, ORANGE = (0.2, 0.4, 0.8), (0.8, 0.4, 0.2)
BENCH_FACE = (0.85, 0.6, 0.5)


@dataclass
class Params:
    v0: float = 1.3            # preferred walking speed [m/s]
    sigma: float = 0.9         # noise intensity [m s^-3/2]
    alpha: float = 2.0         # longitudinal-velocity stiffness
    beta: float = 1.9          # transverse-position stiffness
    nu: float = 1.0            # transverse-velocity stiffness
    dt: float = 0.02           # time step [s]
    n_real: int = 20           # realisations shown in Figure 3
    origin: tuple = (1.0, 1.0)
    destination: tuple = (18.0, 9.0)
    bench_center: tuple = (9.5, 5.0)
    bench_halfsize: tuple = (1.2, 0.4)
    lam: float = 1.0           # repulsion range [m]
    k_rep: float = 3.0         # repulsion strength
    bias_strength: float = 1.5 # route-bias strength b
    bias_range: float = 2.5    # route-bias range lambda_b [m]
    goal_tol: float = 0.15     # stop the planner within this distance of the destination [m]
    max_steps: int = 5000


def bench_repulsion(p, P):
    """Distance from point p to the rectangular bench and the outward unit vector."""
    c, h = np.asarray(P.bench_center), np.asarray(P.bench_halfsize)
    closest = np.clip(p, c - h, c + h)
    vec = p - closest
    d = np.linalg.norm(vec)
    if d > 1e-9:
        return vec / d, d
    r = p - c                                   # inside the bench: push away from the centre
    return r / (np.linalg.norm(r) + 1e-9), d


def build_slow_path(P, side):
    """Tactical path x_s for route label side = +1 / -1, its velocity u_s and the moving frame (T, N)."""
    dest, c = np.asarray(P.destination), np.asarray(P.bench_center)
    xs = [np.asarray(P.origin, dtype=float)]
    while np.linalg.norm(xs[-1] - dest) > P.goal_tol and len(xs) < P.max_steps:
        x = xs[-1]
        rhat, d = bench_repulsion(x, P)
        att = (dest - x) / np.linalg.norm(dest - x)
        rep = P.k_rep * np.exp(-d / P.lam) * rhat
        perp = np.array([-att[1], att[0]])
        bias = side * P.bias_strength * np.exp(-np.linalg.norm(x - c) / P.bias_range) * perp
        direction = att + rep + bias
        xs.append(x + P.v0 * direction / np.linalg.norm(direction) * P.dt)
    xs = np.array(xs)

    us = np.empty_like(xs)                      # central differences, one-sided at the ends
    us[1:-1] = (xs[2:] - xs[:-2]) / (2 * P.dt)
    us[0] = (xs[1] - xs[0]) / P.dt
    us[-1] = (xs[-1] - xs[-2]) / P.dt
    speed = np.maximum(np.linalg.norm(us, axis=1, keepdims=True), 1e-6)
    T = us / speed
    N = np.column_stack([-T[:, 1], T[:, 0]])
    return xs, us, T, N


def simulate_fast(xs, us, T, N, P, rng):
    """One stochastic realisation following the tactical path (Euler-Maruyama)."""
    n = len(xs)
    traj = np.empty((n, 2))
    traj[0] = P.origin
    u_par, u_perp = P.v0, 0.0
    us_norm = np.linalg.norm(us, axis=1)
    noise = P.sigma * np.sqrt(P.dt) * rng.standard_normal((n - 1, 2))
    for k in range(n - 1):
        eta = np.dot(traj[k] - xs[k], N[k])
        u_par += -2 * P.alpha * (u_par - us_norm[k]) * P.dt + noise[k, 0]
        u_perp += (-2 * P.nu * u_perp - 2 * P.beta * eta) * P.dt + noise[k, 1]
        traj[k + 1] = traj[k] + (u_par * T[k] + u_perp * N[k]) * P.dt
    return traj


# ----------------------------------------------------------------------------------------- figures
def _bench(ax, P, **kw):
    c, h = np.asarray(P.bench_center), np.asarray(P.bench_halfsize)
    ax.add_patch(Rectangle(c - h, *(2 * h), facecolor=BENCH_FACE, edgecolor="k", zorder=2, **kw))


def _endpoints(ax, P):
    ax.plot(*P.origin, "o", color="g", markerfacecolor="g", ms=8, label="origin", zorder=5)
    ax.plot(*P.destination, "o", color="r", markerfacecolor="r", ms=8, label="destination", zorder=5)


def figure_geometry(P, A):
    xsA, usA, TA, NA = A
    dest = np.asarray(P.destination)
    fig, ax = plt.subplots(figsize=(8, 5.2))
    _bench(ax, P)
    ax.plot([P.origin[0], dest[0]], [P.origin[1], dest[1]], "k:", lw=1.2, label="direct path")
    B = build_slow_path(P, -1)
    ax.plot(xsA[:, 0], xsA[:, 1], color=BLUE, lw=1.5, label="route A")
    ax.plot(B[0][:, 0], B[0][:, 1], color=ORANGE, lw=1.5, label="route B")
    k = np.argmax(xsA[:, 0] > 6.5)              # forces at a point just before the bench
    p = xsA[k]
    att = (dest - p) / np.linalg.norm(dest - p)
    rhat, d = bench_repulsion(p, P)
    rep = P.k_rep * np.exp(-d / P.lam) * rhat
    s = 0.8
    for vec, col, lab, dy in [(att, (0, 0.5, 0), r"$F_{att}$", 0), (rep, (0.6, 0, 0), r"$F_{rep}$", -0.3)]:
        ax.annotate("", p + s * vec, p, arrowprops=dict(arrowstyle="-|>", color=col, lw=1.5))
        ax.text(*(p + s * vec + [0.2, dy]), lab, color=col, fontweight="bold")
    kf = np.argmax(xsA[:, 0] > 12)              # moving frame further along the route
    pf = xsA[kf]
    for vec, lab in [(TA[kf], "T"), (NA[kf], "N")]:
        ax.annotate("", pf + s * vec, pf, arrowprops=dict(arrowstyle="-|>", color="k", lw=1.5))
        ax.text(*(pf + s * vec + [0.2, 0]), lab, fontweight="bold")
    _endpoints(ax, P)
    ax.text(*P.bench_center, "Bench", ha="center", va="center", zorder=3)
    ax.set(xlim=(0, 20), ylim=(-1, 11), xlabel="x [m]", ylabel="y [m]", aspect="equal",
           title="Platform geometry and planning-rule force decomposition")
    ax.legend(loc="lower right", fontsize=8)
    return fig


def figure_routes(P, A, B):
    fig, ax = plt.subplots(figsize=(8, 5.2))
    _bench(ax, P, label="bench")
    ax.plot(A[0][:, 0], A[0][:, 1], color=BLUE, lw=2.2, label=r"route A ($x_s^{(+)}$)")
    ax.plot(B[0][:, 0], B[0][:, 1], color=ORANGE, lw=2.2, label=r"route B ($x_s^{(-)}$)")
    _endpoints(ax, P)
    ax.set(xlim=(0, 20), ylim=(-1, 11), xlabel="x [m]", ylabel="y [m]", aspect="equal",
           title=r"Tactical trajectories $x_s^{(+)}(t)$ and $x_s^{(-)}(t)$")
    ax.legend(loc="lower right", fontsize=8)
    return fig


def figure_ensemble(P, A, B, rng):
    fig, ax = plt.subplots(figsize=(8, 5.2))
    _bench(ax, P)
    for r in range(1, P.n_real + 1):            # even r -> route A, odd r -> route B (as in MATLAB)
        route, col = (A, BLUE) if r % 2 == 0 else (B, ORANGE)
        tr = simulate_fast(*route, P, rng)
        ax.plot(tr[:, 0], tr[:, 1], color=col, alpha=0.35, lw=1)
    ax.plot(A[0][:, 0], A[0][:, 1], "k--", lw=2, label="planned paths")
    ax.plot(B[0][:, 0], B[0][:, 1], "k--", lw=2)
    _endpoints(ax, P)
    ax.set(xlabel="x [m]", ylabel="y [m]", aspect="equal",
           title="Simulated pedestrian trajectories around a bench (two route choices)")
    ax.legend(loc="lower right", fontsize=8)
    return fig


# -------------------------------------------------------------------------------------- validation
def validate(P, rng, n_real=2000):
    o, dest = np.asarray(P.origin), np.asarray(P.destination)
    direct = np.linalg.norm(dest - o)
    nrm = np.array([-(dest - o)[1], (dest - o)[0]]) / direct
    print(f"Direct origin-destination distance: {direct:.2f} m\n")
    for side, name in [(+1, "route A (s=+1)"), (-1, "route B (s=-1)")]:
        xs, us, T, N = build_slow_path(P, side)
        length = np.sum(np.linalg.norm(np.diff(xs, axis=0), axis=1))
        dev = np.max(np.abs((xs - o) @ nrm))
        clr = min(bench_repulsion(x, P)[1] for x in xs)
        print(f"{name}: length {length:.2f} m ({length / direct:.2f}x direct), "
              f"max deviation from direct line {dev:.2f} m, min clearance {clr:.2f} m")
        etas, min_clr, touching = [], np.inf, 0
        n = len(xs)
        for _ in range(n_real):
            tr = simulate_fast(xs, us, T, N, P, rng)
            eta = np.sum((tr - xs) * N, axis=1)
            etas.append(eta[round(n / 4) - 1:round(3 * n / 4)])
            run_clr = min(bench_repulsion(x, P)[1] for x in tr)
            min_clr = min(min_clr, run_clr)
            touching += run_clr == 0
        print(f"   {n_real} realisations: std(eta) = {np.std(np.concatenate(etas), ddof=1):.3f} m "
              f"(theory {P.sigma / np.sqrt(8 * P.nu * P.beta):.3f} m), "
              f"closest approach to bench {min_clr:.2f} m, runs touching bench {touching}\n")
    xs0 = build_slow_path(Params(**{**P.__dict__, "bias_strength": 0.0}), +1)[0]
    xs1 = build_slow_path(Params(**{**P.__dict__, "bias_strength": 0.0}), -1)[0]
    print(f"Without the route bias (b = 0) both labels give the same path: {np.allclose(xs0, xs1)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--figures", action="store_true", help="only draw the figures")
    ap.add_argument("--validate", action="store_true", help="only run the validation statistics")
    ap.add_argument("--seed", type=int, default=1, help="random seed for the stochastic realisations")
    ap.add_argument("--n-validate", type=int, default=2000, help="realisations per route for validation")
    args = ap.parse_args()
    do_fig = args.figures or not args.validate
    do_val = args.validate or not args.figures

    P = Params()
    rng = np.random.default_rng(args.seed)
    A, B = build_slow_path(P, +1), build_slow_path(P, -1)
    if do_fig:
        os.makedirs(OUT, exist_ok=True)
        for name, fig in [("figure_1_geometry_and_forces", figure_geometry(P, A)),
                          ("figure_2_tactical_trajectories", figure_routes(P, A, B)),
                          ("figure_3_stochastic_ensemble", figure_ensemble(P, A, B, rng))]:
            fig.tight_layout()
            fig.savefig(os.path.join(OUT, name + ".png"), dpi=160)
            plt.close(fig)
        print(f"Figures written to {OUT}")
    if do_val:
        validate(P, rng, n_real=args.n_validate)
