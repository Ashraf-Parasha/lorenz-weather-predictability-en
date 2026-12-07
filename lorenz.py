"""
How many days ahead can the weather be forecast?

Two simulations of the Lorenz (1963) system that differ by only one
millionth at the start. We measure how fast they drift apart
(Lyapunov exponent), validate it, then convert it into a forecast horizon.
"""
import json
import numpy as np
import matplotlib.pyplot as plt

SIGMA, RHO, BETA = 10.0, 28.0, 8.0 / 3.0
DT, DELTA0 = 0.005, 1e-6
LAMBDA_REF = 0.9056                      # reference value: Sprott (2003)


def f(s):
    x, y, z = s[..., 0], s[..., 1], s[..., 2]
    return np.stack([SIGMA * (y - x), x * (RHO - z) - y, x * y - BETA * z], axis=-1)


def rk4(s):
    k1 = f(s); k2 = f(s + DT / 2 * k1); k3 = f(s + DT / 2 * k2); k4 = f(s + DT * k3)
    return s + DT / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


def integrate(s, t_max):
    traj = [s]
    for _ in range(int(round(t_max / DT))):
        traj.append(rk4(traj[-1]))
    return np.arange(len(traj)) * DT, np.array(traj)


def lyapunov_benettin(s, t_max=500.0, d0=1e-8):
    """Validation: the separation is renormalised to d0 at every time unit."""
    b, acc = s + [d0, 0, 0], 0.0
    for _ in range(int(t_max)):
        for _ in range(int(1 / DT)):
            s, b = rk4(s), rk4(b)
        d = np.linalg.norm(b - s)
        acc += np.log(d / d0)
        b = s + (b - s) * d0 / d
    return acc / t_max


def main():
    # 1) 200 starting points on the attractor, and their twins shifted by 1e-6 in x
    s0 = 1 + np.random.default_rng(0).normal(size=(200, 3))
    _, s0 = integrate(s0, 50.0)          # transient
    s0 = s0[-1]
    t, A = integrate(s0, 40.0)
    _, B = integrate(s0 + [DELTA0, 0, 0], 40.0)
    dist = np.linalg.norm(B - A, axis=-1)
    log_d = np.log(dist).mean(axis=1)
    saturation = dist[t > 30].mean()     # typical distance between two random states

    # 2) Slope of ln δ(t) during the exponential phase
    fit = (log_d > np.log(10 * DELTA0)) & (log_d < np.log(0.1 * saturation))
    lam, b0 = np.polyfit(t[fit], log_d[fit], 1)

    # 3) Horizon: separation > 10% of saturation
    tol = 0.1 * saturation
    t_cross = t[np.argmax(dist > tol, axis=0)]
    res = dict(
        lambda_slope=lam, lambda_benettin=lyapunov_benettin(s0[0]), lambda_reference=LAMBDA_REF,
        doubling_time=np.log(2) / lam, saturation=saturation, tolerance=tol,
        horizon_formula=np.log(tol / DELTA0) / lam,
        horizon_measured_median=np.median(t_cross),
        horizon_measured_q10=np.quantile(t_cross, 0.1),
        horizon_measured_q90=np.quantile(t_cross, 0.9),
        n_doublings=np.log2(tol / DELTA0),
    )
    # 4) In days: number of doublings (initial error = 1/100 or 1/1000 of saturation)
    #    × error-doubling time in the atmosphere (1.5 or 2 days)
    for tau in (1.5, 2.0):
        for ratio in (100, 1000):
            res[f"days_tau{tau}_ratio{ratio}"] = np.log2(ratio) * tau
    res = {k: float(v) for k, v in res.items()}
    json.dump(res, open("results.json", "w"), indent=2)
    for k, v in res.items():
        print(f"{k:28s} {v:10.4f}")

    # Figure 1: divergence on a log scale
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.semilogy(t, dist[:, :15], color="0.75", lw=0.6)
    ax.semilogy(t, np.exp(log_d), "C0", lw=2, label="geometric mean (200 pairs)")
    ax.semilogy(t[fit], np.exp(b0 + lam * t[fit]), "C3--", lw=2,
                label=f"slope λ = {lam:.3f}  (ref. {LAMBDA_REF})")
    ax.axhline(tol, color="k", ls=":", lw=1)
    ax.text(0.5, tol * 1.4, "threshold: \"no longer alike\"", fontsize=9)
    ax.axvline(res["horizon_measured_median"], color="C2", lw=1.5,
               label=f"median horizon ≈ {res['horizon_measured_median']:.1f} units")
    ax.set(xlabel="time (Lorenz units)", ylabel="separation between the two simulations",
           title="A one-millionth difference at the start: exponential divergence, then saturation")
    ax.legend(loc="lower right", fontsize=9)
    fig.tight_layout(); fig.savefig("figures/divergence.png", dpi=150)

    # Figure 2: x(t) of the two twins for one pair
    fig, ax = plt.subplots(figsize=(8, 3.5))
    ax.plot(t, A[:, 0, 0], "C0", lw=1.2, label="reference simulation")
    ax.plot(t, B[:, 0, 0], "C1--", lw=1.2, label="initial condition + 10⁻⁶")
    ax.axvline(t_cross[0], color="C2", lw=1.5)
    ax.set(xlabel="time (Lorenz units)", ylabel="x(t)",
           title="Identical for a long time, then nothing in common")
    ax.legend(loc="upper left", fontsize=9)
    fig.tight_layout(); fig.savefig("figures/trajectories.png", dpi=150)

    # Pair 0 for the Manim animation
    keep = t <= 30
    np.savez("twin_trajectories.npz", t=t[keep], a=A[keep, 0], b=B[keep, 0], t_cross=t_cross[0])


if __name__ == "__main__":
    main()
