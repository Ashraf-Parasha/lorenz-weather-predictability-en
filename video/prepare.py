"""Mean divergence curve for the video (reuses lorenz.py without modifying it)."""
import sys
import numpy as np
sys.path.insert(0, "..")
from lorenz import integrate, DELTA0

s0 = 1 + np.random.default_rng(0).normal(size=(200, 3))
s0 = integrate(s0, 50.0)[1][-1]
t, A = integrate(s0, 30.0)
_, B = integrate(s0 + [DELTA0, 0, 0], 30.0)
log10_d = np.log10(np.linalg.norm(B - A, axis=-1)).mean(axis=1)
np.savez("mean_divergence.npz", t=t[::10], log10_d=log10_d[::10])
print(log10_d[0], log10_d[-1])
