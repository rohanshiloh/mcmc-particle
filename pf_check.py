"""pf_check.py — check Chapter Six's q against Python, through PyKX.

Run from the repo root (any time; it loads the q files itself):

    python3 pf_check.py

Four checks, each printed and appended to pfData.txt. The script exits with status 1 if any fails.
  1. Exact: the particle filter, transcribed into a NumPy loop and fed the same normals and uniforms q drew,
     must give the same log likelihood estimate to rounding — plain volatility and leverage.
  2. Exact: conditional SMC, with and without ancestor sampling, must give the same path on the same draws,
     and must leave the pinned path alone where it should.
  3. Unbiased: on the linear Gaussian model the average of the estimated likelihood, divided by the exact one
     (a Kalman filter written here), must be 1 within its own error.
  4. The log prior with its Jacobians, against the same formula in SciPy's densities.
Needs: pykx numpy scipy."""
import sys, numpy as np, pykx as kx
from scipy import stats

kx.q('system"l models.q"; system"S 42"')
out = []
def say(s=""):
    print(s); out.append(s)
say("── pf_check.py: q against Python ──")

def weigh(y, x):
    l = -0.5 * (x + y * y * np.exp(-x)); k = l.max(); w = np.exp(l - k)
    return w, k + np.log(w.mean())
def syst(w, u):                                       # one uniform, N evenly spaced points
    n, c = len(w), np.cumsum(w)
    return np.searchsorted(c, c[-1] * ((u + np.arange(n)) / n))
def move(p, yp, x, z):
    mu, phi, sig, rho = p
    return mu + phi * (x - mu) + sig * (rho * yp * np.exp(-0.5 * x) + z * np.sqrt(1 - rho * rho))
def filt(p, y, Z, U):                                 # the pseudo-code, as a loop
    x = p[0] + Z[0] * p[2] / np.sqrt(1 - p[1] ** 2); w, ll = weigh(y[0], x)
    for t in range(1, len(y)):
        x = move(p, y[t - 1], x[syst(w, U[t])], Z[t])
        w, d = weigh(y[t], x); ll += d
    return ll

# 1 · the filter, on the same draws
kx.q('P:0 0.97 0.2 -0.6; S:.sim.svl[500;P]; y:S`y; Z:(500;200)#.mc.nrm 100000; U:500?1f')
P, y, U = kx.q('P').np(), kx.q('y').np(), kx.q('U').np(); Z = kx.q('raze Z').np().reshape(500, 200)
for nm, q, p in (("plain", '.pf.llz[.svb.m;3#P;y;Z;U]', np.r_[P[:3], 0.0]), ("leverage", '.pf.llz[.svl.m;P;y;Z;U]', P)):
    a, b = kx.q(q).py(), filt(p, y, Z, U)
    say(f"1 · filter, {nm:<9} 500 days, 200 particles: |q − NumPy| = {abs(a-b):.1e}  {'PASS' if abs(a-b) < 1e-8 else 'FAIL'}")

# 2 · conditional SMC, on the same draws
kx.q('V:(500;20)#10000?1f; Zc:(500;20)#.mc.nrm 10000; h:S`h')
V, Zc, h = kx.q('raze V').np().reshape(500, 20), kx.q('raze Zc').np().reshape(500, 20), kx.q('h').np()
def csmc(p, anc, y, h, Z, U, uT):
    T, n = Z.shape; X = np.empty((T, n)); A = np.empty((T, n), int)
    x = p[0] + Z[0] * p[2] / np.sqrt(1 - p[1] ** 2); x[-1] = h[0]; X[0] = x; w, _ = weigh(y[0], x)
    for t in range(1, T):
        c = np.cumsum(w); a = np.searchsorted(c, c[-1] * U[t]); a[-1] = n - 1
        if anc:                                       # who could have been the pinned particle's parent?
            l = np.log(w) - 0.5 * ((h[t] - (p[0] + p[1] * (x - p[0]))) / p[2]) ** 2
            v = np.cumsum(np.exp(l - l.max())); a[-1] = np.searchsorted(v, v[-1] * U[t, -1])
        x = move(p, y[t - 1], x[a], Z[t]); x[-1] = h[t]; X[t], A[t] = x, a; w, _ = weigh(y[t], x)
    c = np.cumsum(w); k = np.searchsorted(c, uT * c[-1]); path = np.empty(T)
    for t in range(T - 1, -1, -1): path[t] = X[t, k]; k = A[t, k]
    return path
for anc in (0, 1):
    a = kx.q(f'.pf.csmcz[`m`p`anc!(.svb.m;3#P;{anc}b);y;h;Zc;V;0.37]').np(); b = csmc(np.r_[P[:3], 0.0], anc, y, h, Zc, V, 0.37)
    d = np.abs(a - b).max()
    say(f"2 · conditional SMC, ancestor sampling {'on ' if anc else 'off'}: max |q − NumPy| = {d:.1e}, {np.mean(a != h):.0%} of days moved  {'PASS' if d < 1e-8 else 'FAIL'}")

# 3 · unbiased, against an exact Kalman likelihood
kx.q('L:.sim.lin[100;0.95 0.3 0.25]; yl:L`y; est:{.pf.ll[.lin.m;200;0.95 0.3 0.25;yl]} each til 2000')
yl, est = kx.q('yl').np(), kx.q('est').np()
m, C, ll = 0.0, 0.09 / (1 - 0.95 ** 2), 0.0
for t, yt in enumerate(yl):
    a = 0.95 * m; R = 0.95 ** 2 * C + 0.09; F = R + 0.25
    ll -= 0.5 * (np.log(F) + (yt - a) ** 2 / F); K = R / F; m, C = a + K * (yt - a), R * (1 - K)
r = np.exp(est - ll); se = r.std() / np.sqrt(len(r)); z = (r.mean() - 1) / se
say(f"3 · likelihood ratio p̂/p, 2,000 filters of 200: mean {r.mean():.4f} ± {se:.4f}  {'PASS' if abs(z) < 4 else 'FAIL'}")

# 4 · the log prior, up to a constant
def lpr(th):
    mu, phi, s2 = th[0], np.tanh(th[1]), np.exp(2 * th[2])
    return (stats.norm(0, 10).logpdf(mu) + np.log(1 - phi ** 2)          # uniform φ, dφ/du
            + stats.invgamma(2.5, scale=0.025).logpdf(s2) + np.log(s2))  # σ² ~ IG, dσ²/dw up to a constant
ths = [np.array(t) for t in ((0.1, 2.0, -1.6), (-0.5, 1.0, -0.7), (0.3, 2.6, -3.0))]
f = kx.q('.svb.lpr')
d = max(abs((f(a).py() - f(b).py()) - (lpr(a) - lpr(b))) for a, b in zip(ths, ths[1:] + ths[:1]))
say(f"4 · log prior and Jacobians, differences: max |q − SciPy| = {d:.1e}  {'PASS' if d < 1e-9 else 'FAIL'}")

with open("pfData.txt", "a") as fh:
    fh.write("\n" + "\n".join(out) + "\n")
failed = sum("FAIL" in line for line in out)
print("all checks passed" if not failed else f"{failed} check(s) FAILED")
sys.exit(1 if failed else 0)
