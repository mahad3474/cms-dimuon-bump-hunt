"""Write a synthetic dimuon CSV with the same columns as MuRun2010B.csv, for testing the notebook code only.

Usage: python make_synthetic_data.py [output.csv]   (default: synthetic_dimuon.csv)
The file contains a falling background, J/psi, psi(2S) and Upsilon peaks with a fake 0.14 percent
mass scale shift, same sign pairs, and a few events with a wrong stored mass. Never report results from it.
"""
import sys
import numpy as np
import pandas as pd

rng = np.random.default_rng(7)
MMU = 0.10566
SCALE = 1 - 0.0014  #fake momentum scale, so the mass scale section has something to find


def peak(n, m0, core, wide_frac=0.47, wide=2.0):
    s = np.where(rng.uniform(size=n) < wide_frac, wide * core, core)
    return m0 * SCALE + rng.normal(0, 1, n) * s * m0


def background(n, lo=1.0, hi=120.0, power=1.5):
    u = rng.uniform(size=n)
    a, b = lo ** (1 - power), hi ** (1 - power)
    return (a + u * (b - a)) ** (1 / (1 - power))


def decay(M):
    n = len(M)
    pt = 2 + rng.exponential(8, n)
    y = rng.uniform(-2.2, 2.2, n)
    phi = rng.uniform(-np.pi, np.pi, n)
    mt = np.sqrt(M**2 + pt**2)
    P = np.stack([mt * np.cosh(y), pt * np.cos(phi), pt * np.sin(phi), mt * np.sinh(y)], 1)
    pstar = np.sqrt(np.maximum(M**2 / 4 - MMU**2, 1e-9))
    ct = rng.uniform(-1, 1, n)
    st = np.sqrt(1 - ct**2)
    ph = rng.uniform(0, 2 * np.pi, n)
    d = np.stack([st * np.cos(ph), st * np.sin(ph), ct], 1)
    beta = P[:, 1:] / P[:, :1]
    b2 = np.sum(beta**2, 1)
    g = 1 / np.sqrt(1 - b2)
    out = []
    for sign in (1, -1):
        p = sign * pstar[:, None] * d
        e = np.sqrt(pstar**2 + MMU**2)
        bp = np.sum(beta * p, 1)
        e_lab = g * (e + bp)
        p_lab = p + ((g - 1) * bp / b2 + g * e)[:, None] * beta
        out.append(np.column_stack([e_lab, p_lab]))
    return out


masses_os = np.concatenate([background(60000), peak(8000, 3.0969, 0.008), peak(350, 3.6861, 0.008),
                            peak(700, 9.4603, 0.009), peak(200, 10.0233, 0.009)])
masses_ss = background(36000)
M = np.concatenate([masses_os, masses_ss])
os_flag = np.r_[np.ones(len(masses_os), bool), np.zeros(len(masses_ss), bool)]
perm = rng.permutation(len(M))
M, os_flag = M[perm], os_flag[perm]
mu1, mu2 = decay(M)
mu1, mu2 = np.round(mu1, 5), np.round(mu2, 5)

Q1 = rng.choice([-1, 1], len(M))
Q2 = np.where(os_flag, -Q1, Q1)
cols = {"Run": 146436, "Event": rng.integers(1e7, 1e8, len(M))}
for i, (mu, Q) in enumerate(((mu1, Q1), (mu2, Q2)), start=1):
    E, px, py, pz = mu.T
    pt = np.hypot(px, py)
    p = np.sqrt(pt**2 + pz**2)
    cols.update({f"Type{i}": rng.choice(["G", "T"], len(M)), f"E{i}": E, f"px{i}": px, f"py{i}": py,
                 f"pz{i}": pz, f"pt{i}": pt, f"eta{i}": np.arctanh(pz / p), f"phi{i}": np.arctan2(py, px), f"Q{i}": Q})
Es = mu1 + mu2
Mf = np.sqrt(np.clip(Es[:, 0] ** 2 - np.sum(Es[:, 1:] ** 2, 1), 0, None))
bad = rng.choice(len(M), 120, replace=False)
Mf[bad] += rng.uniform(-1, 1, 120)  #a few events with a different stored mass, like the real file
cols["M"] = np.round(np.abs(Mf), 5)
out = sys.argv[1] if len(sys.argv) > 1 else "synthetic_dimuon.csv"
pd.DataFrame(cols).to_csv(out, index=False)
print("wrote", out, len(M), "events")
