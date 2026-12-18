# -*- coding: utf-8 -*-
"""scan_13824.py -- the 13824-configuration rescan with NuFIT 6.0 IC19 inputs
(2026-12-18; replaces the old-input phaseQ25 result).

27 rank assignments x 512 label configurations = 13824.
Coarse scan: all configurations at w=(0.453010, 0.057692) (w1 = 1).
Fine scan: two-parameter Nelder-Mead fit of (w2, w3) for each candidate with
chi2_8 <= 10; rank r fixed, labels fixed, rho = self-consistent fixed point.

Result (see results/scan_13824.txt):
  coarse optimum 4.3528 (locked structure); 4 kept;
  fine optimum 4.3102 at w=(0.452790, 0.057608) (locked structure + mirror);
  acceptable family (<= fine optimum + 1): 4 configurations;
  4/13824 = 2.9e-4 (two-sided z = 3.62); locked B point chi2_8 = 4.3424.
"""
import itertools
import math
import os
import time

import numpy as np

import model as Q

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)

W2_0, W3_0 = 0.453010, 0.057692   # coarse-scan point (as in phaseQ25)
LOCK_R = Q.RANK
LOCK_S = (Q.SQ, Q.SE, Q.SN)


def chi2_cfg(rank, sq, se, sn, w2, w3):
    w = np.array([1.0, w2, w3])
    rho = Q.RHO
    for _ in range(400):
        m = Q.mags(rank, rho, w)
        rn = math.exp(math.log(3.0) - Q.H_of(m))
        if abs(rn - rho) < 1e-12:
            rho = rn
            break
        rho = rn
    m = Q.mags(rank, rho, w)
    tq = math.log(3.0) - Q.H_of(m)
    tl = tq + Q.ds(Q.RATIO["e"]) ** 2
    tn = Q.ds(Q.RATIO["e"]) + tq ** 2 / 2.0
    Yu = Q.build_Y(Q.RATIO["u"], m, sq, tq)
    Yd = Q.build_Y(Q.RATIO["d"], m, tuple(-x for x in sq), tq)
    Ye = Q.build_Y(Q.RATIO["e"], m, se, tl)
    Yn = Q.build_Y(Q.RATIO["n"], m, sn, tn)
    return Q.chi2_8(Q.obs(Q.mixing(Yu, Yd), Q.mixing(Ye, Yn)))


def nelder_mead(f, x0, step=None, maxiter=1200, xatol=1e-8, fatol=1e-9):
    """2-D Nelder-Mead (rho=1, chi=2, psi=0.5, sigma=0.5; same as scipy)."""
    x0 = np.asarray(x0, float)
    if step is None:
        step = np.where(np.abs(x0) > 1e-8, 0.05 * np.abs(x0), 0.00025)
    sim = np.array([x0, x0 + np.array([step[0], 0.0]), x0 + np.array([0.0, step[1]])])
    fs = np.array([f(x) for x in sim])
    for it in range(maxiter):
        order = np.argsort(fs)
        sim, fs = sim[order], fs[order]
        if np.max(np.abs(sim[1:] - sim[0])) <= xatol and \
                np.max(np.abs(fs[1:] - fs[0])) <= fatol:
            break
        xbar = sim[:2].mean(axis=0)
        xr = xbar + (xbar - sim[2])
        fr = f(xr)
        if fr < fs[0]:
            xe = xbar + 2.0 * (xbar - sim[2])
            fe = f(xe)
            if fe < fr:
                sim[2], fs[2] = xe, fe
            else:
                sim[2], fs[2] = xr, fr
        elif fr < fs[1]:
            sim[2], fs[2] = xr, fr
        else:
            xc = xbar + 0.5 * (xr - xbar) if fr < fs[2] else xbar + 0.5 * (sim[2] - xbar)
            fc = f(xc)
            if fc < min(fr, fs[2]):
                sim[2], fs[2] = xc, fc
            else:
                sim[1:] = sim[0] + 0.5 * (sim[1:] - sim[0])
                fs[1:] = np.array([f(x) for x in sim[1:]])
        if np.allclose(sim[0], sim[1], atol=1e-13) and np.allclose(sim[0], sim[2], atol=1e-13):
            break
    order = np.argsort(fs)
    return sim[order[0]], fs[order[0]], it


def main():
    out = []
    t0 = time.time()
    out.append("== 13824 scan, NuFIT 6.0 IC19 inputs (2026-12-18; numpy Nelder-Mead) ==")
    out.append("coarse scan w=(%.6f, %.6f), 27 x 512 = 13824 configurations"
               % (W2_0, W3_0))
    ranks = list(itertools.product((0, 1, 2), repeat=3))
    labels = list(itertools.product((1, -1), repeat=3))
    kept = []
    best_coarse = (1e18, None)
    for rk in ranks:
        for sq in labels:
            for se in labels:
                for sn in labels:
                    c = chi2_cfg(rk, sq, se, sn, W2_0, W3_0)
                    if c < best_coarse[0]:
                        best_coarse = (c, (rk, sq, se, sn))
                    if c <= 10.0:
                        kept.append((c, rk, sq, se, sn))
    kept.sort(key=lambda t: t[0])
    out.append("coarse optimum chi2=%.4f r=%s s=%s; kept (<=10): %d"
               % (best_coarse[0], best_coarse[1][0], best_coarse[1][1:], len(kept)))
    fine = []
    for c0, rk, sq, se, sn in kept[:600]:
        def f(x):
            return chi2_cfg(rk, sq, se, sn, abs(x[0]), abs(x[1]))
        xb, fb, it = nelder_mead(f, np.array([W2_0, W3_0]))
        fine.append((fb, rk, sq, se, sn, abs(xb[0]), abs(xb[1])))
    fine.sort(key=lambda t: t[0])
    out.append("fine-scan top 8:")
    for t in fine[:8]:
        out.append("  chi2=%.4f r=%s sq=%s se=%s sn=%s w=(%.6f,%.6f)"
                   % (t[0], t[1], t[2], t[3], t[4], t[5], t[6]))
    lock_fine = next((t for t in fine if t[1] == LOCK_R and tuple(t[2:5]) == tuple(LOCK_S)), None)
    out.append("locked configuration in fine scan: %s"
               % ("chi2=%.4f w=(%.6f,%.6f)" % (lock_fine[0], lock_fine[5], lock_fine[6])
                  if lock_fine else "not in fine"))
    out.append("global best chi2=%.4f r=%s s=%s w=(%.6f,%.6f)"
               % (fine[0][0], fine[0][1], (fine[0][2], fine[0][3], fine[0][4]), fine[0][5], fine[0][6]))
    lock_B = chi2_cfg(LOCK_R, LOCK_S[0], LOCK_S[1], LOCK_S[2], Q.W2, Q.W3)
    out.append("locked B point (w=%.4f,%.4f) chi2=%.4f" % (Q.W2, Q.W3, lock_B))
    thr = min(lock_fine[0] if lock_fine else lock_B, lock_B) + 1.0
    acc = [t for t in fine if t[0] <= thr]
    out.append("acceptable family (chi2 <= %.4f): %d" % (thr, len(acc)))
    for t in acc:
        out.append("  chi2=%.4f r=%s s=%s w=(%.6f,%.6f)"
                   % (t[0], t[1], (t[2], t[3], t[4]), t[5], t[6]))
    out.append("elapsed %.1fs" % (time.time() - t0))
    txt = "\n".join(out) + "\n"
    with open(os.path.join(OUT, "scan_13824.txt"), "w", encoding="utf-8") as fh:
        fh.write(txt)
    print(txt)


if __name__ == "__main__":
    main()
