# -*- coding: utf-8 -*-
"""inverse_closure.py -- recomputation of the Section 6.8 candidate-semantics
check with NuFIT 6.0 IC19 inputs (2026-12-18).

Old-input "closure test" results are void.  What this script shows:
  * locked labels + locked continuous parameters reproduce the locked fit:
        chi2_7 = 4.3417, chi2_8 = 4.3424;
  * the candidate widths w=(1,0.45,0.05), substituted literally, give
        chi2_7 = 664.7  (V_us off by +21 sigma, J_CP by +11 sigma, ...);
  * a five-parameter independent fit (rho, T2/T, T3/T, w_L, theta_nu) has
    several local minima: e.g. chi2_8=1.8575 near the old point
        rho=1.19851, w2=0.45834, w3=0.05807, w_L=0.90029, theta_nu=0.90140,
    and a deeper one chi2_8=1.8103
        rho=1.26289, w2=0.41258, w3=0.05509, w_L=0.90477, theta_nu=0.90114,
    4-9% away from the locked values.
  Hence the old conclusion ("the independent optimization returns to the
  locked region at the percent level") does NOT hold with NuFIT 6.0 inputs;
  the candidate semantics is only a heuristic interpretation of Setting 2.
"""
import math

import numpy as np

import model as Q

START_C = np.array([1.199, 9.16, 1.16, 0.886, 0.899])   # old candidate start
W_L, T_NU = Q.W_L, Q.THETA_NU
LOCK = np.array([Q.RHO, 20.0 * Q.W2, 20.0 * Q.W3, W_L, T_NU])


def evaluate(rho, w, wl, tn):
    m = Q.mags(Q.RANK, rho, w)
    tq = math.log(3.0) - Q.H_of(m)
    tl = tq + wl * Q.ds(Q.RATIO["e"])
    Yu = Q.build_Y(Q.RATIO["u"], m, Q.SQ, tq)
    Yd = Q.build_Y(Q.RATIO["d"], m, tuple(-x for x in Q.SQ), tq)
    Ye = Q.build_Y(Q.RATIO["e"], m, Q.SE, tl)
    Yn = Q.build_Y(Q.RATIO["n"], m, Q.SN, tn)
    return Q.obs(Q.mixing(Yu, Yd), Q.mixing(Ye, Yn))


def chi2(vals, n=8):
    return sum(((vals[i] - Q.OBS[i][1]) / Q.OBS[i][2]) ** 2 for i in range(n))


def nm(f, x0, maxiter=4000, xatol=1e-8, fatol=1e-9):
    x0 = np.asarray(x0, float)
    n = len(x0)
    step = np.where(np.abs(x0) > 1e-8, 0.05 * np.abs(x0), 0.00025)
    sim = np.vstack([x0] + [x0 + np.eye(n)[i] * step[i] for i in range(n)])
    fs = np.array([f(x) for x in sim])
    for it in range(maxiter):
        o = np.argsort(fs)
        sim, fs = sim[o], fs[o]
        if np.max(np.abs(sim[1:] - sim[0])) <= xatol and \
                np.max(np.abs(fs[1:] - fs[0])) <= fatol:
            break
        xbar = sim[:n].mean(axis=0)
        xr = xbar + (xbar - sim[n])
        fr = f(xr)
        if fr < fs[0]:
            xe = xbar + 2.0 * (xbar - sim[n])
            fe = f(xe)
            if fe < fr:
                sim[n], fs[n] = xe, fe
            else:
                sim[n], fs[n] = xr, fr
        elif fr < fs[n - 1]:
            sim[n], fs[n] = xr, fr
        else:
            xc = xbar + 0.5 * (xr - xbar) if fr < fs[n] else xbar + 0.5 * (sim[n] - xbar)
            fc = f(xc)
            if fc < min(fr, fs[n]):
                sim[n], fs[n] = xc, fc
            else:
                sim[1:] = sim[0] + 0.5 * (sim[1:] - sim[0])
                fs[1:] = np.array([f(x) for x in sim[1:]])
    o = np.argsort(fs)
    return sim[o[0]], fs[o[0]]


def main():
    print("== Section 6.8 candidate-semantics check, NuFIT 6.0 IC19 ==")
    print("locked B: rho=%.9f w=(1,%.4f,%.4f) wL=%.9f thnu=%.9f"
          % (Q.RHO, Q.W2, Q.W3, W_L, T_NU))

    # T-L(i): locked labels, locked continuous parameters -> locked fit
    vb = evaluate(Q.RHO, np.array([1.0, Q.W2, Q.W3]), W_L, T_NU)
    print("[T-L(i)] locked: chi2_7=%.6f chi2_8=%.6f"
          % (chi2(vb, 7), chi2(vb, 8)))

    # candidate widths w=(1,0.45,0.05) substituted literally
    wc = np.array([1.0, 0.45, 0.05])
    vc = evaluate(Q.RHO, wc, W_L, T_NU)
    pc = [(vc[i] - Q.OBS[i][1]) / Q.OBS[i][2] for i in range(8)]
    print("[candidate w=(1,0.45,0.05), locked rho,wL,thnu]")
    print("  vals :", " ".join("%.8g" % x for x in vc))
    print("  pulls:", " ".join("%+.2f" % p for p in pc))
    print("  chi2_7=%.6f chi2_8=%.6f" % (chi2(vc, 7), chi2(vc, 8)))

    # T-L(ii): five-parameter independent optimization, multi-start
    def fun(x):
        rho, T2, T3, wl, tn = np.abs(x)
        return chi2(evaluate(rho, np.array([1.0, T2 / 20.0, T3 / 20.0]), wl, tn), 8)

    rng = np.random.default_rng(12345)
    starts = [START_C, START_C * 1.05, LOCK, LOCK * 1.05]
    starts += [START_C * rng.uniform(0.9, 1.15, 5) for _ in range(12)]
    res = []
    for s in starts:
        xb, fb = nm(fun, s)
        res.append((fb, np.abs(xb)))
    res.sort(key=lambda t: t[0])
    print("[T-L(ii)] five-parameter fit (rho, T2/T, T3/T, wL, thnu), multi-start:")
    seen = []
    for fb, x in res:
        if all(abs(fb - g) > 0.02 for g in seen):
            seen.append(fb)
            v = evaluate(x[0], np.array([1.0, x[1] / 20.0, x[2] / 20.0]), x[3], x[4])
            print("  basin chi2_8=%.4f chi2_7=%.4f rho=%.5f w2=%.5f w3=%.5f wL=%.5f thnu=%.5f"
                  % (fb, chi2(v, 7), x[0], x[1] / 20.0, x[2] / 20.0, x[3], x[4]))
    print("  locked: rho=%.5f w2=%.5f w3=%.5f wL=%.5f thnu=%.5f"
          % (Q.RHO, Q.W2, Q.W3, W_L, T_NU))


if __name__ == "__main__":
    main()
