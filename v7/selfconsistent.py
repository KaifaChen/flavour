# -*- coding: utf-8 -*-
"""selfconsistent.py -- the B self-consistent locked point and all numbers of
Sections 4.1 / 4.3 / 6.7 / 7.1 of the current (2026-12-18) paper.

Outputs: rho, theta_rel, w_L, theta_L, theta_nu; the eight observables, pulls,
chi2_8, P; J_lep; the five algebraic-relation residuals A-E; delta pulls for
the experimental variants; the mass-ratio robustness scan.
"""
import math

import numpy as np

import model as Q

W2, W3 = Q.W2, Q.W3
EXP = [o[1] for o in Q.OBS]
ERR = [o[2] for o in Q.OBS]


def fixed_rho(w):
    rho = 1.2
    for _ in range(500):
        m = Q.mags(Q.RANK, rho, w)
        rn = math.exp(math.log(3.0) - Q.H_of(m))
        if abs(rn - rho) < 1e-15:
            return rn
        rho = rn
    return rho


def main():
    W = np.array([1.0, W2, W3])
    RHO = fixed_rho(W)
    M = Q.mags(Q.RANK, RHO, W)
    TQ = math.log(3.0) - Q.H_of(M)
    DSM_E = Q.ds(Q.RATIO["e"])
    TL = TQ + DSM_E ** 2
    TN = DSM_E + TQ ** 2 / 2.0
    print("rho=%.12f theta_rel=%.12f w_L=%.12f theta_L=%.12f theta_nu=%.12f"
          % (RHO, TQ, DSM_E, TL, TN))

    def build(ratios=None):
        r = ratios if ratios is not None else Q.RATIO
        Yu = Q.build_Y(r["u"], M, Q.SQ, TQ)
        Yd = Q.build_Y(r["d"], M, tuple(-x for x in Q.SQ), TQ)
        Ye = Q.build_Y(r["e"], M, Q.SE, TL)
        Yn = Q.build_Y(r["n"], M, Q.SN, TN)
        return Q.mixing(Yu, Yd), Q.mixing(Ye, Yn)

    V, U = build()
    vals = Q.obs(V, U)
    JL = abs(np.imag(U[0, 0] * U[1, 1] * np.conj(U[0, 1]) * np.conj(U[1, 0])))
    pulls = [(vals[i] - EXP[i]) / ERR[i] for i in range(8)]
    chi2 = sum(p * p for p in pulls)
    lam = chi2 / 2.0
    P = math.exp(-lam) * sum(lam ** k / math.factorial(k) for k in range(4))
    print("vals:", " ".join("%.8g" % x for x in vals))
    print("pulls:", " ".join("%+.3f" % p for p in pulls))
    print("chi2=%.4f P=%.5f maxpull=%.3f" % (chi2, P, max(abs(p) for p in pulls)))
    print("J_lep=%.6e sin_d=%.6f cos_d=%.6f dist_deg=%.3f"
          % (JL, math.sin(math.pi * vals[7]), math.cos(math.pi * vals[7]),
             abs(vals[7] - 1) * 180))

    # --- algebraic relations A-E (Section 4.3) ---
    s12, s23, s13 = vals[4], vals[5], vals[6]
    TANW = math.tan(math.asin(math.sqrt(0.23122)))   # PDG sin^2 theta_W(MZ)
    LAMGAP = 1.0 / (2.0 * math.sqrt(math.log(5.0)))
    Pmat = np.abs(V) ** 2
    Hrow = -(Pmat * np.log(np.where(Pmat > 0, Pmat, 1))).sum(axis=1)
    Hbar_ckm = float(np.mean(Hrow))
    resA = abs(W2 / math.sqrt(2) - s12) / s12 * 100
    resB = abs((1 - W2) - s23) / s23 * 100
    resC = abs(TANW - s23) / s23 * 100
    resD = abs(W3 / LAMGAP - math.sqrt(s13)) / math.sqrt(s13) * 100
    resE = abs(TL - (math.log(3.0) - Hbar_ckm)) / (math.log(3.0) - Hbar_ckm) * 100
    print("A=%.4f%% B=%.4f%% C=%.4f%% D=%.4f%% E=%.4f%%  (ln3-Hbar(CKM)=%.6f)"
          % (resA, resB, resC, resD, resE, math.log(3.0) - Hbar_ckm))

    # --- delta pulls for the experimental variants (degrees) ---
    ddeg = vals[7] * 180
    for nm, c, sg in (("NO/IC19", 177.0, 19.5), ("NO/IC24", 212.0, 33.5),
                      ("IO/IC24", 274.0, 23.5), ("T2K+NOvA", 203.4, 50.4)):
        print("delta pull %-9s %+.3f sigma" % (nm, (ddeg - c) / sg))

    # --- robustness: 8 non-unit mass ratios, +-10% one at a time ---
    rng = np.random.default_rng(20261205)
    Jq0 = vals[3]
    Jle0 = abs(np.imag(U[0, 0] * U[1, 1] * np.conj(U[0, 1]) * np.conj(U[1, 0])))
    base = {k: list(np.asarray(v, float)) for k, v in Q.RATIO.items()}
    worst = 0.0
    worstl = 0.0
    for key in ("u", "d", "e", "n"):
        for idx in (0, 1):
            for f in (0.9, 1.1):
                r = {k: list(v) for k, v in base.items()}
                r[key][idx] *= f
                V2, U2 = build({k: np.array(v) for k, v in r.items()})
                v2 = Q.obs(V2, U2)
                worst = max(worst, abs(v2[3] - Jq0) / Jq0)
                jl2 = abs(np.imag(U2[0, 0] * U2[1, 1]
                                  * np.conj(U2[0, 1]) * np.conj(U2[1, 0])))
                worstl = max(worstl, abs(jl2 - Jle0) / Jle0)
    print("robust one-at-a-time: max dJq/Jq=%.3f%%  max dJlep/Jlep=%.2f%%"
          % (worst * 100, worstl * 100))
    Js, dls, dds = [], [], []
    for _ in range(400):
        r = {}
        for k, v in base.items():
            r[k] = np.array([v[0] * rng.uniform(0.9, 1.1),
                             v[1] * rng.uniform(0.9, 1.1), 1.0])
        V2, U2 = build(r)
        v2 = Q.obs(V2, U2)
        Js.append(v2[3])
        dls.append(abs(np.imag(U2[0, 0] * U2[1, 1]
                               * np.conj(U2[0, 1]) * np.conj(U2[1, 0]))))
        dds.append(v2[7])
    print("robust random: Jq std=%.2f%%  Jlep std=%.1f%%  delta rel std=%.2f%%"
          % (np.std(Js) / Jq0 * 100, np.std(dls) / Jle0 * 100,
             np.std(dds) / vals[7] * 100))


if __name__ == "__main__":
    main()
