# -*- coding: utf-8 -*-
"""model.py -- shared definitions for the v7 (2026-12-18) scripts.

The flavour model at the locked "B" self-consistent point:
  rank r=(1,2,0), widths w=(1,0.4529,0.0576), fixed point rho=1.202336683719,
  theta_rel=0.184266899819, w_L=0.880158147001, theta_L=0.958945263551,
  theta_nu=0.897135292185, labels SQ, SE, SN.

Conventions: delta_CP is extracted with atan2 over the full circle.
Experimental inputs: NuFIT 6.0 IC19 (NO, w/o SK-atm, asymmetric errors
averaged) for PMNS; PDG-magnitude values for CKM/J_CP (see OBS).
"""
import math

import numpy as np

PAIRS = [(0, 1), (1, 2), (0, 2)]
RATIO = {
    "u": np.array([2.0e-5, 6.0e-3, 1.0]),
    "d": np.array([1.0e-3, 2.0e-2, 1.0]),
    "e": np.array([2.876e-4, 5.94e-2, 1.0]),
    "n": np.array([0.01996, 0.17326, 1.0]),
}
RANK = (1, 2, 0)
SQ = (1, 1, -1)
SE = (-1, 1, -1)
SN = (1, 1, -1)

RHO = 1.202336683719
W2, W3 = 0.4529, 0.0576
THETA_REL = 0.184266899819
W_L = 0.880158147001
THETA_L = 0.958945263551
THETA_NU = 0.897135292185

# NuFIT 6.0 IC19 (NO, w/o SK-atm), asymmetric errors averaged; CKM/PDG magnitude.
OBS = [("Vus", 0.225, 0.0008), ("Vcb", 0.042, 0.0008), ("Vub", 0.0036, 0.000233),
       ("J", 3.0e-5, 1.5e-6), ("s2t12", 0.307, 0.0115), ("s2t23", 0.561, 0.0135),
       ("s2t13", 0.02195, 0.00056), ("dcp", 177.0 / 180.0, 19.5 / 180.0)]


def mags(rank, rho, w):
    return np.array([rho ** float(rank[k]) * math.sqrt(w[i] * w[j])
                     for k, (i, j) in enumerate(PAIRS)])


def ds(p):
    """Directionality defect ln 3 - H(p) of a positive weight triple."""
    p = np.asarray(p, float)
    p = p / p.sum()
    p = p[p > 0]
    return math.log(3.0) - float(-(p * np.log(p)).sum())


def H_of(p):
    p = np.asarray(p, float)
    p = p / p.sum()
    p = p[p > 0]
    return float(-(p * np.log(p)).sum())


def build_Y(ratio, m, svec, theta):
    A = np.diag(ratio).astype(complex)
    B = np.zeros((3, 3))
    for k, (i, j) in enumerate(PAIRS):
        A[i, j] = A[j, i] = m[k]
        B[i, j] = m[k] * svec[k]
        B[j, i] = -m[k] * svec[k]
    return A * np.cos(theta) + 1j * B * np.sin(theta)


def mixing(Ya, Yb):
    def U(Y):
        w, U = np.linalg.eigh(Y @ Y.conj().T)
        idx = np.argsort(np.sqrt(np.abs(w)))
        return U[:, idx]
    return U(Ya).conj().T @ U(Yb)


def obs(V, U):
    """Eight observables: Vus, Vcb, Vub, J_CP, s12, s23, s13, delta/pi."""
    aV, aU = np.abs(V), np.abs(U)
    J = abs(np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2])
                    * np.conj(V[1, 1])))
    s13 = min(1.0, aU[0, 2])
    c13 = math.sqrt(max(0.0, 1 - s13 ** 2))
    s12 = min(1.0, aU[0, 1] / max(1e-12, c13)) ** 2
    s23 = min(1.0, aU[1, 2] / max(1e-12, c13)) ** 2
    Z = U[0, 1] * U[1, 2] * np.conj(U[0, 2]) * np.conj(U[1, 1])
    JJ = float(np.imag(Z))
    Jr = float(np.real(Z))
    den = (math.sqrt(s12) * math.sqrt(max(1e-12, 1 - s12)) *
           math.sqrt(s23) * math.sqrt(max(1e-12, 1 - s23)) *
           s13 * c13 ** 2)
    if den > 1e-15:
        d = math.atan2(np.clip(JJ / den, -1, 1), np.clip(Jr / den, -1, 1))
        if d < 0:
            d += 2 * math.pi
    else:
        d = 0.0
    return np.array([aV[0, 1], aV[1, 2], aV[0, 2], J, s12, s23,
                     s13 ** 2, d / math.pi])


def pulls(vals):
    return np.array([(vals[i] - OBS[i][1]) / OBS[i][2] for i in range(8)])


def chi2_8(vals):
    p = pulls(vals)
    return float(p @ p)


def chi2_7(vals):
    p = pulls(vals)
    return float(p[:7] @ p[:7])


def chi2_pvalue(chi2, dof=8):
    lam = chi2 / 2.0
    # upper-tail P(chi2_dof >= chi2), dof even
    return math.exp(-lam) * sum(lam ** k / math.factorial(k) for k in range(dof // 2))
