# -*- coding: utf-8 -*-
"""scan_512.py -- the 512-label scan at the locked B point with NuFIT 6.0 inputs.

Re-runs all 2^9 = 512 direction-label configurations (r=(1,2,0) fixed) and
reports the configurations acceptable at seven-item level (max |pull| <= 3,
delta_CP excluded), their chi2_7 and their delta_CP range.
"""
import itertools
import math

import numpy as np

import model as Q


def main():
    W = np.array([1.0, Q.W2, Q.W3])
    M = Q.mags(Q.RANK, Q.RHO, W)
    TQ, TL, TN = Q.THETA_REL, Q.THETA_L, Q.THETA_NU

    rows = []
    for sq in itertools.product((1, -1), repeat=3):
        for se in itertools.product((1, -1), repeat=3):
            for sn in itertools.product((1, -1), repeat=3):
                Yu = Q.build_Y(Q.RATIO["u"], M, sq, TQ)
                Yd = Q.build_Y(Q.RATIO["d"], M, tuple(-x for x in sq), TQ)
                Ye = Q.build_Y(Q.RATIO["e"], M, se, TL)
                Yn = Q.build_Y(Q.RATIO["n"], M, sn, TN)
                vals = Q.obs(Q.mixing(Yu, Yd), Q.mixing(Ye, Yn))
                p = Q.pulls(vals)
                rows.append((float(np.max(np.abs(p[:7]))), float(p[:7] @ p[:7]),
                             vals[7], sq, se, sn))

    acc = [r for r in rows if r[0] <= 3.0]
    print("512 scan, NuFIT 6.0 IC19 inputs: acceptable (max|pull_7| <= 3) = %d"
          % len(acc))
    for m, c7, d, sq, se, sn in sorted(acc, key=lambda t: t[1]):
        print("  chi7=%.4f delta=%.5fpi (|sin|=%.4f) sq=%s se=%s sn=%s"
              % (c7, d, abs(math.sin(math.pi * d)), sq, se, sn))
    if acc:
        print("  delta range %.4f..%.4f pi; max|sin|=%.4f; chi7 in [%.4f, %.4f]"
              % (min(r[2] for r in acc), max(r[2] for r in acc),
                 max(abs(math.sin(math.pi * r[2])) for r in acc),
                 min(r[1] for r in acc), max(r[1] for r in acc)))


if __name__ == "__main__":
    main()
