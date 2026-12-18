#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""phaseT1_ba_corrected.py —— 信道容量的正确 Blahut–Arimoto（T1 更正）

背景（见《T1 味结构信道量复核·锁定登记（v1.0）》）：
  `phaseQ31.py` 的 BA 更新缺条件熵项：
      tmp = exp(Σ_i P_ij ln r_i)
  正确更新应为
      q'_j ∝ q_j exp(Σ_i P_ij ln(P_ij / r_i)) = q_j exp(D_j)，
  旧写法把 Σ_i P_ij ln P_ij 丢掉了。对双随机信道（|U|²）且从均匀 q 出发，
  r 恒为均匀，旧写法每步都满足 q_new = q，于是“容量”读数停在初值
  I(均匀) = ln3 − H̄ 上——这正是论文旧值 0.9565 / 0.1991 的来源；而
  早期 Nelder–Mead 的 0.9608 / 0.2973 才是真容量。

本脚本不依赖 scipy（用 phaseQ16 的 build_Y/mixing），不改动 phaseQ31 的结果文件。
"""
import itertools
import math
import os
import sys

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phaseQ16 as Q  # noqa: E402

RHO = 1.2022
W = np.array([1.0, 0.4529, 0.0576])
TL, TN = 0.9588, 0.8971
PI = W / W.sum()


def build():
    m = Q.mags(Q.RANK, RHO, W)
    tq = Q.ds(m)
    Yu = Q.build_Y(Q.RATIO["u"], m, Q.SQ, tq)
    Yd = Q.build_Y(Q.RATIO["d"], m, tuple(-x for x in Q.SQ), tq)
    Ye = Q.build_Y(Q.RATIO["e"], m, Q.SE, TL)
    Yn = Q.build_Y(Q.RATIO["n"], m, Q.SN, TN)
    return Q.mixing(Yu, Yd), Q.mixing(Ye, Yn)


def mi(P, q):
    r = np.clip(P @ q, 1e-300, None)
    with np.errstate(divide="ignore", invalid="ignore"):
        L = np.where(P > 0, np.log(P / r[:, None]), 0.0)
    return float(np.sum((q[None, :] * P) * L))


def ba_correct(P, iters=20000, tol=1e-15):
    q = np.ones(P.shape[1]) / P.shape[1]
    for _ in range(iters):
        r = np.clip(P @ q, 1e-300, None)
        with np.errstate(divide="ignore", invalid="ignore"):
            L = np.where(P > 0, np.log(P / r[:, None]), 0.0)
        D = (P * L).sum(axis=0)
        qn = q * np.exp(D - D.max())
        qn /= qn.sum()
        delta = np.max(np.abs(qn - q))
        q = qn
        if delta < tol:
            break
    return mi(P, q), q


def ba_old(P, iters=2000, tol=1e-12):
    """phaseQ31.py 的原实现（缺 Σ P ln P 项）"""
    q = np.ones(P.shape[1]) / P.shape[1]
    for _ in range(iters):
        r = np.clip(P @ q, 1e-300, None)
        tmp = np.exp(P.T @ np.log(r))
        qn = q * tmp
        qn /= qn.sum()
        delta = np.max(np.abs(qn - q))
        q = qn
        if delta < tol:
            break
    return mi(P, q), q


def brute(P, N=1200):
    best, bq = -1.0, None
    for i in range(N + 1):
        for j in range(N + 1 - i):
            q = np.array([i / N, j / N, 1 - i / N - j / N])
            v = mi(P, q)
            if v > best:
                best, bq = v, q
    return best, bq


def main():
    VC, UP = build()
    out = ["== phaseT1：信道容量（正确 BA） =="]
    Pt = np.array([[0.5, 0.5, 0.0], [0.5, 0.5, 0.0], [0.0, 0.0, 1.0]])
    Ct, _ = ba_correct(Pt)
    out.append("校验信道容量 = %.10f（精确 ln2 = %.10f）%s"
               % (Ct, math.log(2.0), "✓" if abs(Ct - math.log(2.0)) < 1e-9 else "✗"))
    for nm, U in (("CKM", VC), ("PMNS", UP)):
        P = np.abs(U) ** 2
        Iu = mi(P, np.ones(3) / 3)
        Iw = mi(P, PI)
        C, q = ba_correct(P)
        Co, qo = ba_old(P)
        Cb, qb = brute(P, 1200)
        out.append("%s：I(均匀)=%.9f  I(宽度)=%.9f" % (nm, Iu, Iw))
        out.append("     正确BA=%.9f（q*=%s）  旧BA=%.9f（q*=%s）  暴力=%.9f"
                   % (C, np.round(q, 5), Co, np.round(qo, 5), Cb))
    out.append("对照：旧 BA（phaseQ31）给 0.9565 / 0.1991；Nelder–Mead 给 0.9608 / 0.2973。")
    txt = "\n".join(out) + "\n"
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "phaseT1_ba_corrected_results.txt")
    with open(p, "w", encoding="utf-8") as fh:
        fh.write(txt)
    print(txt)


if __name__ == "__main__":
    main()
