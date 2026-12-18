# Flavour Scripts

Reproducible scripts for

**Legal Symbol Classes and Flavour Structure: A Constraint-Graph Counting Model of Quark and Lepton Mixing** (Chen Kaifa)

**This repository contains code only — the manuscript is not stored here.** The current manuscript is deposited separately.

Two generations of scripts live side by side:

- **`v7/`** — current scripts (state of **2026-12-18**): they produce the numbers in the current manuscript (self-consistent locked point "B", NuFIT 6.0 IC19 inputs, 512-label scan, 13824 rescan, Section 6.8 recomputation).
- **`archive_v5/`** — **v5.0 archive** (`archive_v5/phaseQ15.py` … `archive_v5/phaseQ33.py`, `archive_v5/phaseT1_ba_corrected.py`). Old inputs, old parameter point; they reproduce the v5.0 numbers only and are kept as a historical record. They do **not** reproduce the current numbers.

## Requirements

- Python 3.9+, NumPy.
- The `v7/` scripts need only NumPy (they include a small Nelder–Mead minimizer).
- The archive scripts need SciPy (`scipy.optimize`).

## Usage

Run from the repository root:

```bash
python v7/selfconsistent.py
python v7/scan_512.py
python v7/scan_13824.py      # writes v7/results/scan_13824.txt
python v7/inverse_closure.py # multi-start fit; takes a minute or two
```

The scripts print their results to standard output (and `scan_13824.py` also writes a results file).

## v7 scripts (current)

Baseline: **NuFIT 6.0 IC19** (NO, w/o SK-atm; asymmetric errors averaged): $\sin^2\theta_{12}=0.307\pm0.0115$, $\sin^2\theta_{23}=0.561\pm0.0135$, $\sin^2\theta_{13}=0.02195\pm0.00056$, $\delta_{CP}=177^\circ\pm19.5^\circ$; CKM and $J_{CP}$ at PDG magnitude.
Locked self-consistent "B" point: $\rho=1.202336683719$ (fixed point), $w=(1,0.4529,0.0576)$, $w_L=0.880158147001$, $\theta_L=0.958945263551$, $\theta_\nu=0.897135292185$, $\theta_{\rm rel}=0.184266899819$.
Eight observables: $\chi^2_8=4.3424$, $P=0.8250$; largest deviation $1.15\sigma$ ($\sin^2\theta_{12}$).

| Script | What it computes | Paper |
|---|---|---|
| `v7/model.py` | shared definitions: mass ratios, labels $r,s$, Yukawa-type matrices, mixing, observables, $\chi^2$, NuFIT 6.0 input table | §2.4–2.5, §4.1 |
| `v7/selfconsistent.py` | the B point; $\theta_{\rm rel},\theta_L,\theta_\nu,w_L$; 8 observables, pulls, $\chi^2_8$, $P$; $J_{\rm lep}$; A–E relation residuals (A 0.0006%, B 0.20%, C 0.037%, D 0.22%, E 0.28%); $\delta$ pulls for the four variants; mass-ratio robustness scan | §3.2–3.4, §4.1, §4.3, §6.7, §7.1 |
| `v7/scan_512.py` | 512 direction-label configurations at the locked point; acceptable family under $\max|{\rm pull}_7|\le3$: **4 configurations**, $\delta\in[0.9862\pi,1.0138\pi]$, $\max|\sin\delta|=0.0433$, $\chi^2_7=4.3417$ | §6.4, §6.5 |
| `v7/scan_13824.py` | 27 rank assignments × 512 labels = 13824 configurations: coarse scan at $w=(0.453010,0.057692)$, then a two-parameter Nelder–Mead fit of $(w_2,w_3)$ for each candidate with $\chi^2\le10$. Results: coarse optimum 4.3528; **fine optimum 4.3102** at $w=(0.452790,0.057608)$ (locked structure + mirror); acceptable family 4; locked B point 4.3424; $4/13824=2.9\times10^{-4}$ (two-sided $z=3.62$, heuristic only) | §3.5, §4.1 |
| `v7/inverse_closure.py` | §6.8 recomputation: candidate widths $w=(1,0.45,0.05)$ substituted literally give $\chi^2_7=664.7$; locked labels + locked continuous parameters give 4.3424; a five-parameter independent fit (multi-start) has two local minima: $\chi^2_8=1.8575$ (near the old values) and $\chi^2_8=1.8103$ (deeper, 4–9% from the locked point) | §6.8 |

### What changed on 2026-12-18 (relative to v5.0 / old inputs)

- **Inputs**: NuFIT 6.0 IC19 (listed above) replaces the old PMNS inputs. Eight-item $\chi^2=4.34$, $P=0.825$ (was 2.85, 0.943).
- **13824 rescan**: old 2.8539 → new fine optimum **4.3102** ($w=(0.45279,0.057608)$); 4 acceptable configurations; 4/13824 (z=3.62) unchanged.
- **§6.8 closure test withdrawn**: the old-input "closure test" ($\chi^2\approx2.3$; optimizer returning to the locked region at the percent level) does not hold with NuFIT 6.0 inputs. The candidate semantics is only a heuristic interpretation of Setting 2. See `v7/inverse_closure.py`.
- **§4.2 variant numbers A–D/F removed** from the manuscript: the generating script was not archived and the numbers could not be recomputed; only the qualitative failure modes remain. Those numbers are not reproducible from this repository.
- **AI use**: the manuscript states "This paper was written with the assistance of DeepSeek AI."

## Archive: v5.0 scripts (old inputs; historical)

These are the scripts of the v5.0 record, left intact (all paths below are relative to `archive_v5/`). Section numbers in the table below refer to the v5.0 manuscript; they do not describe the current one.

| Script | What it computes | v5.0 reference |
|---|---|---|
| `archive_v5/phaseQ15.py` | δ_CP extraction-convention test (atan2 vs asin) | §2.5 |
| `archive_v5/phaseQ16.py` | Eight-observable recomputation under the atan2 convention (old parameter point) | §4.1 |
| `archive_v5/phaseQ17.py` | ±1 label-family δ spectrum (512 configurations → π conservation) | §6.4 |
| `archive_v5/phaseQ18.py` | I-axis candidate relations, round 2 (R6–R11) — negative results | §6.7 |
| `archive_v5/phaseQ19.py` | ρ fixed-point self-consistency test (T-F1/T-F2) | §6.5, §3.3 |
| `archive_v5/phaseQ20.py` | Remaining-slot tests (w_L, θ_ν, w₂=8w₃) | §3.3 |
| `archive_v5/phaseQ21.py` | θ_ν second-round candidates (C1–C5) | §3.3 |
| `archive_v5/phaseQ22.py` | Width-slot final tests (W1–W4) | §3.4 |
| `archive_v5/phaseQ23.py` | Last two-parameter triple test (T-P1/T-P2/T-P3) | §3.6 |
| `archive_v5/phaseQ24.py` | Width combination derivation search — negative results | §6.2 |
| `archive_v5/phaseQ25.py` | Discrete-structure rescan (27×512 = 13824 configurations), old inputs | §3.5 |
| `archive_v5/phaseQ26.py` | Anchoring extremum test (T-A1/T-A2) | §6.6 |
| `archive_v5/phaseQ27.py` | I extremum test (T-I4a/T-I4b) | §6.7 |
| `archive_v5/phaseQ28.py` | I channel-convention test (T-I5a/b/c) | §6.7 |
| `archive_v5/phaseQ29.py` | θ_L vs I(uniform)(CKM) test (v5.0 capacity framing) | §3.4, Eq. (12d) |
| `archive_v5/phaseQ30.py` | Second channel equation, candidates S1/S2/S3 (capacity framing) | §3.4, Eq. (12e) |
| `archive_v5/phaseQ31.py` | Derivation-precision audit: BA recomputation — **known bug** (missing Σ P ln P); corrected in `archive_v5/phaseT1_ba_corrected.py` | §3.4, §6.7 |
| `archive_v5/phaseQ32.py` | Second channel equation, round 2 (left side is I(uniform), not capacity) | §3.4, Eq. (12e) |
| `archive_v5/phaseQ33.py` | Mass-ratio combination search (division-of-labour theorem (ii) final test) | §6.2 |
| `archive_v5/phaseT1_ba_corrected.py` | Corrected Blahut–Arimoto (adds Σ P ln P); reproduces old BA = I(uniform) and true capacities 0.9606/0.2974 | T1 registration |

## Key conventions

- **δ_CP is always extracted with `atan2` (full circle)**; the `arcsin` branch would read the π branch as the 0 branch (archive `archive_v5/phaseQ15.py` / `archive_v5/phaseQ16.py` document the correction).
- **Channel capacity is always computed with the Blahut–Arimoto algorithm** in the archive (convergence provable; tolerance 1e-10/1e-12); `archive_v5/phaseT1_ba_corrected.py` supersedes the buggy `archive_v5/phaseQ31.py`.
- **χ²_7** is the weighted sum of the seven items excluding δ_CP; **χ²_8** includes δ_CP.
- Asymmetric experimental errors are averaged into a symmetric 1σ.
- Negative-result scripts in the archive are kept for the honest record.

## License

This repository is licensed under CC BY-NC-ND 4.0 (Attribution-NonCommercial-NoDerivatives). Commercial use requires written permission from the author. See [LICENSE](LICENSE).

---

## 中文说明

本仓库只放**脚本**，不放论文（论文另行存档）。当前稿（2026-12-18）的数字由 **`v7/`** 目录下的脚本生成：

- `v7/selfconsistent.py`：B 自洽点（ρ=1.202336683719、w=(1,0.4529,0.0576)、θ_L=0.958945263551、θ_ν=0.897135292185）；8 项观测量、pulls、χ²₈=4.3424、P=0.8250；J_lep；A–E 残差（A 0.0006%、B 0.20%、C 0.037%、D 0.22%、E 0.28%）；δ 四变体 pulls；质量比稳健性。
- `v7/scan_512.py`：512 标签配置扫描（NuFIT 6.0 输入）：4 个可接受配置，δ∈[0.9862π,1.0138π]，max|sinδ|=0.0433，χ²₇=4.3417。
- `v7/scan_13824.py`：13824 重扫：粗扫 4.3528；精扫最优 4.3102（w=(0.452790,0.057608)）；可接受族 4 个；锁定 B 点 4.3424；4/13824（z=3.62）。
- `v7/inverse_closure.py`：§6.8 复算（旧“闭合检验”已撤回；候选 w 字面代入 χ²₇=664.7；五参数独立拟合两盆地 1.8575 / 1.8103）。

`archive_v5/` 下的 `archive_v5/phaseQ15.py`–`archive_v5/phaseQ33.py` 与 `archive_v5/phaseT1_ba_corrected.py` 是 **v5.0 旧输入的存档**，只复现 v5.0 的数，**不能**复现当前稿的数字（旧的 phaseQ16 用的是旧参数点与旧 OBS）。旧的 §4.2 变体 A–D/F 数值已从论文删除（生成脚本未存档、无法复算），本仓库也没有它们。

运行环境：`v7/` 仅需 NumPy；存档脚本需要 SciPy。运行方式：在仓库根目录 `python v7/selfconsistent.py` 等。

许可：CC BY-NC-ND 4.0。
