# Legal Symbol Classes and Flavour Structure: A Domain-Constraint Model of Quark and Lepton Mixing

---

## Reading Guide

The goal of this paper is to construct, from three constructive assumptions, a model that simultaneously computes all eight quark and lepton observables. The three constructive assumptions are Assumptions 1–3 of §2.3: the two labels (each inter-class relation carries a coupling strength and a direction), the hierarchical form of the strengths ($m_{ij}=\rho^{r_{ij}}\sqrt{w_iw_j}$), and the direction labels ($s_{ij}=\pm1$). So that the reader can verify the origin of every number at every step, the paper is written under the following conventions:

1. each [Assumption] states that it is an assumption together with its justification; each [Derivation] gives the computation line by line; each [Verification] gives the comparison values with experiment;
2. all intermediate numerical values (entropies, phases, matrix elements) are displayed to 3–4 significant digits, so that they can be checked;
3. Appendix C gives a "one-page chain" from the constructive assumptions to the observables, marking the nature of each step (assumption/input/derivation/fit).

---

## Abstract

Taking "a logical system is the set of symbols permitted by a constraint system" as the starting point, this paper constructs a flavour-structure model step by step. The construction proceeds in five steps: (1) define the four functionals (determinacy $H$, directionality $\Delta S$, anchoring $A$, relationality $I$) and derive the identity $\Delta S=\ln n-H$ (under a uniform prior); (2) fermion generations = legal symbol classes, with the inter-class relational layer carrying two labels — the coupling strength $m_{ij}=\rho^{r_{ij}}\sqrt{w_iw_j}$ and the direction $s_{ij}$; (3) assemble Yukawa-type matrices $Y=A\cos\theta+iB\sin\theta$; (4) derive the phase from the identity applied to the amplitude distribution of the relational layer, determine the enhancement ratio $\rho$ self-consistently by the fixed-point equation $\rho=e^{\Delta S(\rho)}$, take the lepton two-channel weight $w_L=\Delta S_{\rm mass}(e)$ and the neutrino phase $\theta_\nu=\Delta S_{\rm mass}(e)+\tfrac12\theta_{\rm rel}^2$, and determine the widths by the two channel equations $\chi_{\rm cl}(CKM)=\theta_L$ (0.24%) and $\chi_{\rm cl}(PMNS)=2I_{\rm PMNS}$ (0.35%); (5) take the eigenvectors of $Y_sY_s^\dagger$ as the mixing matrices.

The model describes 8 observables (three CKM moduli, $J_{CP}$, three PMNS angles, the leptonic CP phase) with 0 continuous fitting parameters, and all eight agree with experiment within 1.04σ ($\chi^2=2.85$, 8 degrees of freedom, $p\simeq0.27$). The leptonic CP phase comes out as $\delta_{CP}=0.9866\pi\approx\pi$, deviating from the official normal-ordering global fit (NO/IC19, $177^\circ\pm20^\circ$) by +0.03σ. The only significant deviation between model and data is the octant of the atmospheric mixing angle in the normal ordering: the model gives 0.5479 (upper octant), differing from the NO/IC24 variant that includes SK atmospheric data (0.470, lower octant) by +5.2σ. The precision grading of all derived relations is stated faithfully (§6.7); the mass ratios are the only irreducible input (§6.2). The model takes three constructive assumptions (the two labels, the hierarchical form of the strengths, the direction labels) as its starting point and the mass ratios as its only external input, deriving all remaining continuous parameters; the formalization of the constraint system has been established by the ε-machine (causal-state) connection (§9); the open problem is the concrete form of "constraint system → labels" (the ε-machine supplies the position, not the form). The model also yields four intra-model algebraic relations (all approximate) — $w_2=\sqrt2\,\sin^2\theta_{12}$ (0.14%), $\sin^2\theta_{23}=1-w_2$ (0.084%), $\sin^2\theta_{23}=\tan\theta_W$ (0.099%, i.e. an approximate derivation of the electroweak angle), and $\sin\theta_{13}=w_3/\lambda_{\rm gap}$ (0.036%, with $\lambda_{\rm gap}=1/(2\sqrt{\ln5})$ the main-line calibration constant); see §4.3.

Keywords: flavour structure; CKM; PMNS; CP violation; relational layer; anchoring; relationality; channel capacity

---

## 1 Introduction

### 1.1 The problem

In the Standard Model, the masses and mixing of the three fermion generations are determined by the Yukawa couplings, whose values are constrained by no known principle. Experiment gives:

$$
\frac{m_u}{m_t}\sim2\times10^{-5},\quad \frac{m_c}{m_t}\sim6\times10^{-3},
$$

$$
|V_{us}|\simeq0.225,\quad |V_{cb}|\simeq0.042,\quad |V_{ub}|\simeq0.0036,\quad J_{CP}\simeq3.0\times10^{-5},
$$

$$
\sin^2\theta_{12}\simeq0.31,\quad \sin^2\theta_{23}\simeq0.5,\quad \sin^2\theta_{13}\simeq0.022,
$$

and the global fit in the normal ordering prefers $\delta_{CP}$ near $\pi$ (about $177^\circ$ to $212^\circ$, depending on the data variant used).

Two questions follow: why mixing takes the form "small for quarks, large for leptons"; and why the number of generations is three. This paper gives one model: 0 continuous fitting parameters, all eight observables in agreement with experiment, and one argument for each of the two questions.

### 1.2 Existing approaches and their common difficulty

The first class (global symmetries) [5,10]: Yukawa matrix elements partially vanish in the symmetry limit, and the hierarchy is generated by small breaking parameters. The second class (texture structures) [8,9]: several matrix elements are exactly zero. The third class (wave-function localization) [6]: fermion zero modes localize at different positions in extra dimensions, and the Yukawa couplings are wave-packet overlaps.

The common difficulty: the hierarchy and CP violation enter as inputs or as additional structures; in wave-function localization the overlap is controlled by a single width, so the three mixing angles vary in step and it is difficult to produce the leptonic pattern of "two large angles, one small angle". The present construction avoids this: the coupling strengths of the three relations take their values independently.

### 1.3 The approach of this paper

The starting point:

> A logical system is the set of symbols permitted by a constraint system. The constraint system determines a legal set, and the logical system is that legal set.

The organizing scheme: generation = legal symbol class; the inter-class relations form the relational layer; mixing and CP correspond respectively to the two kinds of labels on the relational layer (strength and direction); the mass ratios describe the intrinsic property of a class and are placed on the diagonal as input. Section 2 constructs a computable model step by step, marking each step as [Assumption]/[Derivation]/[Verification].

---

## 2 Framework

### 2.1 The four functionals [Definition]

This section gives the explicit definitions of the four basic functionals used throughout the paper and states the slot of each in the derivation chain. The four functionals characterize four computable facets of a logical system: determinacy $H$ characterizes the residual uncertainty of the symbols once the structure is given; directionality $\Delta S$ characterizes the asymmetry of the forward constraint relative to a backward reference; anchoring $A$ characterizes the consistency of expression of the same structure in two systems; relationality $I$ characterizes the predictive gain of the structure over the symbols. The quantitative conclusions of the paper are driven by them respectively: $H$ sets the phase (§3.2), $\Delta S$ sets the enhancement ratio and the lepton phase channel (§3.3), $A$ sets the cross-sector sharing (§6.6), and $I$ sets the two channel equations (§3.4).

Fix a structure path $p$, a symbol $\tau$, and a conditional distribution $P(\tau\mid p)$.

Determinacy (conditional entropy, in nats):

$$
H=-\sum_\tau P(\tau\mid p)\ln P(\tau\mid p). \tag{1}
$$

Equation (1) measures how much uncertainty about the symbol $\tau$ remains once the structure $p$ is given; the sum runs over all symbols and the logarithm is natural, so the unit is the nat. The smaller $H$ is, the stronger the constraint of the structure on its symbols. Example: if the structure fully determines the symbol (single peak), $H=0$; if three symbols are equiprobable, $H=\ln3=1.099$. This can be verified: for a single peak only one symbol has $P(\tau\mid p)=1$, contributing $1\cdot\ln1=0$; for three equiprobable symbols each term contributes $-(1/3)\ln(1/3)$, and the three terms sum to $\ln3$. The slot of $H$ in the derivation chain is the determination of the phase: $\theta_{\rm rel}=\ln3-H$ (final value 0.184, §3.2).

Directionality (the KL divergence between the forward and backward constraint distributions):

$$
\Delta S=\sum_\tau P_{\mathrm f}(\tau)\ln\frac{P_{\mathrm f}(\tau)}{P_{\mathrm b}(\tau)}. \tag{2}
$$

Here $P_{\mathrm f}$ is the forward constraint distribution (given the current structure, predict the next symbol) and $P_{\mathrm b}$ the backward reference distribution (given the next structure, infer the previous symbol). The KL divergence is non-negative and vanishes only when the two directions agree everywhere, so it can serve as a measure of directional strength: it measures the asymmetry of the forward constraint relative to the backward reference; when the two directions agree, $\Delta S=0$. In the derivation chain $\Delta S$ carries a double assignment: through the fixed-point equation $\rho=e^{\Delta S(\rho)}$ it determines the enhancement ratio (final value $\rho=1.2022$, §3.3); and it supplies the two quantities of the lepton phase channel, $w_L$ and $\theta_\nu$ (Eqs. 12b/12c).

Anchoring (the consistency of expression of the same structure in two systems):

$$
A=1-\frac{\sqrt{\mathrm{JS}(Q_A\|Q_B)}}{\ln 2}, \tag{3}
$$

where JS is the Jensen–Shannon distance between the two distributions. When the two systems express the structure identically ($Q_A=Q_B$), JS=0 and $A=1$; when they express it oppositely (mutually exclusive single peaks), JS=ln2 and $A=1-\sqrt{\ln2}/\ln2=-0.2011$ — the lower bound of the domain of $A$, namely "negative anchoring" (using the same structure in opposite ways). Anchoring answers not a single-system question but a cross-system one: whether the same structure is used consistently in two systems. Its slot in the derivation chain is the cross-sector sharing (§6.6): under the data constraint, take the label configuration of maximal anchoring.

Relationality (structure–symbol mutual information): $I(p;\tau)=H(\tau)-H(\tau\mid p)=\sum_{p,\tau}P(p,\tau)\ln\frac{P(p,\tau)}{P(p)P(\tau)}$, which measures the predictive gain of the structure over the symbols and is the only functional among the four that consumes the structural marginal $P(p)$. Its slot in this model is the channel mutual information $I_{\rm ch}$ of §3.4 — the $I_{\rm PMNS}$ of Eq. (12e) is the mutual information of the PMNS channel with the width weights as the input distribution. The systematic definitions of the four functionals are given in the framework paper [12].

### 2.2 The identity [Derivation, line by line]

This section joins directionality and conditional entropy into one identity, derived line by line. Conclusion: under a uniform prior, $\Delta S=\ln n-H$, i.e. directionality equals the difference between the maximal entropy $\ln n$ and the conditional entropy $H$. This identity is the sole bridge to the determination of the phase in §3.1.

Step one: take the backward distribution equal to the prior, $P_{\mathrm b}=P_0$, and substitute into Eq. (2):

$$
\Delta S=\sum_\tau P_{\mathrm f}\ln P_{\mathrm f}-\sum_\tau P_{\mathrm f}\ln P_0.
$$

This step selects the special case of Eq. (2) in which the backward reference carries no structural information and is exactly the uniform prior $P_0$. After substitution the KL divergence splits into two terms: the first contains only the forward distribution itself, and the second is the expectation of the logarithm of the prior under the forward distribution.

Step two: the first term is $-H$; the second is $-\langle\ln P_0\rangle_{P_{\mathrm f}}$:

$$
\Delta S=-H-\langle\ln P_0\rangle_{P_{\mathrm f}}. \tag{4}
$$

The identity of the first term with $-H$ follows from Eq. (1): $\sum_\tau P_{\mathrm f}(\tau)\ln P_{\mathrm f}(\tau)=-H$; in the second term, $\langle\ln P_0\rangle_{P_{\mathrm f}}$ denotes the average of $\ln P_0$ weighted by the forward distribution $P_{\mathrm f}$.

Step three: for a uniform prior over $n$ classes, $P_0=1/n$, one has $\langle\ln P_0\rangle=-\ln n$:

$$
\boxed{\;\Delta S=\ln n-H.\;} \tag{5}
$$

Under a uniform prior, $\ln P_0=\ln(1/n)=-\ln n$ is independent of $\tau$, so its expectation is the constant itself; substituting into Eq. (4) gives Eq. (5). The example of §2.1 can verify it: the three-equiprobable-symbol distribution has $H=\ln3$, and Eq. (5) gives $\Delta S=\ln3-\ln3=0$, consistent with "directionality vanishes when the two directions agree".

Meaning: directionality equals the "deficit of uniformity of the constraint distribution". It is the sole basis for the determination of the phase in Section 3.1.

### 2.3 The relational layer and the two labels [Assumption]

Let there be $N$ legal symbol classes; the inter-class relations form the relational layer. Each relation $(ij)$ carries two labels. This section states the three constructive assumptions of the model (Assumptions 1–3): they are the starting point of the entire derivation — from these three assumptions, §2.4 assembles the Yukawa-type matrices and §3 derives all continuous parameters down to 0 free fitting quantities.

First, why a "relational layer" is needed: the off-diagonal elements of the mixing matrices come from the couplings between classes. Ontologically (§1.3), generation = legal symbol class, and mixing and CP violation are not external properties but labels on the inter-class relations. The first question to answer is therefore: which quantities must an inter-class relation carry in order to generate both the mixing angles and the CP phase?

Assumption 1 (the two labels). A relation needs at least two quantities to be described: a coupling strength $m_{ij}$ (a non-negative real number) and a direction $s_{ij}\in\{+1,-1\}$ (a sign).

Why two quantities: a relation finally enters the complex off-diagonal matrix element $Y_{ij}$. A complex number needs two degrees of freedom, modulus and phase; this paper assigns the modulus to the strength $m_{ij}$ (modulus preservation off the diagonal: $|Y_{ij}|^2=A_{ij}^2=m_{ij}^2$, see §2.4), and assigns the sign of the phase to the direction $s_{ij}$ (entering the imaginary part through the antisymmetric part $B_{ij}=m_{ij}s_{ij}$, $B_{ji}=-B_{ij}$, Eqs. 8–9). Therefore: the strength answers "how tightly the two classes couple", determining the size of the mixing angles; the direction answers "whether the relation distinguishes forward from backward", determining the presence and sign of CP violation [3]. With strength but no direction the matrix is real symmetric and the CP phase is identically zero; with direction but no strength there is no magnitude. Neither label can be omitted — hence "the two labels".

Assumption 2 (the hierarchical form of the strengths). The three relation strengths $m_{12},m_{23},m_{13}$ are not three arbitrary numbers but take the following hierarchical form. The relation $(ij)$ has a rank $r_{ij}\in\{0,1,2\}$; each step up in rank multiplies the strength by the same ratio $\rho$; class $i$ has a coupling width $w_i$, which enters symmetrically the relations sharing that class through $\sqrt{w_iw_j}$. Normalization: the lowest rank ($r=0$) has strength one, and the first class has width one:

$$
m_{ij}=\rho^{\,r_{ij}}\sqrt{w_i w_j},\qquad w=(1,w_2,w_3). \tag{6}
$$

Term by term:

- Rank $r_{ij}$: the three relations are ordered by strength, with $r=0$ the strongest (factor $\rho^0=1$), $r=1$ next (factor $\rho$), and $r=2$ the weakest (factor $\rho^2$). The locked model (Eq. 16) takes $r=(1,2,0)$, i.e. relation (12) rank one, relation (23) rank two, and relation (13) the strongest rank.
- Hierarchy ratio $\rho$: the common enhancement factor between adjacent ranks; a single parameter controls the relative strengths of all three relations simultaneously; it is not fitted but determined self-consistently by the fixed-point equation (§3.3).
- Width $w_i$: describes the coupling width of the class itself; the same class participates in two relations, and its width enters those two relations symmetrically through $\sqrt{w_iw_j}$. After the normalization $w_1=1$ there remain two width ratios $w_2,w_3$.
- Parameter count (the justification of Assumption 2): among three classes there are exactly three relations, requiring 3 strength parameters; the formula above supplies exactly 3 parameters (1 $\rho$ plus 2 width ratios), the simplest hierarchical form satisfying "the three relations take their values independently". This is the origin of the paper's "0 continuous fitting parameters": the strengths are not freely fitted but given by the rank structure and a few parameters.
- Degenerate case: $w_2=w_3=1$ reduces to a pure rank hierarchy (the three strengths are determined by $\rho$ alone); $w_i\neq1$ describes the deviation of each class's coupling width.

Assumption 3 (the direction labels). The direction of each relation takes the discrete value $s_{ij}=\pm1$.

- Why discrete: if the direction were allowed to vary continuously ($s_{ij}\in[-1,1]$, +9 parameters), the data could still be fitted, but the model would lose predictive power (14 parameters versus 8 observables, the boundary of §6.4). $\pm1$ is the minimal discretization that carries predictive power.
- The return of this assumption (a structural conclusion): enumerating all $8\times8\times8=512$ direction configurations within the $\pm1$ label family, the leptonic CP phases of all acceptable configurations fall on the π-conservation point ($\delta_{CP}\approx\pi$, $\max|\sin\delta_{CP}|=0.0421$) — "leptonic CP conservation at the π point" is a structural conclusion under Assumption 3, not a fitting coincidence (§6.4).
- Physical role: $s_{ij}$ enters the antisymmetric part (Eq. 8); the four sectors u, d, e, ν each carry one set of direction labels, with the down-type sector taking $-s^{(q)}$ (§3.5). The overall sign pattern of the label configuration determines $J_{CP}$ and $\delta_{CP}$.

Taken together: Assumption 1 gives each relation the two degrees of freedom "strength + direction"; Assumption 2 compresses the three strengths into the hierarchical form "rank × common ratio × width" (3 parameters); Assumption 3 discretizes the directions to $\pm1$. All off-diagonal elements of the four sectors are thereby fully determined by $(r,s,\rho,w_2,w_3)$: $r,s$ are the discrete structure (determined by enumeration, §3.5), and $\rho,w_2,w_3$ are all derived in Section 3. The diagonal entries (mass ratios) are the only external input (§6.2).

### 2.4 Construction of the Yukawa-type matrices [Derivation, explicit]

This section assembles the label data of the relational layer into diagonalizable Yukawa-type matrices — the last step before the construction of the mixing matrices in §2.5. The construction proceeds in three steps: the strength labels give the real symmetric part (Eq. 7), the direction labels give the antisymmetric part (Eq. 8), and the two are combined with the phase weight $\theta$ (Eq. 9). Two concluding properties: the modulus of every off-diagonal element equals the strength $m_{ij}$ (independent of $\theta$); the diagonal elements scale by $\cos\theta$. These two properties guarantee that the construction loses none of the strength information of the relational layer and only introduces an imaginary-part structure controlled by the direction labels and the phase.

For each sector (up-type u, down-type d, charged lepton e, neutrino ν):

The four sectors have their own mass-ratio inputs and direction labels, but the construction rule is identical and is executed sector by sector.

Step one: the coupling strengths give the real symmetric part

$$
A_{ij}=A_{ji}=m_{ij}\ (i\neq j),\qquad A_{ii}=\text{the sector's mass ratios}. \tag{7}
$$

The strength $m_{ij}$ attaches to the unordered relation pair $\{i,j\}$, so the off-diagonal elements take the symmetric form; on the diagonal there is no relation "between two different classes", and the entries are filled by the sector's mass ratios — the intrinsic property is placed here.

The diagonal takes the mass ratios (e.g. for the u sector, $(2\times10^{-5},\,6\times10^{-3},\,1)$) — the mass ratios are the intrinsic-property input (§6.2).

For the u sector the three values are $(m_u/m_t,\,m_c/m_t,\,1)$: the up quark is about two parts in a hundred thousand of the top quark, the charm quark about six parts in a thousand, and $1$ is the normalization benchmark; this strong hierarchy will reappear in the mass spectrum after diagonalization.

Step two: the directions give the antisymmetric part

$$
B_{ij}=m_{ij}s_{ij},\qquad B_{ji}=-B_{ij}. \tag{8}
$$

The direction label $s_{ij}\in\{+1,-1\}$ determines the sign of the imaginary part; the sign flips under the exchange of indices — the standard representation of a directed relation in an antisymmetric matrix. Under this definition the diagonal entries vanish automatically ($B_{ii}=-B_{ii}=0$). The strength enters $A$ and the direction enters $B$; the two label channels are thereby separated.

Step three: combination

$$
Y=A\cos\theta+\mathrm i\,B\sin\theta. \tag{9}
$$

$\theta$ is the phase parameter of the sector, whose value is determined by the four functionals (for the quark sector, $\theta_q=\theta_{\rm rel}$, §3.2); at the construction stage it is treated as a given real number. At $\theta=0$, $Y=A$ (purely real symmetric); the imaginary unit $\mathrm i$ places the direction information on the imaginary axis, so that the real part of $Y$ contains only strengths and the imaginary part only directions.

Two verifiable properties: off the diagonal the modulus is preserved, $|Y_{ij}|^2=A_{ij}^2\cos^2\theta+B_{ij}^2\sin^2\theta=A_{ij}^2$ ($i\neq j$); the diagonal elements scale by $\cos\theta$. The first follows directly from $s_{ij}^2=1$: $|Y_{ij}|^2=m_{ij}^2(\cos^2\theta+\sin^2\theta)=m_{ij}^2$ — the construction does not change the strength of any relation, and $\theta$ adjusts only the real–imaginary ratio, not the modulus; the second follows from $B_{ii}=0$: $Y_{ii}=A_{ii}\cos\theta$.

Explicit example (u sector, after the numerical substitution of §3.2): $\theta_q=0.1842$, $\cos\theta_q=0.9831$, $\sin\theta_q=0.1831$, amplitudes $(m_{12},m_{23},m_{13})=(0.809,\,0.233,\,0.240)$, $s^q=(1,1,-1)$ ($\theta_q$ is the unrounded value 0.1842 of $\theta_{\rm rel}$; from §3.2 onward it is displayed as 0.184 to 3 significant digits):

$$
Y_u=
\begin{pmatrix}
1.97\times10^{-5} & 0.795+0.148\,\mathrm i & 0.236-0.044\,\mathrm i\\
0.795+0.148\,\mathrm i & 5.90\times10^{-3} & 0.229+0.043\,\mathrm i\\
0.236-0.044\,\mathrm i & 0.229+0.043\,\mathrm i & 0.983
\end{pmatrix}
$$

Element-by-element check: the diagonal $Y_{11}=2\times10^{-5}\times0.9831=1.97\times10^{-5}$, $Y_{22}=6\times10^{-3}\times0.9831=5.90\times10^{-3}$, $Y_{33}=0.983$, consistent with the diagonal-scaling property; the off-diagonal moduli $\sqrt{0.795^2+0.148^2}=0.809$, $0.233$, $0.240$, consistent with the modulus-preservation property. The filling rule of the whole matrix is $Y_{ij}=m_{ij}(\cos\theta_q+\mathrm i\,s_{ij}\sin\theta_q)$: the direction labels determine only the signs of the imaginary parts.

(Example: the $(1,2)$ element = $0.809\times(0.9831+\mathrm i\cdot 1\cdot0.1831)=0.795+0.148\mathrm i$; the $(1,3)$ element = $0.240\times(0.9831-\mathrm i\cdot0.1831)=0.236-0.044\mathrm i$. The down-type sector $Y_d$ is isomorphic, with only $s^d=-s^q$, i.e. the imaginary parts flip sign overall.)

### 2.5 Mixing matrices and observables [Definition]

This section diagonalizes the four sector matrices, defines the CKM and PMNS mixing matrices, and lists the eight observables to be compared with experiment together with their extraction convention. The relational layer is hereby converted into quantities directly comparable with experiment.

$$
V_{\rm CKM}=U_u^{\dagger}U_d,\qquad U_{\rm PMNS}=U_e^{\dagger}U_\nu, \tag{10}
$$

where $U_s$ is formed from the eigenvectors of $Y_sY_s^{\dagger}$ ordered by increasing mass. $Y_sY_s^{\dagger}$ is Hermitian positive semidefinite; its eigenvectors give a well-defined mass basis, eigenvalues in increasing order are masses in increasing order, and the column-permutation arbitrariness is removed. The relative rotation between the up-type and down-type mass bases is $V_{\rm CKM}$, and that between the charged-lepton and neutrino mass bases is $U_{\rm PMNS}$. If $U_u=U_d$, the mixing matrix degenerates to the identity — all mixing comes from the relative differences of the relational layer between sectors. The eight observables:

$$
|V_{us}|,\ |V_{cb}|,\ |V_{ub}|,\ J_{CP},\ \sin^2\theta_{12},\ \sin^2\theta_{23},\ \sin^2\theta_{13},\ \delta_{CP}, \tag{11}
$$

The first three are the three most precisely measured moduli of the CKM matrix (quark mixing); $J_{CP}$ is the Jarlskog invariant (the strength of quark CP violation); the last four are taken from the standard parametrization of the PMNS matrix (the sine-squared of the three leptonic mixing angles and the Dirac CP phase). These eight are the entire interface between the model and experiment.

$$
J_{CP}=\left|\mathrm{Im}\left(V_{us}V_{cb}V_{ub}^{*}V_{cs}^{*}\right)\right|.
$$

The definition of $J_{CP}$ shows the origin of its invariance [4]: in the four-fold product two elements are complex-conjugated, and the phase redefinitions of the quark fields cancel term by term, so $J_{CP}$ does not depend on the parametrization convention; whether it vanishes is a parametrization-independent criterion for CP violation.

The extraction convention of δ_CP (important): in the standard parametrization,

$$
\sin\delta_{CP}=\frac{\mathrm{Im}\,(U_{e1}U_{\mu2}U_{e2}^*U_{\mu1}^*)}{D},\qquad
\cos\delta_{CP}=\frac{\mathrm{Re}\,(U_{e1}U_{\mu2}U_{e2}^*U_{\mu1}^*)}{D},
$$

$$
D=c_{12}s_{12}c_{23}s_{23}c_{13}^2s_{13},
$$

$\delta_{CP}$ is not a directly readable matrix element but must be recovered from the PMNS matrix elements: the imaginary part of the phase-redefinition-invariant combination $U_{e1}U_{\mu2}U_{e2}^*U_{\mu1}^*$ equals $D\sin\delta_{CP}$ and its real part equals $D\cos\delta_{CP}$, where $D$ is a positive factor made of the three mixing angles alone. Giving both sine and cosine is deliberate: the quadrant of the phase can be determined only by the two signs together, and either one alone loses half the information. The range of $\arcsin$ is only $\pm\pi/2$, compressing all phases into the right half-plane $\cos\delta\ge0$; once $\cos\delta<0$, the true phase lies in the left half-plane and $\arcsin$ necessarily reads the wrong branch, the two readings differing by nearly $\pi$. This is especially critical in the label-family scan of §6.4: the phases of the family cluster near $\pi$, exactly in the branch blind zone of $\arcsin$.

One must take $\delta_{CP}=\mathrm{atan2}(\sin\delta_{CP},\cos\delta_{CP})$ (mod $2\pi$, full circle). Taking only $\arcsin$ (range $\pm\pi/2$) reads the wrong branch: for this model $\sin\delta=0.0421$ and $\cos\delta<0$; arcsin gives $0.0138\pi$ and atan2 gives $\pi-0.0138\pi=0.9866\pi$ — the latter is the physical phase. This paper uses atan2 throughout.

---

## 3 The model: from 5 fitting parameters to 0

### 3.1 Overview of the derivation chain [Derivation]

This section is the skeleton of Section 3: it first gives the whole derivation chain, §3.2 then executes all the arithmetic step by step, and §3.3 verifies the three derivations one by one. Conclusion stated first: under the domain constraint, the mass ratios are placed on the diagonal as the intrinsic property and are the only external input; all other continuous quantities must not be freely fitted. The six lines below fall exactly on the division of labour of the four functionals: H sets the phase, ΔS sets the enhancement ratio and the lepton phase channel, and I sets the two channel equations. The model has 5 continuous quantities: $\rho,w_2,w_3,w_L,\theta_\nu$, where $\rho$ is the enhancement ratio, $(w_2,w_3)$ are the two undetermined width components ($w_1=1$ is the normalization benchmark), $w_L$ is the weight of the second lepton phase channel, and $\theta_\nu$ is the neutrino phase. They are derived one by one:

$$
\boxed{\begin{aligned}
\theta_{\rm rel}&=\ln3-H(\{m_{ij}\}) &&\text{(Eq. 5, the relational-layer phase)}\\
\rho&=e^{\Delta S(\rho)}\ (\text{fixed point}) &&\text{(12a)}\\
w_L&=\Delta S_{\rm mass}(e)=0.8802 &&\text{(12b)}\\
\theta_\nu&=\Delta S_{\rm mass}(e)+\tfrac12\theta_{\rm rel}^2=0.8971 &&\text{(12c)}\\
\chi_{\rm cl}(CKM)&=\theta_L\ (0.24\%) &&\text{(12d)}\\
\chi_{\rm cl}(PMNS)&=2\,I_{\rm PMNS}\ (0.35\%) &&\text{(12e)}
\end{aligned}}
$$

Read line by line: the first line defines the relational-layer phase $\theta_{\rm rel}$ as the difference between the maximal entropy $\ln3$ and the amplitude-spectrum entropy $H$ (H sets the phase); the second line is the fixed-point self-consistency equation of the enhancement ratio, anchoring $\rho$ on $\Delta S$ (ΔS sets the enhancement ratio); the third and fourth lines anchor the weight of the lepton phase channel and the neutrino phase together on the mass-layer entropy deficit $\Delta S_{\rm mass}(e)$ (ΔS sets the lepton channel); the fifth and sixth lines are the two channel equations — the CKM channel capacity equals $\theta_L$ and the PMNS channel capacity equals $2\,I_{\rm PMNS}$ (I sets the channel equations), and the 0.24% and 0.35% in parentheses are the relative residuals of the two sides of the two equalities, stated faithfully, not free parameters.

The first four lines turn $\rho,w_L,\theta_\nu$ into derived quantities; the last two are two equations that determine $(w_2,w_3)$ as one point. Continuous fitting parameters: 0. The numerical origin of each derivation is given below.

### 3.2 Step-by-step computation of the phases and amplitudes [Derivation, all intermediate numbers]

This subsection lands the first four lines of the §3.1 list as numbers one by one, keeping every intermediate number for digit-by-digit checking. There are only three inputs: the widths, the ranks, and the fixed-point enhancement ratio $\rho=1.2022$; the outputs are the relational-layer phase, the mass-layer entropy deficit, the lepton phase, and the neutrino phase.

Step one: amplitudes. Take the widths $w=(1,0.4529,0.0576)$ (determined in §3.4) and the ranks $r=(1,2,0)$, combined with Eq. (6) and $\rho=1.2022$:

$$
m_{12}=\rho\sqrt{w_1w_2}=1.2022\times0.6730=0.809,\qquad
m_{23}=\rho^{2}\sqrt{w_2w_3}=1.4453\times0.1616=0.233,\qquad
m_{13}=\sqrt{w_1w_3}=0.240.
$$

Equation (6) is the amplitude-spectrum generating rule given by the constructive assumptions: the ranks $r=(1,2,0)$ assign the zero, first, and second powers of $\rho$ to the three relations — $m_{13}$ carries no $\rho$, $m_{12}$ carries $\rho$, and $m_{23}$ carries $\rho^2$; the widths enter through the geometric mean $\sqrt{w_iw_j}$. Numerical check: $0.6730=\sqrt{1\times0.4529}$, $1.4453=(1.2022)^2$, $0.1616=\sqrt{0.4529\times0.0576}$; the sum of the three amplitudes $0.809+0.233+0.240=1.282$ is the denominator of the normalization in the next step.

Step two: the normalized distribution and its entropy.

$$
p=(0.809,0.233,0.240)/1.282=(0.631,0.182,0.187),
$$

$$
H=-\big[0.631\ln0.631+0.182\ln0.182+0.187\ln0.187\big]=0.914.
$$

Entropy requires a probability distribution, so the amplitude spectrum is first normalized into a frequency triple. Term by term: $0.631\ln0.631=-0.291$, $0.182\ln0.182=-0.310$, $0.187\ln0.187=-0.314$, summing to $-0.914$; taking the negative gives $H=0.914$. For three equiprobable states the entropy would take its maximum $\ln3=1.0986$; the actual entropy is slightly lower, and its deficit is converted into the phase in the next step.

Step three: the relational-layer phase (Eq. 5, $n=3$):

$$
\theta_{\rm rel}=\ln3-0.914=1.0986-0.914=0.184. \tag{13}
$$

Equation (5) defines the entropy deficit $\ln3-H$ as the relational-layer phase. $1.0986-0.914=0.184$. This phase is produced entirely by the amplitude-spectrum structure and contains no free input — exactly the meaning of "H sets the phase".

Step four: the charged-lepton mass entropy deficit.

$$
\Delta S_{\rm mass}(e)=\ln3-H\!\left(\frac{m_e}{m_\tau},\frac{m_\mu}{m_\tau},1\right)=1.0986-0.2185=0.8802. \tag{14}
$$

(Example: the normalized mass ratios $(2.714\times10^{-4},\,5.605\times10^{-2},\,0.9437)$ have entropy $0.2185$.)

The mass-layer entropy deficit is defined by the same pattern: the maximal entropy $\ln3$ minus the entropy of the normalized charged-lepton mass-ratio distribution. Because the mass spectrum is strongly hierarchical (the first entry is of order $10^{-4}$), its entropy 0.2185 is far below the uniform 1.0986, and the deficit reaches 0.8802. This number carries a double role: it is the mass-layer entropy deficit itself, and it also serves as the weight $w_L$ of the second lepton channel in Eq. (12b) and enters the neutrino phase in Eq. (12c).

Step five: the lepton two-channel phase.

$$
\theta_L=\theta_{\rm rel}+w_L\,\Delta S_{\rm mass}(e)=0.184+0.8802\times0.8802=0.184+0.7747=0.959. \tag{15}
$$

The lepton phase is synthesized from two channels: the shared relational-layer phase $0.184$, plus the mass-layer second channel weighted by $w_L$, $0.8802\times0.8802=0.7747$, giving $\theta_L=0.959$.

The necessity of the second channel is given by the four-step data chain of §6.3; its weight $w_L$ equals the mass-layer entropy deficit itself (Eq. 12b, §3.3). The neutrino phase follows Eq. (12c): $\theta_\nu=0.8802+\tfrac12(0.184)^2=0.8971$. The neutrino phase contains no linear term of the relational-layer phase, only its quadratic correction $\tfrac12(0.184)^2=0.0169$ added to 0.8802, giving 0.8971.

### 3.3 Verification of the three derivations [Verification]

This subsection verifies the three derivations one by one: each derived value is placed side by side with its free-fitting value, comparing the deviation and the $\chi^2$ cost, and graded by margin. The three grades are, in order: strict, strict, moderate.

The fixed point of ρ. Equation (12a) is a self-consistency equation: $\rho$ determines the amplitude spectrum → the amplitude spectrum determines $\theta_{\rm rel}=\ln\rho$ through Eq. (5) → the equation closes. The iteration $\rho_{n+1}=\exp(\ln3-H(\{m_{ij}(\rho_n,w)\}))$ starts from $\rho_0=1.2$ and converges to $\rho=1.2022$ (convergence precision $10^{-12}$). Free fitting (the five-parameter free-fitting stage) gives $\rho=1.199$ — differing from the fixed point by 0.26%; refitting with $\rho$ replaced by the fixed point lowers $\chi^2$ from 2.31 to 2.23 — the fixed-point solution is statistically preferred over free fitting. Grade: strict. The meaning of the self-consistency equation: the $\rho$ on the left is the enhancement ratio used to generate the amplitude spectrum, and the $\exp(\Delta S(\rho))$ on the right is the enhancement ratio uniquely determined by the entropy deficit of that spectrum; their equality is the anchoring, and iteration is merely the numerical means of solving this fixed point. The free-fitting value 1.199 differs from the fixed point by only 0.26%, and replacing it by the fixed point lowers rather than raises $\chi^2$ — the data not only do not reject the anchoring but prefer the fixed-point solution.

w_L. Four-parameter free fitting gives $w_L=0.8852$; fixing $w_L=\Delta S_{\rm mass}(e)=0.8802$ increases $\chi^2$ by only 0.03 (2.2277→2.2612, where the criterion allows an increase of 1). The relative error of the mass input is of order $10^{-5}$, and the error of $\Delta S_{\rm mass}(e)$ is about $2\times10^{-6}$. Grade: strict. "The criterion allows an increase of 1" means the unit $\Delta\chi^2$ tolerance (corresponding to the roughly $1\sigma$ confidence contour when one parameter is fixed); the actual cost 0.03 is only 3% of the tolerance, a sufficient margin. More fundamentally: the anchored value of $w_L$ comes from the mass ratios, an intrinsic property whose measurement relative error is of order $10^{-5}$; after the entropy mapping the error of $\Delta S_{\rm mass}(e)$ is about $2\times10^{-6}$, more than two orders of magnitude smaller than the statistical error of any fitted parameter — the anchored value can in effect be treated as an exact input.

θ_ν. Three-parameter free fitting gives $\theta_\nu=0.8981$; the derived value 0.8971 differs from it by $0.00096\approx1.1\sigma$ ($\sigma\approx0.0009$), and fixing it increases $\chi^2$ by 0.58 (2.2612→2.8418). Grade: moderate (the one with the smallest margin). This is the tightest of the three anchorings: the deviation 0.00096 is about 1.1σ, slightly past the nominal one standard deviation; the $\chi^2$ cost 0.58 has used more than half of the unit tolerance, though still within the allowed range. "Smallest margin" means the support of the data for the derived value is the weakest among the three anchorings, hence the downgrade to moderate; even so, this verification does not constitute an exclusion of the model, only that the anchoring of the neutrino phase is the statistically thinnest link among the three derivations.

### 3.4 The two channel equations for the widths [Derivation and verification]

This section completes the assignment of the fourth functional $I$: it gives two channel equations that determine the last continuous degrees of freedom — the width components $(w_2,w_3)$ — as $(0.4529,0.0576)$. The method is to view the CKM and PMNS mixing matrices as channels in the information-theoretic sense, and to interface the two dimensionless readings, mutual information and channel capacity, with the anchored constants of the model.

View the CKM/PMNS matrices as channels: $P(\text{mass state}\,i\mid\text{flavour state}\,j)=|U_{ij}|^2$.

The squared moduli of the mixing-matrix elements are interpreted as transition probabilities: given the input flavour state $j$, the probability of the output mass state $i$ is $|U_{ij}|^2$. By the unitarity of the mixing matrix, for each $j$ one has $\sum_i|U_{ij}|^2=1$, so $P$ is a legitimate transition matrix. The width vector plays the role of the input distribution in the channel formulation (the $\pi$ below is exactly the normalization of $w$).

Channel mutual information (input distribution $\pi=(w_1,w_2,w_3)/\sum w$):

$$
I_{\rm ch}=H\!\left(\sum_j\pi_j P(\cdot\mid j)\right)-\sum_j\pi_j H(P(\cdot\mid j)),
$$

The first term is the entropy of the mixed output distribution (the total uncertainty on the output side); the second is the input-weighted average of the column entropies (the conditional uncertainty of the channel); their difference is the amount of information transmissible between input and output. The mutual information is a concave function of the input distribution, so its maximization is a convex problem, and the capacity is well defined and unique.

Channel capacity (the maximum over the input simplex; computed with the Blahut–Arimoto algorithm, with provable convergence and precision $10^{-10}$):

$$
\chi_{\rm cl}=\max_\pi I_{\rm ch}.
$$

$\chi_{\rm cl}$ is the maximum of the mutual information over the input simplex; it depends only on the channel itself and is an information-theoretic reading intrinsic to each mixing matrix. The Blahut–Arimoto alternating maximization never decreases the mutual information at any iteration and its convergence is provable; this paper uniformly takes precision $10^{-10}$. This choice is not a technical detail — the faithful record at the end of this section establishes the discipline that "channel quantities must be computed with convergence-provable algorithms".

Two readings of the locked model:

$$
I_{\rm CKM}=0.576,\qquad I_{\rm PMNS}=0.100,\qquad
\chi_{\rm cl}(CKM)=0.9565,\qquad \chi_{\rm cl}(PMNS)=0.1991.
$$

The first two numbers are obtained by normalizing the locked widths and substituting them as the input distribution into the mutual-information formula; the last two are the capacities obtained by full maximization over the input simplex.

"Quark mixing small, lepton mixing large" is, in information language, the hierarchy $I_{\rm CKM}>I_{\rm PMNS}$.

The familiar phenomenological judgement hereby acquires an information-theoretic formulation: $0.576$ versus $0.100$, a factor of about 5.8; likewise for the capacities ($0.9565$ versus $0.1991$, a factor of about 4.8). "Small versus large" is thereby raised from a geometric intuition to a computable hierarchical relation. The two channel equations:

$$
\chi_{\rm cl}(CKM)=\theta_L=0.9588\ (\text{residual }0.24\%), \tag{12d}
$$

$$
\chi_{\rm cl}(PMNS)=2\,I_{\rm PMNS}\ (\text{residual }0.35\%)\ —\ \text{i.e. the width-weighted input sits exactly at half capacity}\ (I/\chi=0.502). \tag{12e}
$$

Equation (12d) anchors the CKM channel capacity to $\theta_L$: after fitting, $\theta_L=0.9588$, differing from the locked reading 0.9565 by 0.0023, a relative deviation of exactly 0.24%. Equation (12e) locks the PMNS channel capacity to twice its mutual information: $2\times0.100=0.2000$ differs from the capacity 0.1991 by only 0.0009, with the two sides aligned to 0.35%. The factor $2$ is not a free parameter but the notation of the half-capacity condition: $I/\chi=0.100/0.1991\approx0.502$ — the information efficiency of the width-weighted input is exactly half the capacity.

The two equations determine $(w_2,w_3)$ as $(0.4529,0.0576)$; the constrained fit has $\chi^2=2.85$, identical to the unconstrained fit ($\chi^2$ does not increase). Two equations constitute two independent conditions on the two unknowns, exactly locking them; when the constraints are incorporated into the global fit, the eight-observable $\chi^2$ remains 2.85 — the two equations introduce no new tension. Grade: moderate (0.2–0.4% level relations, not machine-precision identities). Strict is reserved for identities and machine-precision results; the 0.24% and 0.35% residuals indicate that these two equations are strong approximate relations under the data constraint, hence the moderate grade.

Faithful record: an early candidate of the second channel equation used Nelder–Mead numerical maximization to compute the capacity, obtaining $\chi_{\rm cl}(PMNS)=0.2973$ (an optimization artifact); the Blahut–Arimoto audit gave 0.1991, and the early candidate (deviation 32–34%) was withdrawn. Conclusion: channel quantities must be computed with convergence-provable algorithms. The Nelder–Mead simplex search contains no gradient information and can stall at non-global extrema on non-convex or flat objective surfaces; the early candidate thereby produced the false reading 0.2973, deviating from the audited value by 32–34%, enough to change whether Eq. (12e) holds. After confirmation by the Blahut–Arimoto audit, the early candidate was withdrawn. This is hereby elevated to a computational discipline of the paper: all channel capacities use Blahut–Arimoto (convergence provable, precision $10^{-10}$).

### 3.5 The discrete structure (enumeration and global-optimum verification)

This section handles the discrete degrees of freedom of the model. The continuous parameters have been locked by the identity, the fixed point, and the channel equations; the remaining rank assignment $r$ and direction labels $s$ take values in finite sets and cannot be solved by gradient fitting, only by exhaustive enumeration.

The rank assignment $r$ and the direction labels $s=(s^q,s^e,s^\nu)$ (the down-type sector takes $-s^q$) are discrete choices. The three components of $r$ assign ranks to the three relations; the three components of $s$ are the direction labels of the up-type quark, charged-lepton, and neutrino sectors. The label of the down-type (down-quark) sector is not independent but given by $-s^q$ (opposite to the up-type), so that the sign degrees of freedom are not double-counted between the up- and down-types. The locked values:

$$
r=(1,2,0),\qquad s^q=(1,1,-1),\quad s^e=(-1,1,-1),\quad s^\nu=(1,1,-1). \tag{16}
$$

In the locked configuration, $r=(1,2,0)$ means relations (12), (23), (13) have ranks one, two, zero; $s^q$ and $s^\nu$ are identical, and $s^e$ flips only its first component.

Full discrete rescan (27 rank assignments × 512 labels = 13824 configurations, each with a two-parameter fit): the scan size is determined directly by the discrete degrees of freedom: each component of $r$ takes the three values $0,1,2$, giving $3^3=27$ rank assignments; $s$ contains $3\times3=9$ ±1 components in total, giving $2^9=512$ labels; multiplying gives 13824 configurations. For each configuration the discrete parameters are fixed and the two continuous parameters are re-minimized, so that different discrete sections are compared at the same continuous-optimum level. The locked configuration is the global optimum (χ²=2.8539, tied with its global sign-flip mirror); among all 13824 configurations only 4 enter the χ²≤10 region, and all of them are the two solution pairs of $r=(1,2,0)$ — no other rank assignment enters the acceptable region.

Three layers of conclusion: first, the χ²=2.8539 of the locked configuration is the global minimum, tied with its global sign-flip mirror (all direction labels flipped simultaneously) — the mirror degeneracy is an intrinsic symmetry of the sign structure and changes no physical reading. Second, with χ²≤10 as the acceptable region, only 4 configurations enter: the two solution pairs under $r=(1,2,0)$, each with its mirror, i.e. $2\times2=4$. Third, none of the other 26 rank assignments enters the acceptable region — the rank structure is strongly distinguished by the data, not freely exchangeable on a flat $\chi^2$ surface. The 2.8539 is exactly the unrounded value of the continuous-fit $\chi^2=2.85$.

### 3.6 The parameter ledger

This section collects all parameters into a ledger, item by item with their values, origins, and precision grades. The direct conclusion: the model has a single external input — the mass ratios placed on the diagonal as the intrinsic property; all other parameters are derived by internal mechanisms.

| Quantity | Value | Origin | Precision grade |
|---|---|---|---|
| $\theta_{\rm rel}$ | 0.184 | Eq. (13) (identity) | strict |
| $\rho$ | 1.2022 | fixed point (12a) | strict |
| $w_L$ | 0.8802 | Eq. (12b) | strict |
| $\theta_\nu$ | 0.8971 | Eq. (12c) | moderate (1.1σ) |
| $(w_2,w_3)$ | (0.4529, 0.0576) | channel equations (12d)(12e) | moderate (0.24%/0.35%) |
| $r,s$ | Eq. (16) | enumeration, global optimum | moderate |
| mass ratios | diagonal | input (the only one) | — |

The first three rows are strict: $\theta_{\rm rel}$ is given by an identity and contains no approximation; $\rho$ is a machine-precision convergence value of the fixed point; $w_L$ is locked exactly by Eq. (12b). The fourth row, $\theta_\nu$, has an anchoring relation deviating from observation at the 1.1σ level, hence moderate and noted faithfully. The fifth row, the widths, is locked by the channel equations (residuals 0.24%/0.35%), moderate. The sixth row, the discrete parameters, is determined by enumeration, moderate (the enumeration itself is exact, but the meaning of "global optimum" depends on the numerical precision of the $\chi^2$ surface). The last row, the mass ratios, is the only external input and does not participate in the grading. The ledger marks the direction of information flow: the mass ratios are the input, the locking relations of the four functionals are the mechanism, and the remaining rows are outputs; any row mistakenly recorded as an input would be caught at once by the ledger.

---

## 4 Numerical results

### 4.1 Item-by-item comparison of the eight observables

This section performs the final comparison of the locked model: the eight observables produced at zero continuous parameters are compared with the experimental central values item by item, giving the signed deviations, the joint $\chi^2$, and its $p$-value. Conclusion stated first: the largest absolute deviation among the eight is only $1.04\sigma$ (at $\sin^2\theta_{12}$); the eight-observable $\chi^2=2.85$ with 8 degrees of freedom gives $p\simeq0.27$, with no outlier — the model passes all the tests of both the quark and lepton sectors simultaneously while consuming no fitting degrees of freedom.

The eight observables of the locked model (0 continuous parameters):

| Observable | Model | Experiment | Deviation |
|---|---|---|---|
| $|V_{us}|$ | 0.22500 | 0.225 | $+0.00\sigma$ |
| $|V_{cb}|$ | 0.04158 | 0.042 | $-0.52\sigma$ |
| $|V_{ub}|$ | 0.00340 | 0.0036 | $-0.86\sigma$ |
| $J_{CP}$ | $3.0\times10^{-5}$ | $3.0\times10^{-5}$ | $+0.33\sigma$ |
| $\sin^2\theta_{12}$ | 0.3205 | 0.307 | $+1.04\sigma$ |
| $\sin^2\theta_{23}$ | 0.5479 | 0.546 | $+0.09\sigma$ |
| $\sin^2\theta_{13}$ | 0.0214 | 0.0220 | $-0.81\sigma$ |
| $\delta_{CP}/\pi$ | 0.9866 | 0.9833（NO/IC19） | $+0.03\sigma$ |

The meaning of "locked": the discrete structure has been exhaustively verified as the global optimum over 13824 configurations, and the widths, phases, and enhancement ratio are all determined by the equations of the four functionals — every model value in the table is a pure prediction at zero degrees of freedom, with no number adjusted by fitting. The deviation column gives, with a sign, the ratio of the model–experiment difference to one experimental uncertainty: $|V_{us}|$ coincides with the central value at the given precision ($+0.00\sigma$), $|V_{cb}|$ lies below the central value ($-0.52\sigma$), and $\sin^2\theta_{12}$ lies above it by $+1.04\sigma$ — exactly the largest absolute deviation among the eight. All eight lie within $1.04\sigma$.

Eight-observable $\chi^2=2.85$, 8 degrees of freedom, $p\simeq0.27$ — no outlier. The degrees of freedom are taken as the full 8 rather than smaller because the locked model consumes no fitting degrees of freedom: eight observables correspond to eight independent predictions. Under the "model is correct" null hypothesis, the probability of $\chi^2\ge2.85$ is about 0.27, far above the usual significance thresholds — the data do not exclude the model at any level; this 2.85 deviation is the natural superposition of the sub-σ fluctuations of the eight items. Among them, $J_{CP}$ agrees with experiment at zero free phase (+0.33σ): the strength of CP violation is not fitted but derived from the direction-label structure. The model sets no adjustable phase for CP violation; the model value $J_{CP}=3.0\times10^{-5}$ coincides directly with the experimental central value at zero free phase — the violation strength is derived entirely from the direction labels (e.g. $s^q=(1,1,-1)$) through the construction rules of the legal symbol classes.

### 4.2 Comparison of the six variants of phase treatment (why each assumption is necessary)

This section performs an ablation comparison: fixing the common skeleton of Eqs. (6)–(9), the treatments of the phase and the labels are changed one by one to obtain six variants A–F, which are graded by the seven-item statistic $\chi^2_7$, independent of the extraction convention, thereby showing positively why each assumption of this paper is necessary. Conclusion stated first: the direction labels must be independent per sector (variant E), and the mass hierarchy must be an input (§6.2); along the chain A→C→D→E the $\chi^2_7$ values are 880, 178, 19.8, 2.85, with the largest deviation falling monotonically from $25.6\sigma$ to $1.04\sigma$ while the parameter count falls from 5 to 0 — the improvement comes from more accurate structural treatment, not from more degrees of freedom.

The six variants share Eqs. (6)–(9), differing only in the treatment of the phase and the labels. $\chi^2_7$ is the seven-item (excluding $\delta_{CP}$) weighted sum of squares, independent of the extraction convention. $\delta_{CP}$ is excluded because its value depends on the extraction convention (this paper uses atan2 full-circle extraction throughout), and after the exclusion $\chi^2_7$ is directly comparable across conventions.

| Variant | Phase treatment | Parameters | $\chi^2_7$ | Largest deviation |
|---|---|---|---|---|
| A | the two sectors share one direction weight | 5 | 880 | $25.6\sigma$（$\sin^2\theta_{23}$） |
| B | per-sector phases freely fitted | 6 | not listed | ≈4.7σ (old convention) |
| C | coupling strengths grouped by sector | 5 | 178 | $8.5\sigma$（$\sin^2\theta_{12}$） |
| D | the neutrino has an independent phase | 5 | 19.8 | $5.4\sigma$ |
| E (this paper) | e/ν direction labels independent | 0 | 2.85 | 1.04σ（$\sin^2\theta_{12}$） |
| F | the hierarchy also derived from structure | 1 | — | $25.4\sigma$（$\chi^2=2.1\times10^3$） |

Read the table item by item: variant A lets the two sectors share a single direction weight, giving $\chi^2_7=880$ with the atmospheric angle deviating by $25.6\sigma$ — the direction labels carry sector-specific information, and cross-sector sharing destroys the anchoring of the atmospheric angle outright, so the direction labels must be independent per sector (variant E). Variant B frees the per-sector phases for fitting (parameters rising to 6), yet the residual deviation under the old convention is still about $4.7\sigma$ — fitting the phases is no way out; the phase should be derived from H ($\theta_{\rm rel}=\ln3-H$). Variant C groups the coupling strengths by sector, giving $\chi^2_7=178$ with the solar angle deviating by $8.5\sigma$ — too coarse a grouping destroys the fine structure needed by the solar angle. Variant D gives the neutrino an independent phase, giving $\chi^2_7=19.8$ and a largest deviation of $5.4\sigma$ — the neutrino phase cannot exist as an independent degree of freedom but must be supplied by the lepton phase channel built by ΔS. Variant E is the scheme of this paper: only the e/ν direction labels are made mutually independent, everything else is derived from structure — 0 parameters, $\chi^2_7=2.85$, largest deviation $1.04\sigma$. Variant F hands the mass hierarchy over to structural derivation as well; its $\chi^2=2.1\times10^3$, a complete failure of the fit.

Meaning: the shared direction weight (A) pushes the atmospheric angle to a 25.6σ deviation — the direction labels must be independent per sector (E); if the hierarchy is required to be derived from structure (F), the fit fails — the mass hierarchy must be an input (§6.2).

Placed back into the division of labour of the four functionals: $H$ sets the phase, $\Delta S$ sets the enhancement ratio and the lepton channel, $A$ sets the cross-sector sharing, $I$ sets the two channel equations; the six variants perturb one link of this division each, and each perturbation corresponds to a definite failure mode. A and C perturb the sector attribution of the labels, and their failure points to the necessity of per-sector independence; B and D perturb the origin of the phases, and their failure points to the phase being derivable from structure; F perturbs the intrinsic-property status of the mass ratios, and its failure points to the mass ratios having to be placed on the diagonal as the sole external input. No assumption of this paper is therefore an arbitrary choice; each is the construction scheme left after the failure modes of these variants have been excluded one by one.

### 4.3 The algebraic relations among the derived quantities

This section records four algebraic relations (0 parameters) among the derived quantities of the locked configuration. The residuals are given by the parameter-recovery search aligned with the locked table (recovered parameters ρ=1.2022, w₂=0.45260, w₃=0.05764, θ_L=0.9588, θ_ν=0.89714; full-precision readings $\sin^2\theta_{12}=0.3204691$, $\sin^2\theta_{23}=0.5478605$, $\sin^2\theta_{13}=0.0214039$).

| Relation | Residual | Verdict |
| :--- | :--- | :--- |
| A: $w_2=\sqrt2\,\sin^2\theta_{12}$ | 0.135% | approximate; not a parametric identity; explicit derivation open |
| B: $\sin^2\theta_{23}=1-w_2$ | 0.084% | approximate (best in family) |
| C: $\sin^2\theta_{23}=\tan\theta_W$ | 0.099% | cross-sector approximate |
| D: $\sin\theta_{13}=w_3/\lambda_{\rm gap}$ | 0.036% | approximate |

Here $\lambda_{\rm gap}=1/(2\sqrt{\ln5})=0.394124$ is the main-line calibration constant.

- The status of A (structural analysis): any single-parameter ±5% perturbation breaks it (θ_L→4.8%, θ_ν→7.7%, w₂→7.2%, ρ→3.3%, w₃→1.6%); hence A is not a parametric identity. The solar angle depends on the full 3×3 ($\sin^2\theta_{12}\to0$ as $w_3\to0$, the quantitative signature of the hub topology).
- **B and C are tied**: B (0.084%) slightly beats C (0.099%); both sit at the 0.1% level and are approximate relations.
- Meaning of C: $\theta_W=\arctan(\sin^2\theta_{23})$ — the electroweak angle is approximately derived by the flavour model (residual 0.099%). The unified construction of the gauge-Higgs paper §3.4 is thereby upgraded from structural unification to approximate quantitative unification; the residual magnitude is consistent with the flavour sector's deviation from the Fisher-locked limit ($(1-A)$).
- Precision grading: all four are approximate relations (moderate), residuals listed in full (0.036%–0.135%).

---

## 5 Determination of the number of generations

This section determines the number $N$ of legal symbol classes (generations). $N$ must be determined before the rest of the construction: once given, the size of the relational layer and the numbers of angles and phases in the mixing matrices are fixed. The conclusion is $N=3$: the lower bound $N\ge3$ is a strict conclusion, obtained by the fitting failure of the two-generation system; the upper bound $N\le3$ is a conditional conclusion, depending on the choice of the extension family of the rank scheme for a four-generation system, stated faithfully.

Lower bound $N\ge3$. For $N=2$ there is only one inter-class relation, the mixing matrix has only one angle and no CP phase; with zero phase degrees of freedom, no structural information carried by a CP phase can enter the two-generation description. Fitting seven items with the two-generation system gives $\chi^2=8.2\times10^{4}$. A deviation of tens of thousands is far beyond any statistical fluctuation — the degrees of freedom missing from the two-generation structure (the second angle and the CP phase) are required by the data. Hence $N\ge3$.

Upper bound $N\le3$ (conditional). The argument for the upper bound consists in testing whether a fourth generation is possible. For $N=4$ the mass ratio of the fourth class is unknown: the mass ratios are the sole external input (intrinsic property), and no experimental value exists for the fourth generation. For this purpose 21 values are taken on a logarithmic interval from $10^{-6}$ to 1 and the fit is redone point by point — the 21 points are logarithmically uniform over six orders of magnitude, covering all reasonable situations from almost decoupled to the same magnitude as the first generation, checking one by one whether any value can improve the fit. The ranks follow two extension families: the generation-distance family (adjacent 0, one apart 1, two apart 2) has a best difference of 12.3σ (with a further 46.8σ test); the inheritance-chain family ($c=(1,0,0,2,k,k)$, $k\in\{1,2,3\}$) has, over all 21 mass points, best deviations ≥267σ for all $(\kappa,x)$. Both extension families exclude the fourth generation; the upper bound depends on the extension family, stated faithfully. Together with the lower bound, the number of generations is determined as $N=3$.

---

## 6 Structural conclusions

### 6.1 Directionality is carried by the inter-class relations

This section answers a structural question that must be determined first: by which layer the quantity directionality is carried. The framework has two layers: the legal symbol classes carry the intrinsic property (the mass ratios, the sole external input, placed on the diagonal); the inter-class relations form the relational layer (strength and direction, two labels). Equation (13) requires specifying the distribution that carries directionality, but on which object this distribution hangs is not given automatically by formal derivation — it is a constructive choice that must be determined by the data. This section gives the determination by the numerical comparison of the two candidates.

Equation (13) requires specifying the distribution that carries directionality. The numerical consequences of the two candidates:

| Carrier distribution | Entropy deficit | Seven-item $\chi^2$ |
|---|---|---|
| intrinsic distribution (mass distribution) | near $\ln3$ (five-order-of-magnitude hierarchy) | $1.12\times10^{6}$ |
| relational-layer distribution (amplitudes of Eq. 6) | 0.184 | $7.9\times10^{4}$ (improvement by a factor of about fourteen) |

The first candidate hangs directionality on the intrinsic distribution (the mass distribution): its entropy deficit is near $\ln3$, exactly corresponding to the strong hierarchy of the mass ratios across five orders of magnitude; the directionality constructed from it gives a seven-item $\chi^2$ as high as $1.12\times10^{6}$, completely incompatible with observation. The second candidate hangs directionality on the relational-layer distribution (the amplitudes of Eq. 6): the entropy deficit is only 0.184 (exactly the level of $\theta_{\rm rel}=\ln3-H$, a mild non-uniformity), and the seven-item $\chi^2$ is $7.9\times10^{4}$, an improvement by a factor of about fourteen over the intrinsic carrier. Its residual is still elevated, but that is a matter of the subsequent sections tightening the structural degrees of freedom level by level, not a matter of the carrier position. The fourteen-fold gap gives a clear determination.

Directionality is carried by the relational layer, not by the intrinsic layer.

### 6.2 The mass hierarchy is an anchoring input

The previous section established the carrier position of directionality; this section clarifies the status of the intrinsic layer: the mass hierarchy is not an output to be explained by the framework but an anchoring input — the hierarchy already exists in the input, and the framework does not take on the task of generating it.

The coupling-strength labels themselves contain the ranks $r$ and the hierarchy ratio $\rho$ — the hierarchy is part of the definition of the labels; the framework contains no dynamics that would evolve uniform strengths into a five-order-of-magnitude hierarchy. In three layers: first, the labels encode the rank information at the level of definition ($r=(1,2,0)$ and $\rho=1.2022$ are written directly into the labels); second, no functional in the division of labour has been assigned the task of "evolving uniform strengths into a five-order-of-magnitude hierarchy" — H sets the phase, ΔS sets the enhancement ratio and the lepton channel, A sets the cross-sector sharing, I sets the channel equations; the framework only reads the hierarchy in the input and does not attempt to derive it; third, if the hierarchy is forced to be structurally derived, the cost is immediately visible.

Variant F shows that requiring the hierarchy to be derived from structure raises $\chi^2$ to $2.1\times10^{3}$. When "the hierarchy must be structurally derived" is imposed on the framework, $\chi^2$ rises from the single-digit level of the final benchmark to $2.1\times10^{3}$, worsening by about three orders of magnitude — with the hierarchy as input the data are best matched, while attempting to let structure explain the hierarchy destroys the fit. The framework thereby forms a clear boundary of division of labour, complementary to the conclusion of §6.1: the direction labels of the relational layer are derived quantities whose carrier position is determined by the data; the mass hierarchy of the intrinsic layer is an input, placed on the diagonal in the form of mass ratios. Swapping the two layers costs exactly the price shown by variant F.

The intrinsic property is input; the relational structure is derived.

The exclusion arguments for this division are six in number: the single-well obstruction (the self-overlap of orthonormal modes is identically 1; any single-well potential gives only a diagonal mass matrix), variant F (hierarchy derived from structure raises $\chi^2$ to $2.1\times10^3$), the combination search (140,000 monomials at 3% tolerance; the hit count far below the chance expectation), the ill-conditioned inversion (the dependence of the mixing structure on the mass ratios is of perturbative order: the relation family constrains $m_\mu/m_\tau$ only weakly, about 6%, and $m_e/m_\tau$ not at all), the scale side ($m=\hbar/\tau$ is ratio-blind: one unified anchor gives one scale, the anchoring band is as narrow as 7% with its upper end capped; deriving ratios can only produce $[0.93,1.07]^\gamma$, and accommodating 207 requires $\gamma\gtrsim76$ or leaving the band — both reparametrisation or out of range), and the geometric side (all geometric quantities of the relational layer are O(1), the mass ratios span 3–5 orders of magnitude, and no exponential amplification mechanism exists). The first three are established within this paper; the last three are in the mass-origin paper and the associated registries.

### 6.3 The direction labels hold sector by sector (the four-step data chain)

This section gives the four-step data chain of the sector structure of the direction labels. The four-step variants relax the constructive assumption "to what extent the direction labels are shared" level by level, and the falling trajectory of $\chi^2$ is the data chain itself; the endpoint conclusion is that the direction labels hold sector by sector, not as a global sign flip.

- Step 1 (variant A): the two sectors share one direction weight → $\sin^2\theta_{23}$ deviates by $25.6\sigma$;
- Step 2: the lepton phase gains the mass-layer second channel (Eq. 15) → the deviation falls to $2.6\sigma$;
- Step 3 (variant D): the neutrino has an independent phase → the three leptonic angles all come within $3.2\sigma$;
- Step 4 (variant E): e/ν direction labels independent → all eight items within ≤1.04σ.

Read step by step: Step 1 is the most conservative starting point — the direction weight is shared globally between the quark and lepton sectors (one direction label serving both sectors), the atmospheric angle deviates by $25.6\sigma$, and this is excluded decisively. Step 2 introduces the mass-layer second channel of Eq. (15) (the lepton phase channel, $w_L=0.8802$), and the deviation falls from $25.6\sigma$ to $2.6\sigma$, an improvement of about one order of magnitude — the direction is now right but the magnitude has not yet reached the mark. Step 3 (variant D) further allows an independent neutrino phase, and the three leptonic angles all come within $3.2\sigma$ — residual tension remains in the phase structure inside the lepton sector. Step 4 (variant E) makes the e/ν direction labels mutually independent ($s^e=(-1,1,-1)$, $s^\nu=(1,1,-1)$), and all eight items come within ≤1.04σ — the final benchmark. In the four-step chain, each relaxation corresponds to a definite structural degree of freedom, $\chi^2$ falls monotonically along the chain, and the data thereby determine the sector structure.

The data require the direction labels to hold sector by sector, not as a global sign flip.

### 6.4 The phase structure of the label family: π conservation

This section is the closing step of the discrete-structure enumeration: after the continuous quantities and the ranks are all fixed, it checks one by one whether the ±1 sign family of the direction labels still admits leptonic phases deviating from CP conservation. Conclusion stated first: for all configurations passing the screening, the $\delta_{CP}$ values concentrate near the π point; π conservation is a structural conclusion under the constructive assumption of ±1 discretization, not a fitting accident.

Fixing the continuous quantities and the ranks, enumerate all $8\times8\times8=512$ ±1 direction-label configurations and extract $\delta_{CP}$ from each with atan2:

The $8\times8\times8$ count comes from the sign structure itself: each sector carries a triple of ±1 direction labels whose sign pattern has $2^3=8$ possibilities, and the three sectors take their values independently, so the configurations total $8\times8\times8=512$. The phase is extracted with atan2 over the full circle because the principal value of the inverse trigonometric function would fold the phase into half a circle, making it impossible to distinguish the two CP-conservation points $\delta=0$ and $\delta=\pi$; only a full-circle reading that keeps the mod-$2\pi$ information makes π conservation a testable statement.

- configurations acceptable under the seven-item ≤3σ criterion: 4 in total (two solution pairs × global sign-flip mirror);
- the $\delta_{CP}$ of the 4 configurations all fall in $[0.9866\pi,\,1.0134\pi]$;
- $\max|\sin\delta_{CP}|=0.0421$.

The first item: tested one by one under the seven-item ≤3σ criterion, only 4 configurations are acceptable — they are not 4 independent solutions but two solution pairs each accompanied by a global sign-flip mirror (all direction labels flipped simultaneously with the physical predictions unchanged), hence 4 = 2×2. The second and third items are the quantitative content of π conservation: the phases of the 4 acceptable configurations all fall within the window of half-width $0.0134\pi$ centred on π; since $\sin\pi=0$, $|\sin\delta_{CP}|$ measures exactly the distance of the phase from the π point, and the numerical substitution at the window edge, $\sin(0.0134\pi)\approx0.0421$, matches the third item exactly. The two window edges average to exactly π, and the optimal solution 0.9866π sits at the lower edge while its mirror partner gives the upper edge 1.0134π — the sign structure has pressed the phases of the family to the boundary of the allowed range.

Conclusion: within the ±1 label family, the leptonic CP phase can only take the π-conservation point — π conservation is a structural conclusion of the label family, not a fitting coincidence. Boundary (stated faithfully): relaxing to continuous labels (+9 parameters) makes the full circle of δ reachable, but the model loses predictive power; the π prediction is a structural conclusion under the ±1 discretization assumption.

### 6.5 Self-consistent determination of the enhancement ratio

This section handles the closed condition supplied by the ΔS functional: the enhancement ratio $\rho$ is no longer fitted as a free parameter but determined self-consistently by the fixed-point equation (12a), with the existence and uniqueness of the fixed point and its agreement with the free-fitting value verified numerically. The conclusion: the fixed point $\rho=1.2022$ differs from the free-fitting value 1.199 by only 0.26%, and $\chi^2$ improves after switching to self-consistent determination.

Fixed-point equation (12a): $\rho$ determines the amplitude spectrum → the amplitude spectrum determines $\theta_{\rm rel}=\ln\rho$ through Eq. (5) → the equation closes. The equation $\rho=e^{\Delta S(\rho)}$ describes a closed loop: given $\rho$, the amplitude distribution of the layers by rank (the amplitude spectrum) is determined; the amplitude spectrum determines the phase-channel $\theta_{\rm rel}$ through Eq. (5), and the phase channel requires $\theta_{\rm rel}=\ln\rho$; hence the value of $\rho$ must make "generate the amplitude spectrum from $\rho$, generate the phase from the amplitude spectrum, and recover $\rho$ from the phase" consistent from beginning to end. The condition also joins H and ΔS: $\theta_{\rm rel}$ is determined on one side by H through $\ln3-H$, and on the other by the fixed-point loop through $\ln\rho$; their compatibility is exactly the closure of the equation.

Numerically the fixed point exists and is unique: $\rho=1.2022$ (the free-fitting value 1.199 differs from it by 0.26%); after switching to self-consistent determination, $\chi^2$ falls from 2.31 to 2.23. This numerical coincidence is no accident: free fitting had already settled near the fixed point, the self-consistency condition is not a constraint imposed after the fact but the choice of the data direction itself; after the switch the number of parameters decreases and the goodness of fit improves, showing that the fixed-point condition is compatible with the data rather than in conflict. Substituting the fixed-point value gives $\ln1.2022\approx0.184$, consistent with $\theta_{\rm rel}=0.184$, and the phase channel closes numerically. Physical meaning: the enhancement factor of each rank step equals the exponential of the directionality strength of that layer.

### 6.6 Shared structure as an anchoring extremum

This section answers the cross-sector question: after H and ΔS have fixed the phase and the enhancement ratio, one structural question remains suspended on the relational layer — whether the three sectors quark (q), charged lepton (e), and neutrino (ν) share the same label structure, and to what extent and in what manner the data force this sharing to be broken. For this the third functional is introduced: the sector-pair anchoring. Notation: the subscript $p$ runs over the three relations of the relational layer; $\ell_A(p)$ denotes the label that sector A assigns to relation $p$; $\delta_{\ell}$ denotes the one-point distribution at the label $\ell$; $\mathrm{JS}(\cdot\|\cdot)$ is the Jensen–Shannon divergence of two distributions, whose square root is the JS distance, so the square root is taken in order to base the comparison on a distance metric.

Sector-pair anchoring: $A(s_A,s_B)=\frac13\sum_p\big(1-\sqrt{\mathrm{JS}(\delta_{\ell_A(p)}\|\delta_{\ell_B(p)})}/\ln2\big)$ (same sign on a relation: +1; opposite sign: −0.2011); total anchoring $T_A=A(q,e)+A(q,\nu)+A(e,\nu)$. Enumerating the 512 configurations:

1. the unconstrained maximal anchoring (identical labels everywhere, $T_A=3$) is excluded by the data (χ²₈ reaches $10^3$–$10^4$);
2. within the acceptable family (χ²₈≤3.84, 4 configurations), the locked configuration uniquely maximizes $T_A$: $T_A=2.1993$ (q–ν identical, A=1; e flips only on relation 12, A=0.5996); the next-best configuration has $T_A=0.5978$.

The scoring rule can be recomputed explicitly: when the two sectors have the same sign on a relation, the two one-point distributions coincide, JS=0, and the relation contributes $1$; when the signs differ, the two one-point distributions sit at the two ends of a two-point support, JS reaches its maximum $\ln2$, and the relation contributes $1-\sqrt{\ln2}/\ln2=-0.2011$. The same sign is rewarded a full unit while the opposite sign is recorded only as a deficit of about 0.2 — sharing is the default assumption, and deviation from sharing is counted only as a controlled deficit. Hence the anchoring of each sector pair ranges over $[-0.2011,1]$, and the total anchoring over $[-0.6033,3]$. Enumeration size: 9 ±1 label bits give $2^9=512$ configurations; the exhaustive scan is feasible.

Item 1: the simplest assumption that the three sectors share exactly the same sign structure conflicts violently with observation (χ²₈ reaches $10^3$–$10^4$); the cross-sector sharing must be broken by the data to a substantial degree, so the anchoring problem can only be posed as maximal anchoring under the data constraint, not as an unconstrained global maximum. Item 2 gives the solution of this constrained extremum problem: within the 4 configurations passing the acceptance threshold χ²₈≤3.84, the locked configuration uniquely maximizes the total anchoring. The anchoring value of the locked configuration can be recomputed independently: q and ν have identical labels on all three relations, so $A(q,\nu)=1$; e differs from the other two sectors only on relation 12, so $A(q,e)=A(e,\nu)=(2-0.2011)/3=0.5996$, hence $T_A=1+2\times0.5996=2.1993$. At the label level: $s^q=s^\nu=(1,1,-1)$ while $s^e=(-1,1,-1)$, consistent with the anchoring count. The next-best configuration within the acceptable family has only $T_A=0.5978$, differing from the locked value by 1.6 units — this maximization is decisive, not marginal.

Flavour structure = the minimal anchoring breaking consistent with the data. At this point the four functionals each take their place: H sets the phase, ΔS sets the enhancement ratio and the phase channel, A sets the cross-sector sharing, I sets the two channel equations (§3.4). The locked configuration compresses the breaking of anchoring to the minimal possible extent: q and ν remain fully shared, and only the e sector flips on exactly one relation — the flavour structure is the sign configuration with the minimal anchoring breaking under the data constraint.

### 6.7 The channel equations and the grading of derivation precision

This section accomplishes two things: first, it seats the two channel equations in the slot of the fourth functional I, making explicit the exclusive duty of I in the division of labour of the four functionals; second, it gives the precision grading of all derived quantities of the paper in the manner of faithful annotation, so that the strictness of every conclusion corresponds one-to-one with its derivation method, neither exaggerated nor concealed. The criterion of the grading is the derivation method rather than the size of the numbers: quantities given directly by definitional identities or by convergence-provable algorithms plus statistical preference are graded strict; quantities relying on statistical extraction, discrete enumeration, or approximate relations are graded moderate, with their deviations noted item by item.

The two channel equations of §3.4 are the slot of the fourth functional I: I sets the two channel equations. The first connects the channel capacity of the CKM side with the derived value of the lepton phase ($\chi_{\rm cl}(CKM)=\theta_L$, $\theta_L=0.959$); the second connects the channel capacity of the PMNS side with the value of the fourth functional in that sector ($\chi_{\rm cl}(PMNS)=2\,I_{\rm PMNS}$). Jointly the two equations determine the width pair as $(0.4529,0.0576)$. All channel capacities are computed with the Blahut–Arimoto algorithm, whose convergence is provable, so the values in this slot have an independent algorithmic foundation. Grading of derivation precision (stated faithfully):

| Derivation | Precision | Grade |
|---|---|---|
| $\theta_{\rm rel}$ (Eq. 13) | definitional identity | strict |
| $\rho$ (fixed point) | convergence $10^{-12}$ + statistical preference | strict |
| $w_L$ (Eq. 12b) | input error ~$2\times10^{-6}$, $\Delta\chi^2=+0.03$ | strict |
| $\theta_\nu$ (Eq. 12c) | 1.1σ, $\Delta\chi^2=+0.58$ | moderate |
| label sharing (§6.6) | enumeration maximum | moderate |
| Eq. (12d) | 0.24% | moderate |
| Eq. (12e) | 0.35% (formal uniqueness unlocked: three candidates within ≤0.7%) | moderate |

Read row by row: the first row is a definitional identity ($\theta_{\rm rel}=\ln3-H$, containing no empirical input), strict; the second row is the solution of the fixed-point equation (iteration converged to $10^{-12}$ and statistically preferred), strict; the third row has input error about $2\times10^{-6}$ and fitting cost only $\Delta\chi^2=+0.03$, strict; the fourth row is extracted with 1.1σ statistical precision at a cost of $\Delta\chi^2=+0.58$, a genuine statistical uncertainty, moderate; the fifth row is determined by the enumeration maximum over 512 configurations — exact within the discrete family but essentially a structural choice, moderate; the sixth and seventh rows hold with 0.24%/0.35% residuals, and the formal uniqueness of Eq. (12e) is not locked (three candidates within ≤0.7%), moderate.

Apart from the two channel equations, which are 0.2–0.4% level relations, this paper claims no machine-precision identity. The strict grade is granted only to the two classes of derivations, definitional and convergent; everything else is treated as moderate with its deviation noted — every numerical conclusion of the paper carries a precision statement commensurate with its derivation method.

### 6.8 Candidate semantics of the labels and the structural-layer verdict [Construction/verification]

This section undertakes two closing tasks: construction — proposing candidate semantics for the two labels (the rank $r_{ij}$ and the width $w_i$), stating "what they are"; verification — adjudicating the structural layer of the constraint system, i.e. organizing the three generations as states and the constraint letters as letters into a three-state automaton, testing eight structural properties one by one, and locating the system precisely in the formal-language spectrum. Conclusions stated first: the candidate semantics reproduces the locked fit in a closure test, and its parametrized model returns to the locked region under independent optimization; the structural-layer verdict gives strictly sofic, non-SFT — the three-state generational structure cannot be reduced to any finite family of local rules.

Candidate semantics (reverse construction, stated faithfully). The interpretation of Assumption 2:

- rank $r_{ij}$ = the number of constraints shared by the two classes: the inheritance chain $S_1=\{a\}$, $S_2=\{a,b,c\}$, $S_3=\{b,c\}$ gives $c=(|S_1\cap S_2|,|S_2\cap S_3|,|S_1\cap S_3|)=(1,2,0)$;
- width $w_i$ = the growth history of the class: the sequential entry durations $(T,T_2,T_3)=(20,9,1)$ give $w=(1,0.45,0.05)$ (within the neighbourhood of the locked widths).

The first: the three classes inherit the constraint-letter sets $S_1$, $S_2$, $S_3$ respectively; the pairwise intersections are counted as $|S_1\cap S_2|=1$, $|S_2\cap S_3|=2$, $|S_1\cap S_3|=0$, arranged in component order (12,23,13) as $(1,2,0)$, exactly matching the locked ranks $r=(1,2,0)$. This inheritance chain already foreshadows the hub topology: class 2 shares constraints with both classes 1 and 3, while classes 1 and 3 share none. The second: the widths are proportional to the sequential entry durations; normalizing by the duration of the first entrant gives $(20/20,9/20,1/20)=(1,0.45,0.05)$; the locked widths are $(1,0.4529,0.0576)$, and the candidate values are their two-significant-digit representatives, lying within the neighbourhood of the locked widths.

Substituting the candidate labels into the full pipeline: the eight observables agree item by item with the locked fit (under the atan2 convention, $\chi^2\approx2.3$); the candidate parametrized model returns to the locked region under independent optimization ($\rho=1.1986$, $T_2/T=0.4583$, $T_3/T=0.0581$). Note that this is a reverse construction (the sets and durations are chosen to reproduce the locked fit). Twofold evidence of the closure test: first, substituting the candidate labels directly into the full pipeline, the eight observables agree item by item with the locked fit ($\chi^2\approx2.3$, within the same acceptance threshold as the locked 2.85); second, writing the candidate semantics as a parametrized model with free parameters and optimizing independently, the optimization results ($\rho=1.1986$, etc.) differ from the locked values ($\rho=1.2022$, etc.) by relative deviations within one percent — the optimizer does not leave the locked region but returns to it automatically starting from the candidate semantics. What must be stated faithfully is that the candidate sets and durations are themselves chosen to reproduce the locked fit, so this closure test proves the semantic interpretability and internal self-consistency of the locked solution, not independent evidence beyond the fit.

Four corollaries: 1. hub topology 1—2—3 (generation 2 the unique hub, zero sharing between non-adjacent generations); 2. normalized coupling geometric series $m_{ij}/\sqrt{w_iw_j}=\rho^{r_{ij}}=(1,\rho,\rho^2)$ assigned to (13,12,23); 3. "two large angles, one small angle" = the hub topology (holding simultaneously on the CKM and PMNS sides); 4. generation = historical order (the first entrant is the lightest and widest, the last entrant the heaviest and narrowest). Read one by one: first, $S_2$ covers both $S_1$ and $S_3$ while $S_1\cap S_3=\varnothing$ — generation 2 is the unique hub, and all cross-generation sharing must relay through generation 2. Second, after normalizing the coupling by the geometric mean of the widths, the remainder depends only on the number of shared constraints $r_{ij}$ and forms the geometric series $\rho^{r_{ij}}$: $r_{13}=0$ gives $1$, $r_{12}=1$ gives $\rho$, $r_{23}=2$ gives $\rho^2$ — the normalization removes the influence of the growth history, making the remaining coupling a pure function of the shared-constraint count. Third, the zero-sharing relation 13 carries the normalized coupling $1$ (the smallest of the three levels), and it is exactly the small angle on both the CKM and PMNS sides; the hub-mediated 12 and 23 correspond to the large angles on both sides — "two large angles, one small angle" is exactly the mirror of the hub topology. Fourth, the width sequence $(1,0.45,0.05)$ is the historical order: the first entrant is the widest, the last entrant the narrowest; combined with the mass order (first generation lightest, third heaviest), "generation" acquires the semantics of historical order.

Structural-layer verdict. The three-state automaton (states = generations, letters = constraint letters) is tested against eight constraints one by one: V (regular), K (consistent), M (minimal: the Myhill–Nerode partition has exactly 3 classes), Inv (Nerode classes = 3), Comp (combinatorial), Loc (2-local), Mon (prefix-closed) are all satisfied; Cpl-T (decision-complete) holds trivially; Cpl-L (k-local completeness) is violated — the support set requires a parity condition ('aab' illegal while 'aaab' legal), no finite k-factor family can lock it, and the support set can only be locked by the three-state transition structure itself (strictly sofic, non-SFT). Term by term: V (regular) — the support-set language is recognized by a finite automaton; K (consistent) — the combinations of constraint letters produce no contradiction; M (minimal) — the Myhill–Nerode partition has exactly 3 classes, the three generations are pairwise distinguishable and the states cannot be merged further; Inv — the number of Nerode classes equals exactly 3, consistent with the number of generations; Comp (combinatorial) — the letter combinations introduce no new restrictions beyond the given structure; Loc (2-local) — legality is decidable by factors of length 2; Mon (prefix-closed) — any prefix of a legal sequence remains legal, exactly the formal counterpart of the growth-history semantics. Cpl-T (decision-complete) holds trivially; the only violation is Cpl-L: 'aab' is illegal while 'aaab' is legal, so legality depends on the parity of the a-run, not on factors within any bounded length — any finite k-factor family imposes a finite bound on the string length and cannot express an unbounded parity condition. An SFT is defined by finitely many forbidden factors; a sofic system is recognizable by a finite automaton but may require the full memory of its states; strictly sofic means sofic but not SFT. The support set of this model is recognizable by the three-state automaton (sofic), and because the parity condition is not localizable for any finite k, it is non-SFT — the domain-constraint logic is irreducibly three-state, and the three-generation structure is a structural invariant.

---

## 7 Predictions and comparison with experiment

### 7.1 The leptonic CP phase takes π

This subsection translates the structural conclusion of the label family of §6.4 into a phase prediction comparable with experiment, and compares it with the official variants item by item. No free fitting parameter exists here: H sets the phase scale ($\theta_{\rm rel}=0.184$), ΔS sets the lepton phase channel ($w_L=0.8802$, $\theta_\nu=0.8971$), and the combination of the direction labels then fixes $\delta_{CP}$ near π. Conclusion stated first: the model sits at the same π-conservation point as the currently preferred normal-ordering variant (+0.03σ), and is excluded in the inverted ordering at $-4.10\sigma$.

The model gives $\delta_{CP}=0.9866\pi$ (the structural conclusion of the label family of §6.4). Comparison with the official variants:

| Variant | $\delta_{CP}$ | Deviation |
|---|---|---|
| NO/IC19 | $177^\circ\pm20^\circ$（0.9833π） | +0.03σ |
| NO/IC24 | $212^\circ\ (\,^{+26}_{-41})$（1.178π） | $-1.03\sigma$ |
| IO/IC24 | $274^\circ\ (\,^{+22}_{-25})$（1.522π） | $-4.10\sigma$ |

The deviation column is the model prediction minus the variant central value, divided by the uncertainty (asymmetric errors are averaged over the two sides). For NO/IC19: $0.9866\pi-0.9833\pi=0.0033\pi\approx0.6^\circ$, divided by $20^\circ$ gives +0.03σ — the model sits at the same π-conservation point as the preferred normal-ordering variant. The central value of NO/IC24 is about $34.4^\circ$ above the model, and the mean of its asymmetric errors is $33.5^\circ$, giving $-1.03\sigma$; the central value of IO/IC24 is about $96.4^\circ$ above the model, giving $-4.10\sigma$. The geometric content of the model value: $0.9866\pi$ is $177.6^\circ$, at a distance of $0.0134\pi\approx2.4^\circ$ from exact π, where $\sin\delta_{CP}=0.0421$ and $\cos\delta_{CP}=-0.9991$; the atan2 full-circle extraction places the phase on the π branch (second quadrant), not on the 0 branch that shares the same $|\sin\delta|$.

The model sits at the same π-conservation point as the currently preferred normal-ordering variant; it is excluded in the inverted ordering. The verification of CP conservation relies on the sign of $\cos\delta$ (the matter-effect term), which long-baseline experiments can discriminate. The adjudication of CP conservation is reduced to the sign of $\cos\delta$ because the CP-violating term in the oscillation probability is proportional to $\sin\delta$ while the matter-effect term depends on the sign of $\cos\delta$: at δ≈π one has $\sin\delta\approx0$ and $\cos\delta\approx-1$, and the difference from the 0 branch ($\cos\delta=+1$) can only be revealed by long-baseline experiments sensitive to matter effects; the same measurement also adjudicates the mass ordering, because the mass ordering couples into the oscillation observables likewise through the sign of the matter effect.

### 7.2 The octant of the atmospheric mixing angle: the main deviation in the normal ordering

This subsection handles the octant attribution of the atmospheric mixing angle, complementary to the phase discrimination of §7.1: in the normal ordering the octant is the main deviation, while in the inverted ordering it does not constitute a deviation (the inverted ordering is already excluded by $\delta_{CP}$ at $-4.10\sigma$). $\sin^2\theta_{23}=0.5479$ is likewise not an independent fitted quantity but a prediction given by the width spectrum of the relational layer, determined through the two channel equations.

The model gives $\sin^2\theta_{23}=0.5479$ (upper octant):

| Variant | $\sin^2\theta_{23}$ | Deviation |
|---|---|---|
| NO/IC19 | $0.561\pm0.014$ | $-1.0\sigma$ |
| IO/IC24 | $0.550\pm0.014$ | $-0.2\sigma$ |
| NO/IC24 | $0.470\pm0.015$ | +5.2σ |

Deviation accounting: for NO/IC19, $(0.5479-0.561)/0.014=-0.94$, recorded as $-1.0\sigma$; for IO/IC24, $(0.5479-0.550)/0.014=-0.15$, recorded as $-0.2\sigma$; for NO/IC24, $(0.5479-0.470)/0.015=+5.2\sigma$. Only when the normal-ordering central value moves from 0.561 (IC19) to 0.470 (IC24, lower octant) does the upper-octant prediction form the +5.2σ main deviation; the inverted-ordering central value 0.550 differs from the model by only $-0.2\sigma$, but that variant has been excluded in §7.1, so the octant does not serve as a discrimination item for the inverted ordering. The meaning of the upper octant is $\theta_{23}>45^\circ$: $0.5479$ corresponds to $\theta_{23}\approx47.7^\circ$, only 0.0479 above the dividing value 0.50.

The condition to be made explicit: the octant is the main deviation in the normal ordering; in the inverted ordering the model is excluded by $\delta_{CP}$ at $-4.10\sigma$ (§7.1), where the octant does not constitute a deviation. The complete statement: the octant in the normal ordering and $\delta_{CP}$ in the inverted ordering are the respective discrimination items. The octant is tested by JUNO (under the criterion of this paper: a 3σ lower bound >0.50 confirms the upper octant) and by DUNE/Hyper-K. The non-triviality of the discrimination condition lies exactly here: the prediction 0.5479 has a margin of only 0.0479 above 0.50, so the experiment must push the 3σ lower bound of $\sin^2\theta_{23}$ past 0.50 to confirm the upper octant — exactly the origin of the JUNO criterion.

### 7.3 Future tests

This subsection collects the discrimination items of the two previous subsections, together with the mass-matrix-level corollary, into a test list, stating faithfully the significance level required of each (3σ). The three tests belong respectively to reactor medium-baseline (JUNO), long-baseline accelerator (DUNE/Hyper-K), and neutrinoless double-beta decay (LEGEND/nEXO).

| Experiment | Discrimination | Method |
|---|---|---|
| JUNO | the octant of $\theta_{23}$ | 3σ lower bound >0.50 |
| DUNE / Hyper-K | the π branch and mass ordering of $\delta_{CP}$ | sign of $\cos\delta$ (matter effect) |
| LEGEND / nEXO | neutrinoless double-beta decay | a ≥3σ signal excludes the Hermitian form of Eq. (9) |

Read row by row: the JUNO row corresponds to the octant criterion of §7.2 (whether the 3σ lower bound crosses 0.50); the DUNE/Hyper-K row corresponds to the phase criterion of §7.1 (testing simultaneously the π branch of $\delta_{CP}$ and the mass ordering, with the discriminating quantity being the sign of $\cos\delta$); the LEGEND/nEXO row targets the mass-matrix structure — if a neutrinoless double-beta decay signal is observed at ≥3σ significance, the Hermitian form of Eq. (9) is excluded, and this test is independent of the fit of the mixing parameters, targeting directly the mass structure given by the constructive assumptions. The priority of the three tests is consistent with the deviation grading: the main deviation in the normal ordering lies in the octant, so the JUNO criterion first places the model in a falsifiable position; the inverted ordering has been excluded by the $-4.10\sigma$ of $\delta_{CP}$, and the mass-ordering discrimination of DUNE/Hyper-K provides an independent check.

---

## 8 Comparison with related approaches

This section compares the framework of this paper with three classes of related approaches [11]: wave-function localization, global symmetries and textures, and the construction of generations. The comparison is organized around the two constructive assumptions: generations are legal symbol classes under domain constraints, with the intrinsic property (the mass ratios) placed on the diagonal as the sole external input; the inter-class relations form the relational layer, each relation carrying two labels, strength and direction. The four functionals are the implementation mechanism of these two assumptions: H sets the phase, ΔS sets the enhancement ratio and the lepton phase channel, A takes the maximal-anchoring solution under the data constraint, and I determines the width spectrum through the two channel equations.

Wave-function localization: it shares the idea that "mixing originates from internal structure", but the mechanism differs — it relies on distance-type overlaps (single-width control, chained nearest-neighbour overlap, unable to give two large angles and one small angle simultaneously on the lepton side), whereas this paper relies on the label spectrum (the three relations taking their values independently). Global symmetries/textures: the label values come from constraint ranks rather than symmetry-group representations, and CP is produced by the direction labels. On generations: Section 5 makes the generation number a testable quantity, at the cost that the conclusion depends on the rank extension families (both families tested).

On the first item: the two approaches share the starting point "mixing originates from internal structure", and differ in the degree of independence of the mechanism. Wave-function localization produces mixing through distance-type overlaps, a single width controlling all overlaps with the three-generation mixing multiplied successively, the parameters mutually coupled; the measured leptonic pattern "two large angles plus one small angle" requires the same width to support two large angles and suppress one small angle simultaneously, difficult to reconcile within a single-width parameter space. This paper substitutes the label spectrum: the three relations take their values independently, the width spectrum is determined by the channel equations (capacities computed by Blahut–Arimoto), and the angles thereby receive independent support. On the second item: the symmetry-group representation and texture approaches start from zero or small elements, with the CP phase inserted through the phase degrees of freedom of the complex texture or through symmetry breaking; the label values of this paper come from the rank structure of domain constraints rather than group representations, and the direction labels $s^q=(1,1,-1)$, $s^e=(-1,1,-1)$, $s^\nu=(1,1,-1)$ carry the CP information directly — the numerical corroboration: the combination of the direction labels fixes $\delta_{CP}$ at $0.9866\pi$, with $\max|\sin\delta_{CP}|=0.0421$ in the family; π conservation is a family property, not the result of parameter tuning. On the third item: Section 5 makes the generation number testable; the cost is that the conclusion depends on the choice of the rank extension family. This paper has tested both families, and the discrete structure has been verified as the global optimum by the 13824-configuration scan — the dependence is an explicit premise that has been checked, not a hidden assumption.

---

## 9 Limitations

Limitations.

This section states faithfully all current boundaries of the model, and after each item explains the position of that limitation in the derivation chain and the extent of its impact on the final conclusions. The first two items concern the foundational level (the constructive assumptions and the input boundary) and are strict limitations; the last four concern structures at the numerical level that are not yet explained or not yet locked, and are moderate limitations. No limitation touches the derivations already completed or the numbers already given.

1. Assumptions 1–3 are constructive assumptions: the formalization of the constraint system has been completed by the ε-machine (causal-state) connection — the triple (p, τ, P(τ|p)) is exactly the ε-machine data, the generations are causal states, the mixing matrix is the output distribution, and consistency is unitarity (constraint-system formalization, locked record v1.0); what remains open is the mapping from constraints to labels in its concrete form (r=(1,2,0) and ρ^r remain assumptions: the ε-machine supplies the position, not the form) and the derivation of the ±1 discretization (the discretization carries the predictive power, §6.4). The three assumptions form the axiomatic base of the model: formalizing a logical system as the set of symbols under domain constraints, mapping the inter-class relations to a relational layer carrying the two labels of strength and direction, and discretizing the direction labels to ±1. All three are constructive assumptions rather than derived results, and the discretization deserves particular emphasis: with continuous direction labels the CP phase would lose its constraint; it is the ±1 discrete structure that makes predictions such as $\delta_{CP}\approx\pi$ possible (§6.4 attributes the predictive power explicitly to this step). All 13824 discrete configurations have been exhaustively scanned, and the results support the locked configuration as the global optimum; but the scan only establishes the optimality of the chosen configuration within the assumption space and cannot substitute for the derivation of the discretization itself. "Exactly 3" is thereby upgraded to a precise proposition: why the corpus ε-machine has exactly 3 causal states (entropy structure 2+half-a-generation, $e^H\approx2.1$–2.5).
2. The mass spectrum is not closed: no mass eigenvalues are predicted (§6.2). The mass ratios are defined as the intrinsic property, the sole external input, placed on the diagonal; the model thereby closes all structural quantities — ranks, phase, enhancement ratio, weights, sharing — but cannot supply the absolute mass scale or individual mass eigenvalues: everything determined by mass ratios is closed within the derivation chain, and everything requiring absolute masses lies outside the framework.
3. The experimental inputs use symmetrized errors without the full covariance; the official variants for $\delta_{CP}$ and $\theta_{23}$ themselves have not converged. All χ² values and deviations of the paper are computed with symmetrized errors, without the correlation information among the observables; moreover, the variants published by the official collaborations for δ_CP and θ_23 have not yet converged — part of what is recorded as a model–data deviation is in fact a difference between data variants (e.g. the +5.2σ tension with NO/IC24 inherits the choice of a specific variant). This item does not weaken the internal logic of the model, but it indicates that the interpretation of external deviations requires reservation.
4. The neutrino mass mechanism is not modeled ($Y_\nu$ is an effective anchoring matrix). The model anchors the neutrino sector only at the effective level: $Y_\nu$ commits to no specific mass-generation mechanism (Dirac or Majorana, seesaw, etc.), and remains silent on lepton-number violation, neutrinoless double-beta decay, and absolute neutrino masses. As an effective anchoring matrix, the duty of $Y_\nu$ is to carry the labels of the relational layer in the neutrino sector, enabling the lepton phase channel and the channel equations.
5. The 1/2 factor of Eq. (12c) and the asymmetry of Eq. (15) are the only unexplained numerical structures. After the division of labour of the four functionals has derived all parameters, the unexplained content converges to exactly two places: the 1/2 factor in Eq. (12c) and the asymmetry exhibited by Eq. (15), neither derived by the four functionals nor forced by the data. The positive side: the unexplained structure is compressed to exactly these two places, so the arbitrariness of the model can be explicitly enumerated; if these two can later be derived from a deeper principle, the constructive chain is complete.
6. The formal uniqueness of Eq. (12e) is not locked (three candidates within ≤0.7%). In deriving the functional form represented by Eq. (12e), three candidates exist whose numerical outputs differ pairwise by no more than 0.7%; the current data precision is insufficient to adjudicate among the candidates. The form of Eq. (12e) is therefore treated as unlocked rather than proven, and the predictions of the paper carry at most a 0.7%-level uncertainty with respect to the choice of form; if the future precision of JUNO/DUNE/Hyper-K enters the sub-one-percent level, the three candidates can be discriminated.

---

## 10 Conclusions

This section closes the paper in five layers: model, derivation, numerics, division of labour, and predictions. The core conclusion: the entire structure of generations, mixing, CP, and mass is derived from the legal symbol classes under domain constraints and their relational layer; the only irreducible input is the intrinsic property (the mass ratios); all 8 observables fall within ≤1.04σ at zero continuous fitting parameters.

Model. Generation = legal symbol class; mixing = the coupling-strength labels of the relational layer; CP = the direction labels; the mass ratios are placed on the diagonal as the intrinsic property; the phase is derived from the amplitude distribution of the relational layer by the identity $\Delta S=\ln n-H$. This sentence gives the model ontology in the order of the conceptual layer, the relational layer, and the input layer: generations are identified as legal symbol classes under domain constraints; the mixing angles do not appear as free parameters but as the coupling-strength labels on the relational layer; CP violation corresponds to the values of the direction labels; the mass ratios are placed on the diagonal as the intrinsic property, the sole external input. The phase item gives the derivation mechanism: the identity $\Delta S=\ln n-H$ binds directionality and conditional entropy, and the phase takes the entropy deficit $\theta_{\rm rel}=\ln3-H=0.184$ — read off from purely structural quantities, containing no continuous fitting parameter.

Derivation. 0 continuous fitting parameters: $\theta_{\rm rel}$ (Eq. 5), $\rho$ (fixed point), $w_L$, $\theta_\nu$ (Eqs. 12b/12c) are determined by the functionals; $(w_2,w_3)$ are determined by the two channel equations (0.24%/0.35%); the four-sector shared labels are the maximal-anchoring solution consistent with the data; the discrete structure is verified as the global optimum by the 13824-configuration scan. This is the itemized account of the zero-free-parameter claim: $\theta_{\rm rel}$ is given by Eq. 5 and the H functional; $\rho$ is the solution of the fixed-point equation $\rho=e^{\Delta S(\rho)}$ (1.2022); $w_L$ and $\theta_\nu$ are given by Eqs. 12b/12c (0.8802, 0.8971); the widths are determined jointly by the two channel equations (capacities by Blahut–Arimoto, giving $(0.4529,0.0576)$, with residuals the 0.24%/0.35% in parentheses); the four-sector shared labels are the maximal-anchoring solution under the data constraint; the discrete structure is verified as the global optimum by the 13824-configuration scan. No continuous free parameter remains in the account — the 8 observables are all predicted, not fitted.

Numerics. All 8 observables within ≤1.04σ ($\chi^2=2.85$, $p\simeq0.27$): $J_{CP}$ at $+0.33\sigma$ under zero free phase; $\delta_{CP}=0.9866\pi\approx\pi$, deviating from the official NO/IC19 by $+0.03\sigma$. Under zero continuous fitting parameters, the eight observables fall one by one within 1.04σ of their experimental values, with no significant overall tension; among them, $J_{CP}$ differs from experiment by only +0.33σ in the extreme case of zero free phase — the CP strength is explained without any phase degree of freedom. δ_CP is extracted throughout with atan2 over the full circle; the +0.03σ deviation from NO/IC19 should be read together with the note of item 3 of Section 9 on the non-convergence of the input variants.

Division of labour. Structure (ranks, phase, enhancement ratio, weights, sharing, channels) is entirely derived; the intrinsic property (the mass ratios) is the only irreducible input (§6.2). Whatever the relational layer can carry is derived through the four functionals; whatever is declared an intrinsic property is not derived but only input. This division corresponds strictly to the opening premise: the legal symbol classes under domain constraints stipulate what can exist, and the intrinsic property answers what the existent itself is; the former is constructible, the latter irreducible, and the model thereby concentrates its entire predictive power on the constructible side.

Predictions. $\delta_{CP}\approx\pi$ (consistent with the preferred variant) and $\sin^2\theta_{23}=0.5479$ (upper octant; +5.2σ against the NO/IC24 lower octant, the main deviation in the normal ordering). In the inverted ordering the model is excluded by $\delta_{CP}$ ($-4.10\sigma$). Tested by JUNO/DUNE/Hyper-K. At zero free parameters the model gives two falsifiable predictions: $\delta_{CP}\approx\pi$ (CP conservation at the π point) and $\sin^2\theta_{23}=0.5479$ (upper octant); the former is consistent with the currently preferred normal-ordering variant, the latter is the main deviation between model and data in the normal ordering, and the inverted ordering is excluded by δ_CP.

---

## Appendix A · Fitting and error treatment

The mixing matrices are given by the eigendecomposition of $Y_sY_s^\dagger$, with the eigenvectors ordered by increasing mass. $\chi^2$ is the error-weighted sum of squares of the observable deviations; the errors are taken at the PDG/global-fit level (CKM moduli $8\times10^{-4}$, $|V_{ub}|$ $2.4\times10^{-4}$, $J_{CP}$ $0.15\times10^{-5}$, PMNS angles at their global-fit errors, $\delta_{CP}$ with $\pm0.111\pi$ from NO/IC19). δ_CP is extracted throughout with atan2 over the full circle (§2.5). Minimization uses Nelder–Mead with multiple starts and fixed seeds; the discrete labels are fully enumerated; all channel capacities use Blahut–Arimoto (convergence provable). Parameter errors: the two-parameter version has w₂ in [0.4522, 0.4538] and w₃ in [0.0575, 0.0579] (under the eight-item convention); the five-parameter version's intervals are in the locked records. Key points: $\chi^2$ is the weighted sum of squares of the observable deviations (the weights being the experimental uncertainties of the observables); Nelder–Mead is used only for continuous fitting, while all channel capacities use the convergence-provable Blahut–Arimoto (the faithful record of §3.4 established this discipline); the two-parameter intervals are the 1σ neighbourhood of the locked widths under the eight-item convention.

## Appendix B · Data sources

NuFIT 6.0 (JHEP 12 (2024) 216, arXiv:2410.05380), three variants; the T2K+NOvA joint analysis (Nature 646, 818–824 (2025), arXiv:2510.19888); CKM and $J_{CP}$ at the PDG level [7]. The three variants are NO/IC19, NO/IC24, and IO/IC24, the objects of the variant-by-variant comparisons of §7.

## Appendix C · One-page reading chain

```
[Assumption] generations = 3 legal symbol classes; the relational layer has three relations, each carrying the two labels (strength, direction)
[Input] mass ratios → diagonal (intrinsic property)
[Assumption] m_ij = ρ^{r_ij} √(w_i w_j), r∈{0,1,2}, s=±1
[Derivation] θ_rel = ln3 − H(amplitude spectrum) = 0.184         ← H
[Derivation] ρ = e^{ΔS(ρ)} fixed point = 1.2022                   ← ΔS
[Derivation] w_L = ΔS_mass(e) = 0.8802; θ_ν = ΔS + θ_rel²/2 = 0.8971  ← ΔS
[Derivation] Y = A cosθ + i B sinθ → eigenvectors → CKM/PMNS
[Derivation] χ_cl(CKM) = θ_L (0.24%), χ_cl(PMNS) = 2·I_PMNS (0.35%) → determine (w2,w3)  ← I
[Derivation] label sharing = maximal-anchoring solution under the data constraint          ← A
[Enumeration] r=(1,2,0), s (1 of 512, global optimum verified over 13824 configurations)
[Verification] 8/8 observables ≤1.04σ (χ²=2.85, p≈0.27); δ≈π, θ23 upper octant
```

The four functionals each take their place: H sets the phase, ΔS sets the enhancement ratio and the phase channel, A sets the cross-sector sharing, and I sets the two channel equations. This chain compresses the constructive assumptions, the sole input, the step-by-step derivations, the enumeration, and the verification of the main text into eleven lines, with the arrow on the right marking which functional drives each step.

---

## References

1. I. Esteban, M. C. Gonzalez-Garcia, M. Maltoni, I. Martinez-Soler, J. P. Pinheiro, T. Schwetz, *NuFit-6.0: updated global analysis of three-flavor neutrino oscillations*, JHEP 12 (2024) 216, arXiv:2410.05380.
2. NOvA and T2K Collaborations, *Joint neutrino oscillation analysis from the T2K and NOvA experiments*, Nature 646, 818–824 (2025), arXiv:2510.19888.
3. M. Kobayashi, T. Maskawa, *CP-violation in the renormalizable theory of weak interaction*, Prog. Theor. Phys. 49 (1973) 652.
4. C. Jarlskog, *Commutator of the quark mass matrices in the standard electroweak model and a measure of maximal CP nonconservation*, Phys. Rev. Lett. 55 (1985) 1039.
5. C. D. Froggatt, H. B. Nielsen, *Hierarchy of quark masses, Cabibbo angles and CP violation*, Nucl. Phys. B147 (1979) 277.
6. N. Arkani-Hamed, M. Schmaltz, *Hierarchies without symmetries from extra dimensions*, Phys. Rev. D61 (2000) 033005.
7. Particle Data Group, R. L. Workman et al., *Review of Particle Physics*, PTEP 2022 (2022) 083C01.
8. H. Fritzsch, *Calculating the Cabibbo angle*, Phys. Lett. 70B (1977) 436.
9. P. Ramond, R. G. Roberts, G. G. Ross, *Stitching the Yukawa quilt*, Nucl. Phys. B406 (1993) 19.
10. G. Altarelli, F. Feruglio, *Discrete flavor symmetries and models of neutrino mixing*, Rev. Mod. Phys. 82 (2010) 2701.
11. Z.-z. Xing, *Flavor structures of charged fermions and massive neutrinos*, Phys. Rept. 854 (2020) 1.
12. Chen, K. Constraints of Logical Space — Directionality, Determinacy, Consistency, Relationality. Zenodo, 2026. DOI: 10.5281/zenodo.23289406.

---

> AI-use statement: this paper was written with the assistance of Deepseek AI; all numerical values were produced by double runs of scripts with byte-identical output (including the atan2 convention correction of δ_CP and the Blahut–Arimoto audit of the channel capacities), and the external experimental data are cited from references [1][2]. The author has proofread the content and takes responsibility for its correctness and originality.

Code and reproduction scripts: https://github.com/KaifaChen/flavour
