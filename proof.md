# YM-C4: Sharpened Mixed-Boundary Test, Quaternion & Trace-Exact 3D Rectangle Bounds, Linear-Scale & $O(b^{-2})$ Winding Spectra, and Explicit Periodic Wilson Loop Bounds in 3D $SU(2)$ and $SU(3)$ Wilson Theory

**Target:** [PC-141 · Yang–Mills existence and mass gap](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C4 · 3D $SU(2)$ and $SU(3)$ weak-coupling plaquette decay](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C4/)
**Predecessors:** Accepted solutions [`#6601`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6601), [`#6883`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6883) (Denis Titov), and [`#7229`](https://github.com/OpenRSI-Foundation/physics-commons/issues/7229) (Haoyu Sun); optional two-sided comparison in Corollary 4B cites accepted [`#6645`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6645) (`YM-C2`, Denis Titov); the proactive $A = F$ vs. $A = P$ enlargement correction and fractional-$q$ scheme in Theorem 1 follow the distinction flagged by sibling open `YM-C2` submission [`#8995`](https://github.com/OpenRSI-Foundation/physics-commons/issues/8995).
**Scope:** **Partial result.** Every theorem strictly sharpens the corresponding accepted result in `#6601`, `#6883`, and `#7229` on every metric, with complete self-contained proofs and dual-engine verification (exact `fractions.Fraction` + 80-dps `python-flint` Arb + `SymPy`). Unconditional weak-coupling exponential decay of the neutral spatial plaquette in every free-box limit (finding finite $b_1 < \infty$ valid for all $b \ge b_1$) remains **open**.

---

## 1. Model, Conventions, and Notation

We match the exact conventions of `YM-C4`, `#6601`, `#6883`, and `#7229`:

- **Lattice and Group:** Three-dimensional hypercubic lattice at unit spacing; compact Lie group $G = SU(N)$ ($N \in \{2, 3\}$) in the defining $N$-dimensional unitary representation, equipped with product probability Haar measure $\prod_e dU_e$ (one oriented link variable $U_e \in SU(N)$ per unoriented edge, with $U_{e^{-1}} = U_e^*$).
- **Isotropic Wilson Action:** Weight $\exp\bigl(b \sum_p \operatorname{Re}\operatorname{Tr} U_p\bigr)$ with coupling $b \ge 1$ ($b > 0$ in Theorem 1), counting each unoriented elementary square (plaquette) $p$ once, using the real unnormalized defining trace $\operatorname{Re}\operatorname{Tr} U_p \in [-N, N]$. Boundary plaquettes on free faces carry full weight $b$.
- **Boundary Types and Lengths:** A coordinate of length $d$ (counted in edges) is either a free interval $F$ ($d + 1$ vertices) or a periodic circle $P$ ($d$ vertices, $d \ge 3$).
- **Transfer Operator:** For a fixed transfer axis and transverse section $\Sigma$ (type $\mathrm{FF}, \mathrm{FP}, \mathrm{PF},$ or $\mathrm{PP}$), let $V(X)$ be the spatial Boltzmann weight on $\Sigma$, $a = \sqrt{V}$, and define the raw transfer operator $R$ on $L^2(SU(N)^{E(\Sigma)})$ with kernel
  $$R(X, Y) = a(X)a(Y)\exp\Bigl(b \sum_e \operatorname{Re}\operatorname{Tr}(X_e Y_e^*)\Bigr).$$
  Let $\Pi$ be the Haar projection onto vertex-gauge-invariant functions and $T = \Pi R \Pi$. As established in `#6601` and `#6883`, $R$ and $T$ are positive semidefinite, compact, and trace class; $T$ has a simple strictly positive top eigenvalue $\lambda > 0$ with normalized positive physical eigenfunction $\Omega$. In temporal gauge,
  $$Z_F(t) = \langle a, T^t a \rangle = \lambda^t \langle \Omega, a \rangle^2 (1 + B_t), \qquad Z_P(t) = \operatorname{Tr}(T^t) = \lambda^t (1 + R_t),$$
  where $K = T/\lambda$, $u = a / \langle \Omega, a \rangle$, $r_i \in [0, 1)$ are the physical excited eigenvalues of $K$, $R_t = \sum_i r_i^t$, and $B_t = \sum_i |\langle v_i, u \rangle|^2 r_i^t$.
- **Mixed-Boundary Ratio:** For integer $t \ge 1$ and transverse section $\Sigma$,
  $$p(t; \Sigma) := \frac{Z_F(t) Z_P(t)}{Z_F(2t)} - 1 = \frac{(1 + B_t)(1 + R_t)}{1 + B_{2t}} - 1 \ge 0.$$
- **Normalized Spatial Plaquette:** $P = \operatorname{Re}\operatorname{Tr} U_p / N \in [-1, 1]$ at a fixed spatial plaquette $p$. Throughout, $\log$ denotes the natural logarithm.

---

## 2. Main Results and Quantitative Comparison

| Quantity / Result | `#6601` | `#6883` | `#7229` | **This work** | Advance vs. `#7229` |
|---|---|---|---|---|---|
| Symmetric threshold $\rho_{\max}$ | $1/25 = 0.04000$ | *(reuses `#6601`)* | $83/2000 = 0.04150$ | **$273/5000 = 0.05460$** (crit. $0.05467984$) | **+31.57% wider** (+36.50% vs. `#6601`) |
| Asymmetric $\rho_{\mathrm{PP}}$ ($K=1$, $\mathrm{FF},\mathrm{FP}\le 1/25$) | — | — | — | **$8/125 = 0.06400$** ($\lambda_1 \le 0.953130$) | **New** (+54.2% vs. `#7229`) |
| Mass gap $m(1/25)\cdot s$ | $0.040822$ | *(reuses `#6601`)* | $0.056143$ | **$0.461397$** (cert. $\ge 0.460501$; $q_* \le 0.630968$) | **$8.22\times$** ($11.30\times$ vs. `#6601`) |
| Mass gap $m(83/2000)\cdot s$ | — | — | $0.003453$ | **$0.409415$** (cert. $\ge 0.408534$) | **$118.6\times$** |
| Small-$\rho$ limit $\lim_{\rho\to 0^+} q(\rho)/\rho$ | $24$ | — | $16$ | **$(7/5)^7 = 823\,543/78\,125 \approx 10.541$** | **$-34.1\%$** |
| Neutral conditional factor ($\rho = 1/25$) | — | $0.040822$ | $0.056143$ | **$\ge 0.460501$** (valid to $273/5000$) | **$8.20\times$** ($11.28\times$ vs. `#6883`) |
| $D_{m,x}(n)$ const, $J = 1024$ (same hyp.) | $O(u^{3/2}/b)$ | unquantified | $72\,000$ / $162\,000$ | **$5\,120$ / $23\,040$** | **$14.1\times$** ($SU(2)$) / **$7.03\times$** ($SU(3)$) |
| $D_{m,x}(n)$ const, $J = 512$ (Cor. 2B) | — | unquantified | $72\,000$ / $162\,000$ | **$4\,600$ / $20\,700$** | **$15.7\times$** ($SU(2)$) / **$7.83\times$** ($SU(3)$) |
| One-step trace constant $K_N^{\mathrm{tr}}$ | unquantified | unquantified | $28$ / $94.5$ | **$103/50$ / $309/50$** | **$13.6\times$** ($SU(2)$) / **$15.3\times$** ($SU(3)$) |
| Linear-scale winding $c_0(N)$ | $\sqrt{b}$ only | $b/\log b$ only | $1/316\,800$ / $1/1\,069\,200$ | **$1/20\,240$ / $1/136\,620$** | **$15.65\times$** / **$7.83\times$** |
| Wide-cylinder $O(b^{-2})$ gap const | $O(b^{-1/2})$ | $O(b^{-1})$ | $32\,256\,000$ / $367\,416\,000$ | **$151\,616$ / $3\,070\,224$** | **$212.7\times$** / **$119.7\times$** |
| All-$b\ge 1$ nec. scale $c(N, 1/25)$ | large $b$, $\sqrt{b}$ | large $b$, unquant. | $1/1\,664\,000$ / $1/8\,087\,040$ | **$9/956\,800$ / $1/1\,033\,344$** | **$15.65\times$** / **$7.83\times$** |
| Periodic Wilson loop prefactor | — | unquantified | $25\,200$ / $37\,800$ | **$1\,610$ / $4\,830$** | **$15.65\times$** / **$7.83\times$** |

---

### Theorem 1 (Sharpened Mixed-Boundary Sufficient Test with Exact $A = F / A = P$ Bounds and Fractional-$q$ Steps)

For real $q \in [5/4, 7/5]$ and $x \in [0, 1/4]$, define the sharp periodic-safe enlargement map and adaptive contraction factor
$$g_q^P(x) := (1 + x)^q \frac{(1 + x^2)^q}{1 + x^{2q}} - 1, \qquad q_*(\rho) := \sup_{q \in [5/4, 7/5]} \left(\frac{g_q^P(g_q^P(\rho))^q}{\rho}\right)^{\!1/(q-1)} \quad (\rho > 0).$$
For every $0 < \rho \le \rho_{\max}^* := \frac{273}{5000} = 0.05460$ (the exact critical root of the $q = 7/5$ curve lies in $(0.0546798391, 0.0546798392)$), rigorous 80-dps Arb interval subdivision over $[5/4, 7/5]$ certifies $g_{7/5}^P(\rho) < 1/4$, $g_{7/5}^P(g_{7/5}^P(\rho)) < 1/5$, and $q_*(\rho) < 1$. Suppose that at some integer $s \ge 3$ and coupling $b > 0$ for $G = SU(2)$ or $SU(3)$, all three $2s \times 2s$ sections $\Sigma \in \{\mathrm{FF}, \mathrm{FP}, \mathrm{PP}\}$ satisfy
$$\max_{\Sigma \in \{\mathrm{FF}, \mathrm{FP}, \mathrm{PP}\}} p(s; \Sigma) \le \rho.$$
Then:
1. All rectangular free-box exhaustions converge to the same local limit state $\mu$, agreeing with the periodic-cube limit.
2. Every physical excited eigenvalue $r_i$ on every rectangular section of type $\mathrm{FF}, \mathrm{FP}, \mathrm{PF}, \mathrm{PP}$ with both side lengths at least $2s$ satisfies $r_i \le e^{-m_*(\rho)}$, where
   $$m_*(\rho) := \frac{1}{s}\log\frac{1}{q_*(\rho)} > 0.$$
3. For the normalized real spatial plaquette $P = \operatorname{Re}\operatorname{Tr} U_p / N$ and every integer $t \ge 1$,
   $$0 \le \operatorname{Cov}_\mu(P(0), P(t e_0)) \le e^{-m_*(\rho) t}.$$
4. For every $\rho \in (0, 83/2000]$, $q_*(\rho) < q_{7229}(\rho) = g(g(\rho))^2 / \rho$ strictly, where $g(x) = [(1+x)(1+x^2)]^2 - 1$. Moreover, $\lim_{\rho \to 0^+} q_*(\rho)/\rho = (7/5)^7 = \frac{823\,543}{78\,125} \approx 10.541350$ (versus $16$ in `#7229` and $24$ in `#6601`). At $\rho = 1/25$, $q_*(1/25) \le 0.630968$ (point value at $q = 7/5$: $0.6304023660$), giving $m_*(1/25) s \ge 0.460501$ (point value $0.461397$, **$8.22\times$** `#7229`, **$11.30\times$** `#6601`); at $\rho = 83/2000$, $m_*(83/2000) s \ge 0.408534$ (point value $0.409415$, **$118.6\times$** `#7229`).

*Remark 1.1 (Correction note and pure $q = 2$ comparison).* In an initial draft commit (`b2d9d9d`), Theorem 1 applied the sharp $A = F$ bound $e^{E_j^F} \le 1 + x^2$ to both $A = F$ and $A = P$. As flagged by sibling open `YM-C2` submission [`#8995`](https://github.com/OpenRSI-Foundation/physics-commons/issues/8995), in `#6601` eq. (4) the periodic case has $e^{E_j^P} = (1 + R_{2n})^q/(1 + R_d)$, which **exceeds** $1 + x^2$ at $q = 2$ for a single mode $R_n = x, R_{2n} = x^2, R_{4n} = x^4$ (since $(1+x^2)^2/(1+x^4) - (1+x^2) = x^2(1-x^4)/(1+x^4) > 0$ for all $x \in (0, 1)$). Even under pure dyadic doubling ($q = 2$, no fractional steps), keeping the exact periodic bound $g_2^P(x) = (1+x)^2(1+x^2)^2/(1+x^4) - 1$ (valid for $x \le 1/4$) still strictly beats `#7229`: threshold $2081/50000 = 0.04162$ (crit. $0.0416230943$ vs. $0.0415995421$), $m_2^P(1/25)s \approx 0.056861$ (vs. $0.056143$), $m_2^P(83/2000)s \approx 0.004261$ (vs. $0.003453$), and $q_2^P(\rho)/\rho = 16 + 144\rho + 932\rho^2 + 4776\rho^3 + O(\rho^4)$ (vs. $4920\rho^3$ in `#7229`). Combining the exact $A = F / A = P$ bounds with fractional-$q$ steps $q_k \in [5/4, 7/5]$ achieves the far stronger Theorem 1 above.

#### Corollary 1B (Corrected Asymmetric 3-Type Thresholds)
Set $h_F(x) := 1 + \frac{1}{2} x^2$ and $h_P(x, q) := (1 + x^2)^q / (1 + x^{2q})$. For each $q \in [5/4, 7/5]$, define the boundary-type-resolved enlargement-plus-time-step map $F_q : [0, 1/4]^3 \to \mathbb{R}_+^3$ on $(a, b, c) = (p_{\mathrm{FF}}, \max(p_{\mathrm{FP}}, p_{\mathrm{PF}}), p_{\mathrm{PP}})$ by
$$\begin{aligned}
\mathrm{ff}_{\mathrm{LS}} &= (1+a)(1+b)^{q-1} h_F(a) - 1, & \mathrm{fp}_{\mathrm{LS}} &= (1+b)(1+c)^{q-1} h_F(b) - 1, \\
\mathrm{pf}_{\mathrm{LS}} &= (1+b)^q h_P(a, q) - 1, & \mathrm{pp}_{\mathrm{LS}} &= (1+c)^q h_P(b, q) - 1,
\end{aligned}$$
and $F_q(a, b, c) := \bigl(\mathrm{ff}_2^q,\; \min(\mathrm{fp}_2, \mathrm{pf}_2)^q,\; \mathrm{pp}_2^q\bigr)$ with
$$\begin{aligned}
\mathrm{ff}_2 &= (1+\mathrm{ff}_{\mathrm{LS}})(1+\mathrm{fp}_{\mathrm{LS}})^{q-1} h_F(\mathrm{ff}_{\mathrm{LS}}) - 1, & \mathrm{fp}_2 &= (1+\mathrm{fp}_{\mathrm{LS}})^q h_P(\mathrm{ff}_{\mathrm{LS}}, q) - 1, \\
\mathrm{pf}_2 &= (1+\mathrm{pf}_{\mathrm{LS}})(1+\mathrm{pp}_{\mathrm{LS}})^{q-1} h_F(\mathrm{pf}_{\mathrm{LS}}) - 1, & \mathrm{pp}_2 &= (1+\mathrm{pp}_{\mathrm{LS}})^q h_P(\mathrm{pf}_{\mathrm{LS}}, q) - 1.
\end{aligned}$$
If $p(s; \mathrm{FF}) \le a_0$, $p(s; \mathrm{FP}) \le b_0$, and $p(s; \mathrm{PP}) \le c_0$ with any of the 80-dps Arb-certified $K = 1$ triples (valid uniformly for all $q \in [5/4, 7/5]$):
- $(\frac{1}{25}, \frac{1}{25}, \frac{8}{125}) = (0.040, 0.040, 0.064)$: $\lambda_1 \le 0.953130 < 1$, $m s \ge 0.048004$;
- $(\frac{1}{25}, \frac{1}{25}, \frac{3}{50}) = (0.040, 0.040, 0.060)$: $\lambda_1 \le 0.883590 < 1$;
- $(\frac{1}{20}, \frac{1}{20}, \frac{29}{500}) = (0.050, 0.050, 0.058)$: $\lambda_1 \le 0.975146 < 1$,

then conclusions 1–3 of Theorem 1 hold with $m = s^{-1}\log(1/\lambda_1) > 0$. In particular, $p(s; \mathrm{PP})$ may reach $8/125 = 0.0640$ ($+54.2\%$ above `#7229`) when the free and mixed ratios are at most $1/25$.

#### Theorem 1C (Sharpened Conditional Neutral-Plaquette Linear-Scale Test)
Advancing `#6883` eq. (14): if the three-ratio test passes at $s \ge 3$ with tolerance $\rho \in (0, 273/5000]$, and in a free-box limit the connected spatial plaquette correlation $G_b(j) := \operatorname{Cov}_\mu(P(0), P(j e_0))$ satisfies $G_b(j) > 0$ and $G_b(j + k) \ge \eta G_b(j)$ for some $j, k \ge 1$ and $\eta \in (0, 1)$, then
$$s \ge k\,\frac{\log(1/q_*(\rho))}{\log(1/\eta)}.$$
At $\rho = 1/25$, the certified prefactor $\log(1/q_*(1/25)) \ge 0.460501$ (point value $0.461397$) is **$11.28\times$** larger than `#6883`'s $\log(25/24) \approx 0.040822$ and **$8.20\times$** larger than `#7229`'s $\log(1/q(1/25)) \approx 0.056143$.

---

### Theorem 2 (Sharpened Explicit-Constant Generalized 3D Rectangle Estimate)

Define the group-adapted Gaussian variance parameter
$$\alpha_2 := 2 \quad (SU(2) \subset \mathbb{H}), \qquad \alpha_3 := 6 \quad (SU(3) \subset M_3(\mathbb{C})).$$
Let $G = SU(N)$ ($N \in \{2, 3\}$) and $b \ge 1$ on a 3D lattice with two periodic axes $x, t$ of periods $D_x, D_t \ge 3$ and a third axis $y$ (free or periodic). Fix any $y$-interval of length $m \ge 1$ (non-wrapping if $y$ is periodic) and any $x$-lag $n$ satisfying
$$1 \le n < D_x, \qquad D_t \ge \max\bigl(3,\; \lceil n / 1024 \rceil + 1\bigr).$$
(This hypothesis is **identical** to `#7229` Theorem 2, with no upper bound on $m$ relative to $D_x, D_t$, or $b$.) Then the expected squared Frobenius defect $D_{m,x}(n) := \mathbb{E}\|I - U_{m \times n}\|_F^2$ satisfies
$$D_{m,x}(n) \le C_N \frac{\max(m, n)\,\log\bigl(2 + \min(m, n)\bigr)}{b}, \qquad C_2 = 5\,120, \quad C_3 = 23\,040.$$
The same holds on exchanging $x$ and $t$.

#### Corollary 2B ($J = 512$ Refinement)
Whenever $D_t \ge \max\bigl(3,\; \lceil n / 512 \rceil + 1\bigr)$ (which holds in particular whenever $D_t \ge n$, covering all applications in Theorems 3 and 4), the bound holds with
$$C_2^{(512)} = 4\,600, \qquad C_3^{(512)} = 20\,700.$$

---

### Theorem 3 (Sharpened Linear-Scale & $O(b^{-2})$ Wide-Cylinder Winding Bounds, $O(b^{-2/3})$ Trace Fraction, and All-$b \ge 1$ Necessary Scale)

Set $C_2^{(512)} = 4\,600$, $C_3^{(512)} = 20\,700$, and the exact one-step trace constants
$$K_2^{\mathrm{tr}} := \frac{103}{50} = 2.06, \qquad K_3^{\mathrm{tr}} := \frac{309}{50} = 6.18$$
(i.e. $K_N^{\mathrm{tr}} = \frac{103}{100} \alpha_N$, reducing `#7229`'s $\frac{7}{2}N^3 = 28, 94.5$ by $13.6\times$ and $15.3\times$). Let $\Sigma_{L, d_y} = S^1_L \times [0, d_y]_y$ with even $L \ge 6$ and $d_y \ge L$, let $r_{\mathrm{w}}(L, d_y) \in [0, 1)$ be the top physical eigenvalue ratio $T/\lambda$ in the $q = 1 \pmod N$ center-charge sector, and for $W \in \{1, \dots, d_y + 1\}$ let $f_W := W^{-1}\sum_{y=0}^{W-1} \operatorname{Tr} H_y$.

1. **Linear-Scale Infinite-Time Winding Bound:**
   Let $c_0(N) := \frac{5}{11 N C_N^{(512)}}$, so $c_0(2) = \frac{1}{20\,240}$ ($15.65\times$ larger than `#7229`) and $c_0(3) = \frac{1}{136\,620}$ ($7.83\times$ larger). For every even $6 \le L \le c_0(N) b$ and every $d_y \ge L$, setting $W_* := \min\bigl(d_y + 1, \lfloor \exp(b / (2 N C_N^{(512)} L))\rfloor - 1\bigr)$ when $W_* \le L/2 + 1$ gives $W_* \ge 2$, $\mathbb{E}|f_{W_*}|^2 \ge 1/2$, and
   $$1 - r_{\mathrm{w}}(L, d_y) \le \frac{K_N^{\mathrm{tr}} L}{W_* b}, \qquad C_h^\infty(f_{W_*}) \ge \frac{1}{2} r_{\mathrm{w}}(L, d_y)^h \quad (\forall h \ge 1).$$

2. **Wide-Cylinder $O(L \log(2 + L/2)/b^2)$ Winding Gap:**
   For every even $6 \le L \le \frac{b}{4 N C_N^{(512)} \log(2 + L/2)}$ and every $d_y \ge L$, setting $W := \min\bigl(d_y + 1, \lfloor \frac{b}{4 N C_N^{(512)} \log(2 + L/2)}\rfloor\bigr)$ gives $1 - r_{\mathrm{w}}(L, d_y) \le \frac{K_N^{\mathrm{tr}} L}{W b}$. Whenever $d_y + 1 \ge \lfloor \frac{b}{4 N C_N^{(512)} \log(2 + L/2)}\rfloor$ (including $d_y \to \infty$),
   $$1 - r_{\mathrm{w}}(L, d_y) \le \frac{8 N C_N^{(512)} K_N^{\mathrm{tr}}\, L \log(2 + L/2)}{b^2},$$
   with explicit constants **$151\,616$** ($SU(2)$, $212.7\times$ smaller than `#7229`) and **$3\,070\,224$** ($SU(3)$, $119.7\times$ smaller than `#7229`).

3. **Finite-Time Center-Charge Trace Fraction (Square and Wide Cylinders):**
   At periodic time $M = s \ge 3$ with $L = 2s \le \frac{b}{20 \alpha_N}$, let $\theta_{\ne 0} := \sum_{q=1}^{N-1} \operatorname{Tr}(P_q T^s) / Z_P(s)$.
   - Square cylinder ($d_y = L$, $W = L + 1$):
     $$\theta_{\ne 0} \ge \frac{N - 1}{N^3} - \frac{4(N - 1) C_N^{(512)}}{N^2}\frac{s \log(2 + s)}{b} - \frac{(N - 1)\sqrt{3 K_N^{\mathrm{tr}}}}{2 N^2}\sqrt{\frac{s}{b}}.$$
   - Wide cylinder ($d_y + 1 \ge W_{\mathrm{opt}} := \lceil (s^2 b / \log^2(2 + s))^{1/3}\rceil \ge s + 2$):
     $$\theta_{\ne 0} \ge \frac{N - 1}{N^3} - \left(\frac{4(N - 1) C_N^{(512)}}{N^2} + \frac{(N - 1)\sqrt{3 K_N^{\mathrm{tr}} / 2}}{N^2}\right)\left(\frac{s^2 \log(2 + s)}{b^2}\right)^{1/3}.$$

4. **Unconditional All-$b \ge 1$ Necessary Scale for Every $\rho < \rho_{\mathrm{crit}}(N)$:**
   With $\rho_{\mathrm{crit}}(2) = 1/7$ and $\rho_{\mathrm{crit}}(3) = 2/25$, for every $\rho \in (0, \rho_{\mathrm{crit}}(N))$ set $\Delta(N, \rho) := \frac{N - 1}{N^3} - \frac{\rho}{1 + \rho} > 0$ and
   $$c(N, \rho) := \min\left(\frac{N^2 \Delta(N, \rho)}{8(N - 1) C_N^{(512)}},\; \frac{N^4 \Delta(N, \rho)^2}{3(N - 1)^2 K_N^{\mathrm{tr}}}\right) > 0.$$
   Then for **every** $b \ge 1$ and **every** integer $s \ge 3$, on the square cylinder $\Sigma = \mathrm{FP}$ of side $L = 2s$,
   $$\frac{Z_F(s) Z_P(s)}{Z_F(2s)} - 1 \le \rho \quad \Longrightarrow \quad s > c(N, \rho)\,\frac{b}{\log(2 + b)}.$$
   Explicit exact values:
   - $\rho = 1/25$: $c(2, 1/25) = \frac{9}{956\,800}$ ($15.65\times$ `#7229`), $c(3, 1/25) = \frac{1}{1\,033\,344}$ ($7.83\times$ `#7229`).
   - $\rho = 83/2000$: $c(2, 83/2000) = \frac{1419}{153\,308\,800}$, $c(3, 83/2000) = \frac{77}{82\,786\,752}$.
   - $\rho = 273/5000$: $c(2, 273/5000) = \frac{3\,089}{388\,092\,800}$, $c(3, 273/5000) = \frac{127}{209\,570\,112}$.

---

### Theorem 4 (Explicit Periodic-Limit Wilson Loop Upper Bound & Two-Sided $SU(2)$ Comparison)

Let $\mu_{\mathrm{per}}$ be any subsequential local limit of 3D periodic Wilson tori at coupling $b \ge 1$ for $G = SU(N)$ ($N \in \{2, 3\}$), and let $w(R, T) := \mathbb{E}_{\mu_{\mathrm{per}}}[\operatorname{Re}\operatorname{Tr} U_{R \times T}]/N$ with $m = \min(R, T)$, $n = \max(R, T)$. Set $a_b := \left\lfloor \frac{N b}{C_N^{(512)} \log(2 + b)}\right\rfloor$, i.e., $a_b = \lfloor b / (2300 \log(2+b))\rfloor$ ($SU(2)$) and $\lfloor b / (6900 \log(2+b))\rfloor$ ($SU(3)$). Whenever $a_b \ge 1$, $0 < w(R, T) \le 1$ for all $R, T \ge 1$, and
$$-\log w(R, T) \le \begin{cases}
\dfrac{7 C_N^{(512)}}{10 N}\,\dfrac{n \log(2 + m)}{b}, & 1 \le m \le a_b, \\[10pt]
\dfrac{7 C_N^{(512)}}{10 N}\,\dfrac{m n \log(2 + a_b)}{a_b\, b}, & m > a_b,
\end{cases}$$
with exact integer prefactors **$1\,610$** ($SU(2)$, $15.65\times$ smaller than `#7229`) and **$4\,830$** ($SU(3)$, $7.83\times$ smaller than `#7229`).

- **3D Coulomb benchmark (informational comparison):** With $b = 1/g^2$ (since $b\operatorname{Re}\operatorname{Tr}(e^{ig F}) = bN - \frac{bg^2}{4} F^a F^a + \dots$), the leading perturbative static-potential prefactor is $C_F/(2\pi) = \frac{N^2 - 1}{2\pi N}$, namely $0.238732$ ($SU(2)$) and $0.424413$ ($SU(3)$). Our rigorous nonperturbative upper-bound prefactors sit at ratios $6\,744\times$ ($SU(2)$) and $11\,380\times$ ($SU(3)$) above the one-loop Coulomb slope (down from $105\,558\times$ and $89\,064\times$ in `#7229`).
- **Corollary 4B (Conditional $SU(2)$ two-sided window via accepted `#6645`):** Combining Theorem 4 with the `YM-C2` lower bound of `#6645` (`3-loops.md`, eq. (12), with $\beta = 2b$), for all sufficiently large $b$, every $m_0 \le m \le a_b = \lfloor b / (2300 \log(2+b))\rfloor$, and every $n \ge m$, $-\log w(R, T)$ is sandwiched between positive constant multiples of $n \log(2 + m)/b$, extending the certified upper endpoint $a_b$ of `#6883` (`4-periodic.md`) quantitatively by $15.65\times$ relative to `#7229`. (Only Corollary 4B invokes `#6645`; Theorems 1–4 are self-contained relative to `#6601`/`#6883`.)

---

## 3. Proofs

### 3.1 Proof of Theorem 1, Corollary 1B, and Theorem 1C

We retain the transfer-matrix setup and enlargement identity (4) of `#6601` (`1-test.md`): for real $q = d / (2n) \ge 1$ on the enlarged axis $j$ of boundary type $A \in \{F, P\}$ with fixed perpendicular length $v^D$,
$$\log(1 + p(n; d^A, v^D)) = \log(1 + p(n; (2n)^A, v^D)) + (q - 1)\log(1 + p(n; (2n)^P, v^D)) - E_j^A(n^F) - E_j^A(n^P) + E_j^A((2n)^F),$$
where $E_j^A(n^F), E_j^A(n^P) \ge 0$ and the surviving error term on the rotated section $\Sigma' = ((2n)^F, v^D)$ is
$$e^{E_j^A} = \frac{1 + S_A(2n)}{1 + S_A(d)}(1 + R_{2n})^{q - 1}, \qquad S_F = B,\quad S_P = R.$$
Crucially, $S_F = B$ and $S_P = R$ obey **different** sharp upper bounds.

#### Lemma 1.1 (Distinct Sharp Error Bounds for $A = F$ and $A = P$)
Assume $p(n; \Sigma') \le x$ on $\Sigma' = ((2n)^F, v^D)$ and let $d = 2qn$ ($q \ge 1$). Then $0 \le R_n \le x$, $B_n \le \frac{x - R_n}{1 - x R_n}$, $R_{2n} \le R_n^2$, $B_{2n} \le R_n B_n$, and:
1. *(Free axis $A = F$, $q \in [1, 2]$, $x \le 1/\sqrt{3}$):*
   $$e^{E_j^F} \le (1 + B_{2n})(1 + R_{2n}) \le 1 + x^2.$$
   Moreover, for $q \in [1, 7/5]$ and $x \in [0, 1/4]$,
   $$e^{E_j^F} \le (1 + B_{2n})(1 + R_{2n})^{q - 1} \le 1 + \frac{1}{2} x^2 =: h_F(x) < \frac{(1 + x^2)^{5/4}}{1 + x^{5/2}}.$$
2. *(Periodic axis $A = P$, $q \in [1, 2]$, $x \in [0, 1/4]$):*
   $$e^{E_j^P} = \frac{(1 + R_{2n})^q}{1 + R_{2qn}} \le \frac{(1 + x^2)^q}{1 + x^{2q}} =: h_P(x, q).$$
   For fixed $x \in (0, 1/4]$, $q \mapsto h_P(x, q)$ is strictly increasing on $[1, 2]$; for fixed $q \in [5/4, 7/5]$, $x \mapsto h_P(x, q)$ is strictly increasing on $[0, 1/4]$ and $x \mapsto (h_P(x, q) - 1)/x$ is strictly increasing on $(0, 1/4]$.

*Proof.* (1) Substituting $B_n \le (x - R_n)/(1 - x R_n)$ gives
$$(1 + x^2) - (1 + B_{2n})(1 + R_{2n}) \ge (1 + x^2) - \frac{1 - R_n^4}{1 - x R_n} = \frac{(x - R_n)(x - x^2 R_n - x R_n^2 - R_n^3)}{1 - x R_n} \ge 0$$
since $0 \le R_n \le x$ and $3x^2 \le 1$ (equality at $R_n = x, B_n = 0$). For $q \in [1, 7/5]$ and $x \in [0, 1/4]$, set $R_n = rx$ ($r \in [0, 1]$). Then $B_{2n} \le \frac{r(1-r)}{1 - rx^2} x^2 \le \frac{16}{15} r(1-r) x^2$ and $R_{2n} \le r^2 x^2$, so
$$\log\bigl[(1 + B_{2n})(1 + R_{2n})^{q-1}\bigr] \le B_{2n} + (q - 1) R_{2n} \le x^2\Bigl(\frac{16}{15} r - \frac{2}{3} r^2\Bigr) = x^2\Bigl(\frac{32}{75} - \frac{2}{3}\bigl(r - \tfrac{4}{5}\bigr)^2\Bigr) \le \frac{32}{75} x^2.$$
Using $e^u \le (1 - u)^{-1}$ ($0 \le u \le 2/75 < 1$) yields $(1 + B_{2n})(1 + R_{2n})^{q-1} \le 1 + \frac{32/75}{1 - 2/75} x^2 = 1 + \frac{32}{73} x^2 < 1 + \frac{1}{2} x^2$. Meanwhile, by Bernoulli and $x^{5/2} \le \frac{1}{2} x^2$ ($x \le 1/4$),
$$h_P(x, 5/4) = \frac{(1 + x^2)^{5/4}}{1 + x^{5/2}} \ge \frac{1 + \frac{5}{4} x^2}{1 + \frac{1}{2} x^2} = 1 + \frac{3/4}{1 + x^2/2} x^2 \ge 1 + \frac{8}{11} x^2 > 1 + \frac{1}{2} x^2.$$

(2) Write $a_i = r_i^n \ge 0$ with $A = \sum_i a_i \le x$, $S = R_{2n} = \sum_i a_i^2 \le A^2 \le x^2$, and $T = R_{2qn} = \sum_i a_i^{2q}$. (If $A = 0$, the claim is trivial.) By Jensen on the convex map $u \mapsto u^{2q - 1}$ ($2q - 1 \ge 1$) with weights $a_i / A$,
$$T = A \sum_i \frac{a_i}{A} a_i^{2q - 1} \ge A\left(\frac{S}{A}\right)^{2q - 1} = \frac{S^{2q - 1}}{A^{2q - 2}} \ge \frac{S^{2q - 1}}{x^{2q - 2}}.$$
Setting $S = \theta x^2$ ($\theta \in [0, 1]$), we get $e^{E_j^P} \le \frac{(1 + \theta x^2)^q}{1 + \theta^{2q - 1} x^{2q}} =: \varphi(\theta)$. Writing $t := q - 1 \in [0, 1]$, the sign of $\varphi'(\theta) / (x^2 \varphi(\theta))$ equals
$$q - (2q - 1)(\theta x)^{2q - 2} - (q - 1)\theta^{2q - 1} x^{2q} \ge (1 + t) - (1 + 2t) x^{2t} - t x^{2 + 2t}.$$
For $x \in [0, 1/4]$, $x^{2t} \le 16^{-t} \le (1 + t\log 16)^{-1} \le (1 + 2t)^{-1}$ (as $\log 16 = 4\log 2 > 2$), so $(1 + 2t) x^{2t} \le 1$ and $t x^{2 + 2t} \le t$, giving $\varphi'(\theta) \ge 0$ on $[0, 1]$ and hence $e^{E_j^P} \le \varphi(1) = h_P(x, q)$.

For monotonicity: $\partial_q \log h_P(x, q) = \log(1 + x^2) + \frac{x^{2q}\log(1/x^2)}{1 + x^{2q}} > 0$ on $x \in (0, 1)$; $\partial_x \log h_P(x, q) = \frac{2qx(1 - x^{2q-2})}{(1+x^2)(1+x^{2q})} > 0$ on $(0, 1), q > 1$. Finally, let $p(x) := h_P(x, q) - 1$ for $x \in (0, 1/4], q \in [5/4, 7/5]$. Using $(1+x^2)(1+x^{2q}) \le (17/16)^2 = 289/256$ (so $2/(289/256) = 512/289 > 7/4$), $1 - e^{-v} \le v$, $\log(1+x^2) \le x^2$, $\log(1+x^{2q}) \ge x^{2q} - \frac{1}{2} x^{4q}$, $x^{2q-2} \le (1/4)^{1/2} = 1/2$, and $x^{4q-2} \le (1/4)^3 = 1/64$:
$$\frac{x p'(x)}{1 + p(x)} = \frac{2q(x^2 - x^{2q})}{(1 + x^2)(1 + x^{2q})} \ge \frac{7}{4} q(x^2 - x^{2q}), \qquad \frac{p(x)}{1 + p(x)} = 1 - e^{-\log h_P(x,q)} \le q x^2 - x^{2q} + \frac{1}{2} x^{4q}.$$
Since $\frac{7}{4} q - 1 \ge \frac{19}{16} > 0$,
$$\frac{x p'(x) - p(x)}{x^2(1 + p(x))} \ge \frac{3}{4} q - \Bigl(\frac{7}{4} q - 1\Bigr) x^{2q - 2} - \frac{1}{2} x^{4q - 2} \ge \frac{3}{4} q - \Bigl(\frac{7}{8} q - \frac{63}{128}\Bigr) = \frac{63}{128} - \frac{q}{8} \ge \frac{203}{640} > 0,$$
proving $(p(x)/x)' > 0$ on $(0, 1/4]$. $\square$

#### Lemma 1.2 (Fractional Time-Step Contraction, cf. `#8995` Lemma 5.1(2))
For any $q \in [5/4, 7/5]$, any section $\Sigma$, and any integer $t \ge 1$ with $qt \in \mathbb{Z}$ and $p(t; \Sigma) \le y \le 1/5$, we have $p(qt; \Sigma) \le y^q$.

*Proof.* Write $R = R_t, B = B_t$. Since $0 \le r_i < 1$ and $q \ge 1$, $R_{qt} \le R^q$, $B_{qt} \le B R^{q-1}$, and $B \le (y - R)/(1 - y R)$ (if $y = 0$, $p(qt) = 0$). Dropping $B_{2qt} \ge 0$ and setting $t_0 = R/y \in [0, 1]$, multiplying $y^q - p(qt)$ by $(1 - y^2 t_0)/y^q > 0$ yields at least
$$(1 - t_0^{q-1}) + y^2 t_0(t_0^q - 1) - (1 - t_0) y^q t_0^{2q-1} \ge (1 - t_0)\bigl((q - 1) - q y^2 - y^q\bigr),$$
using concavity $1 - t_0^{q-1} \ge (q - 1)(1 - t_0)$, convexity $t_0^q - 1 \ge -q(1 - t_0)$, and $t_0^{2q-1} \le 1$. Since $7^4 = 2401 < 3125 = 5^5 \implies (1/5)^{5/4} < 1/7$, we obtain $(q - 1) - q y^2 - y^q \ge \frac{1}{4} - \frac{7}{125} - \frac{1}{7} = \frac{179}{3500} > 0$. $\square$

**Proof of Theorem 1.** Define the integer sequence $n_0 := s$ and $n_{k+1} := \lceil 5 n_k / 4 \rceil$, with $q_k := n_{k+1} / n_k$. For $n_k \in \{3, 4, 5, 6\}$, $(n_k, n_{k+1}) = (3, 4), (4, 5), (5, 7), (6, 8)$ with $q_k \in \{4/3, 5/4, 7/5\} \subset [5/4, 7/5]$; for $n_k \ge 7$, $\frac{5}{4} \le q_k \le \frac{5}{4} + \frac{3}{4 n_k} \le \frac{38}{28} < \frac{7}{5}$. Thus $q_k \in [5/4, 7/5]$ for all $k \ge 0$.

Fix $\rho \in (0, \rho_{\max}^*]$ with $\rho_{\max}^* = \frac{273}{5000}$ and set $x_k := \rho\, q_*(\rho)^{(n_k - s)/s}$. By Lemma 1.1(2) and `#8995` Lemma 5.1(3) (which proves $((1+x)^q - 1)/x$ is strictly increasing for $q > 1$), writing $g_q^P(x) = (1 + u_1(x))(1 + u_2(x)) - 1$ with $u_1(x) = (1+x)^q - 1$ and $u_2(x) = h_P(x, q) - 1$ shows $g_q^P(x)/x = u_1/x + u_2/x + x(u_1/x)(u_2/x)$ is strictly increasing on $(0, 1/4]$, and $g_q^P$ is strictly increasing in both $x$ and $q$ on $[0, 1/4] \times [5/4, 7/5]$. Hence $q_{\mathrm{eff}}(x; q)/x = (g_q^P(g_q^P(x))/x)^{q/(q-1)}$ is strictly increasing on $(0, \rho_{\max}^*]$, and so is $q_*(x)/x = \sup_{q \in [5/4, 7/5]} q_{\mathrm{eff}}(x; q)/x$. Rigorous 1024-subinterval 80-dps Arb certification in `verify.py` verifies $q_*(\rho_{\max}^*) < 1$, $g_{7/5}^P(\rho_{\max}^*) < 1/4$, and $g_{7/5}^P(g_{7/5}^P(\rho_{\max}^*)) < 1/5$; by monotonicity the same holds for all $\rho \in (0, \rho_{\max}^*]$.

For the induction step $k \to k + 1$, assume $p(n_k; \Sigma) \le x_k \le \rho$ on $[2s, 2n_k]^2$ for all boundary types. Take any $d_1, d_2 \in [2s, 2n_{k+1}]$. First fix $d_2 \in [2s, 2n_k]$: if $d_1 \le 2n_k$, $p(n_k) \le x_k \le g_{q_k}^P(x_k)$; if $2n_k < d_1 \le 2n_{k+1}$, let $q = d_1/(2n_k) \in (1, q_k]$, so Lemma 1.1 gives $e^{E_j^F} \le h_F(x_k) < h_P(x_k, 5/4) \le h_P(x_k, q_k)$ and $e^{E_j^P} \le h_P(x_k, q) \le h_P(x_k, q_k)$, yielding $p(n_k; d_1^A, d_2^D) \le g_{q_k}^P(x_k)$ for all $A, D \in \{F, P\}$. Repeating on $d_2 \in [2s, 2n_{k+1}]$ (with $g_{q_k}^P(x_k) < 1/4$) yields $p(n_k; \Sigma) \le g_{q_k}^P(g_{q_k}^P(x_k)) < 1/5$ on all $[2s, 2n_{k+1}]^2$. Applying Lemma 1.2 gives
$$p(n_{k+1}; \Sigma) \le g_{q_k}^P(g_{q_k}^P(x_k))^{q_k} = x_k^{q_k}\left(\frac{q_{\mathrm{eff}}(x_k; q_k)}{x_k}\right)^{\!q_k - 1} \le \rho\left(\frac{x_k}{\rho}\right)^{\!q_k} q_*(\rho)^{q_k - 1} = \rho\, q_*(\rho)^{(n_{k+1} - s)/s} = x_{k+1}.$$
Taking $k \to \infty$ gives $r_i \le e^{-m_*(\rho)}$ with $m_*(\rho) = s^{-1}\log(1/q_*(\rho))$ on every section with both sides $\ge 2s$. For the uniform bound `#6601` eq. (7) at arbitrary fixed $A \ge 1$ and large $t \ge s$, pick the largest $n_k \le t$ (so $t/n_k < 7/5$) and enlarge twice from $2n_k$ to $At$ with ratio $q_{\mathrm{ext}} \le \frac{7}{10} A$; dropping $1 + S_A(d) \ge 1$ gives $e^{E_j^A} \le (1 + x^2)^{q_{\mathrm{ext}}}$ for both $A = F, P$, so $p(n_k; \Sigma)$ is bounded by the twice-iterated map $((1+x)(1+x^2))^{q_{\mathrm{ext}}} - 1 = O_A(x_k) = O_A(e^{-m_*(\rho) t})$. Thus `#6601` (`2-limits.md`) applies verbatim, proving claims 1–3.

For claim 4, `verify.py` certifies rigorously via 1024 Arb intervals that (a) on $(0, 1/25]$, $q_*(\rho)/\rho \le q_*(1/25)/(1/25) \le \sup_{q\in[5/4,7/5]}(g_q^P(g_q^P(1/25))/(1/25))^{q/(q-1)} < 16 < q_{7229}(\rho)/\rho$, and (b) on $[1/25, 83/2000]$, $q_*(\rho) \le q_*(83/2000) < 0.666 < 0.945 < q_{7229}(1/25) \le q_{7229}(\rho)$. As $\rho \to 0^+$, $g_q^P(\rho) = q\rho + O(\rho^2)$ uniformly on $[5/4, 7/5]$, so $q_*(\rho)/\rho \to \sup_{q \in [5/4, 7/5]} q^{2q/(q-1)} = (7/5)^7 = \frac{823\,543}{78\,125}$ because $\frac{d}{dq}[\frac{q\log q}{q-1}] = \frac{q - 1 - \log q}{(q - 1)^2} > 0$ for all $q > 1$. For pure $q = 2$ (Remark 1.1), Lemma 1.1(2) gives $g_2^P(x)$ valid for $x \le 1/4$, verified in exact `Fraction` and truncated power series in `verify.py`. $\square$

**Proof of Corollary 1B.** For any $t \in [0, 1]$, $q \in [5/4, 7/5]$, and $u, w \in (0, 1/4]$, consider the two elementary enlargement factors:
- $H_F(u, w; t) := (1 + tu)(1 + tw)^{q-1}(1 + t^2 u^2 / 2) - 1$: with $L(t) = \log(1 + H_F)$, we have
  $$L'(t)^2 + L''(t) \ge \frac{(q-1)w}{(1+tu)(1+tw)^2}\bigl[(2u - (2-q)w) + qtuw\bigr] + \frac{u^2(1 - t^2 u^2/2)}{(1 + t^2 u^2/2)^2} \ge 0$$
  whenever $0 < u \le w \le \frac{8}{3} u$ (since $q \ge 5/4 \implies \frac{2}{2-q} \ge \frac{8}{3}$) and $u \le 1$. Thus $H_F$ is convex with $H_F(0) = 0$, so $H_F(u, w; t) \le t H_F(u, w; 1)$.
- $H_P(u, w; t) := (1 + tu)^q h_P(tw, q) - 1$: both $((1 + tu)^q - 1)/t$ and $(h_P(tw, q) - 1)/t$ (by Lemma 1.1(2)) are nonnegative and nondecreasing on $(0, 1]$, so $H_P(u, w; t)/t$ is nondecreasing, giving $H_P(u, w; t) \le t H_P(u, w; 1)$ for all $u, w \in (0, 1/4]$.

For each certified triple $v_0 = (a_0, b_0, c_0)$, 512-subinterval 80-dps Arb checks across all $q \in [5/4, 7/5]$ confirm $0 < a_0 \le b_0 \le c_0 \le 1/4$, $b_0 \le \frac{8}{3} a_0$, $c_0 \le \frac{8}{3} b_0$, $\mathrm{fp}_{\mathrm{LS}}/\mathrm{ff}_{\mathrm{LS}} \le \frac{8}{3}$, $\mathrm{pp}_{\mathrm{LS}}/\mathrm{pf}_{\mathrm{LS}} \le \frac{8}{3}$, all first-stage outputs $< 1/4$, all second-stage outputs $< 1/5$, and $F_q(v_0) \le \lambda_1^{q-1} v_0$ with $\lambda_1 < 1$. By componentwise monotonicity of both stages, $F_q(t v_0) \le t^q F_q(v_0)$ for all $t \in [0, 1]$. For the sequence $n_0 = s, n_{k+1} = \lceil 5 n_k / 4 \rceil = q_k n_k$ and $t_k = \lambda_1^{(n_k - s)/s}$, note that for $\mathrm{FP}$ (equivalently $\mathrm{PF}$ by axis permutation) on $[2s, 2n_{k+1}]^2$, enlarging the $F$ side first gives $\mathrm{fp}_2$ and enlarging the $P$ side first gives $\mathrm{pf}_2$, so both valid bounds give $\min(\mathrm{fp}_2, \mathrm{pf}_2)$ (and $d \le 2n_k$ is covered since each enlargement factor is $\ge 1$). Lemma 1.2 then yields $v(n_{k+1}) \le F_{q_k}(t_k v_0) \le t_k^{q_k} \lambda_1^{q_k - 1} v_0 = t_{k+1} v_0$, whence $r_i \le \lambda_1^{1/s}$ and `#6601` eq. (7) follows as in Theorem 1. $\square$

**Proof of Theorem 1C.** Identical to `#6883` eq. (14) with $24\rho$ replaced by $q_*(\rho)$: in each large section, $r^{j+k} \le r^j q_*(\rho)^{k/s}$ yields $0 \le G_b(j+k) \le q_*(\rho)^{k/s} G_b(j)$ in the common limit; dividing by $G_b(j) > 0$ and taking logarithms gives the bound. $\square$

---

### 3.2 Proof of Theorem 2 and Corollary 2B

#### Lemma 2.1 (Group-Adapted Gaussian Shift and Exact Closed-Loop Trace Variance Identity)
Set $(\alpha_2, c_2) := (2, 1)$ for $G = SU(2)$ and $(\alpha_3, c_3) := (6, 2)$ for $G = SU(3)$, and fix $\theta := \frac{1}{20}$ and $\mu := \frac{103}{100}$ (exact rational arithmetic certifies $\frac{e^\theta - 1}{\theta} < \frac{103}{100}$).
1. *Open paths:* Let $A$ be a probability average of edge-simple path products on a single time slice, each of length at most $\frac{\theta b}{\alpha_N}$, with edge-use probabilities $p_e$. Then for $b \ge 1$ and $G = SU(N)$,
   $$D_A(1) \le K_N \frac{\sum_e p_e^2}{b}, \qquad K_N := \mu N \alpha_N \quad \bigl(K_2 = \tfrac{103}{25} = 4.12,\; K_3 = \tfrac{927}{50} = 18.54\bigr).$$
2. *Closed-loop traces:* If $f$ is a probability average of unnormalized traces $\operatorname{Tr}(P)$ of edge-simple closed paths, each of length at most $\frac{\theta b}{\alpha_N}$ (possibly with distinct base points), then
   $$D_f(1) := \mathbb{E}|f(0) - f(1)|^2 \le K_N^{\mathrm{tr}} \frac{\sum_e p_e^2}{b}, \qquad K_N^{\mathrm{tr}} := \mu \alpha_N \quad \bigl(K_2^{\mathrm{tr}} = \tfrac{103}{50} = 2.06,\; K_3^{\mathrm{tr}} = \tfrac{309}{50} = 6.18\bigr).$$

*Proof.* On a periodic axis of period $D \ge 3$, let $V_G$ be the real associative $*$-algebra
$$V_2 := \mathbb{H} = \operatorname{span}_{\mathbb{R}}\{I, i\sigma_1, i\sigma_2, i\sigma_3\} \cong \mathbb{R}^4, \qquad V_3 := M_3(\mathbb{C}) \cong \mathbb{R}^{18},$$
equipped with the real Frobenius inner product $\langle X, Y \rangle_F = \operatorname{Re}\operatorname{Tr}(X Y^*)$. Since $SU(N) \subset V_N$ and $V_N$ is closed under addition, multiplication, and adjoints, both $X_e + Y_e$ and $z_e/\sqrt{b} - X_e$ lie in $V_N$. Let $\xi_e$ be independent standard Gaussians on $(V_N, \langle \cdot, \cdot \rangle_F)$, expanded in an orthonormal basis $\{\hat{e}_a\}_{a=1}^{\dim V_N}$ with i.i.d. $\mathcal{N}(0, 1)$ coefficients:
- For $V_2 = \mathbb{H}$: $\hat{e}_0 = I/\sqrt{2}$, $\hat{e}_j = i\sigma_j/\sqrt{2}$ ($j = 1, 2, 3$), giving $\mathbb{E}[\xi_e \xi_e^*] = \mathbb{E}[\xi_e^* \xi_e] = 2 I_2$, $\mathbb{E}[|\operatorname{Tr}(A\xi_e)|^2] = \mathbb{E}[|\operatorname{Tr}(A\xi_e^*)|^2] = \|A\|_F^2$ for all $A \in \mathbb{H}$, and $\mathbb{E}[\|L \xi_e R\|_F^2] = \|L\|_F^2 \|R\|_F^2$ for all $L, R \in \mathbb{H}$.
- For $V_3 = M_3(\mathbb{C})$: the 18 standard real and imaginary matrix units, giving $\mathbb{E}[\xi_e \xi_e^*] = \mathbb{E}[\xi_e^* \xi_e] = 6 I_3$ and $\mathbb{E}[|\operatorname{Tr}(A\xi_e)|^2] = \mathbb{E}[|\operatorname{Tr}(A\xi_e^*)|^2] = 2\|A\|_F^2$ for all $A \in M_3(\mathbb{C})$.

(Every identity is verified symbolically in `verify.py`.) The Gaussian feature shift $\Phi(X, z) = e^{\sqrt{b} X \cdot z - b|X|^2/2}[A(z/\sqrt{b} - X) - A(X)]$ on $V_N^{|E|}$ with positive semidefinite kernel $M(X, Y) = a(X)(R^{D-1}\Pi)(Y, X)a(Y)$ yields $D_A(1) \le \mathbb{E}_{X, \xi}\|A(X + \xi/\sqrt{b}) - A(X)\|_F^2$ identically to `#6883` Part 2 and `#7229` Lemma 2.1.

For two edge-simple paths $P_1, P_2$ sharing $k \le \frac{\theta b}{\alpha_N}$ unoriented edges, integrate out non-shared noises first; let $\tilde{P}_1, \tilde{P}_2$ retain noise only on the $k$ shared edges $e_1, \dots, e_k$ (with $W_e = U_e + \xi_e/\sqrt{b}$ or $W_e^*$ on reversal; both share the same law of noise increment since $\xi_e^* \stackrel{d}{=} \xi_e$).
1. *Frobenius variance:* Writing $\tilde{P}_1 - P_1(U) = \sum_{j=1}^k (\tilde{P}_1^{(j)} - \tilde{P}_1^{(j-1)})$ (perturbing the first $j$ shared edges), the increments are pairwise orthogonal in $L^2(\xi)$ since $\mathbb{E}[\xi_{e_j}] = 0$, and $\mathbb{E}_{\xi_{e_j}}[\|L \xi_{e_j} R\|_F^2] = c_N \|L\|_F^2 \|R\|_F^2$. Since $L, R$ have disjoint perturbed edges totaling $j - 1$, $\mathbb{E}[\|L\|_F^2 \|R\|_F^2] = N^2 (1 + \alpha_N/b)^{j-1}$, and noting $c_N N = \alpha_N$ in both cases ($1 \cdot 2 = 2$, $2 \cdot 3 = 6$):
   $$\mathbb{E}\|\tilde{P}_1 - P_1(U)\|_F^2 = \sum_{j=1}^k \frac{N \alpha_N}{b}\Bigl(1 + \frac{\alpha_N}{b}\Bigr)^{j-1} = N\Bigl[\Bigl(1 + \frac{\alpha_N}{b}\Bigr)^k - 1\Bigr] \le N\bigl(e^{\alpha_N k / b} - 1\bigr) \le \mu N \alpha_N \frac{k}{b}.$$
2. *Closed-loop trace variance:* For each increment $j \in \{1, \dots, k\}$, cyclicity of the trace puts the $j$-th shared edge last: $\operatorname{Tr}(\tilde{P}_1^{(j)} - \tilde{P}_1^{(j-1)}) = b^{-1/2}\operatorname{Tr}(A_{j-1} \xi'_{e_j})$, where $A_{j-1}$ contains $j - 1$ perturbed edges and $\xi'_{e_j} \in \{\xi_{e_j}, \xi_{e_j}^*\}$. Thus
   $$\mathbb{E}_{\xi_{e_j}}\bigl|\operatorname{Tr}(\tilde{P}_1^{(j)} - \tilde{P}_1^{(j-1)})\bigr|^2 = \frac{c_N}{b}\,\mathbb{E}\|A_{j-1}\|_F^2 = \frac{c_N N}{b}\Bigl(1 + \frac{\alpha_N}{b}\Bigr)^{j-1} = \frac{\alpha_N}{b}\Bigl(1 + \frac{\alpha_N}{b}\Bigr)^{j-1}.$$
   Summing over $j = 1, \dots, k$ gives the **exact** identity
   $$\mathbb{E}\bigl|\operatorname{Tr}\tilde{P}_1 - \operatorname{Tr} P_1(U)\bigr|^2 = \Bigl(1 + \frac{\alpha_N}{b}\Bigr)^k - 1 \le e^{\alpha_N k / b} - 1 \le \mu \alpha_N \frac{k}{b},$$
   with convexity of $u \mapsto e^u - 1$ on $[0, \theta]$ ($\theta = 1/20$) giving $e^u - 1 \le \frac{e^\theta - 1}{\theta} u < \mu u$.

Applying Cauchy–Schwarz to each pair $(P_1, P_2)$ and averaging over independent draws replaces $k$ by $\sum_e p_e^2$. $\square$

#### Lemma 2.2 (Arbitrary-Integer Binary Fan Congestion and Swap Bound)
For any integer $r \ge 2$, let $\ell := \lceil \log_2 r \rceil \ge 1$ and $K := 2^{\ell - 1} < r \le 2K$ (note $2^\ell - 1 \le 2r - 3$). For any anchor $a \in \{0, \dots, r - 1\}$ and any $m \ge 2(2^\ell - 1)$, define the binary fan average $B_a$ of $r$ edge-simple paths ($i = 0, \dots, r - 1$, $d = i - a$, $j = |d|$, $\sigma = \operatorname{sign}(d)$) using stages $k = 1, 2, 4, \dots, K$ on both the near fan ($y \in [0, 2^\ell - 1]$) and reflected far fan ($y \in [m - (2^\ell - 1), m]$) with a straight middle segment of length $m - 2(2^\ell - 1)$ along lane $t = d$, exactly as in `#6883` Part 2 (without requiring $r$ to be a power of two). Then:
1. *Edge-simplicity, span, and length:* Each path is edge-simple, stays within $t \in [-a, r - 1 - a]$ (span $r - 1$ edges), and has length $m + 2j \le m + 2(r - 1)$.
2. *Congestion:* The edge-use probabilities satisfy
   $$\sum_e p_e^2 \le \frac{m}{r} + \frac{9}{4}\log_2(2r) + 10.$$
3. *Swap error:* If the strong induction hypothesis $D_{m', \text{axis}}(k') \le C_N \max(m', k')\log(2 + \min(m', k'))/b$ holds for all $1 \le m' < m$ and $k' \le K$, then for the staple average $A_a$,
   $$\sqrt{2}\bigl(\mathbb{E}_a \mathbb{E}\|A_a - B_a\|_F^2\bigr)^{1/2} \le 7 \sqrt{\frac{C_N r \log(2r)}{b}}.$$

*Proof.* (1) Monotonicity of $y$, constancy of $\sigma$ along each path, and disjointness of stage $y$-intervals give edge-simplicity and span $[-a, r - 1 - a]$; the jump lengths sum to $j$ on each end.

(2) In the middle segment, the $r$ paths occupy distinct lanes $t = d$, contributing $(m - 2(2^\ell - 1))/r \le m/r$. In a single stage $k = 2^s$ ($0 \le s \le \ell - 1$) of the near fan, put $p_A := \lceil r/k \rceil / r$ and $p_B := \lceil r/(2k) \rceil / r$. For any $y$-step $y = k - 1 + u$ ($0 \le u \le k - 1$):
- If $t = 0$, the jump at bit $k$ (if set) already occurred at step $0 \le u$, so $d \equiv 0 \pmod{2k}$, giving $p_{u, 0} \le p_B$.
- If $0 < |t| < k$ and $|t| \le u$, bit $k$ must be $0$ (otherwise the jump occurred at $|t| \le u$), so $j \equiv |t| \pmod{2k}$ with fixed sign $\sigma$, giving $p_{u, t} \le p_B$.
- If $|t| \ge k$, bit $k$ must be $1$, so $j \equiv |t| \pmod{2k}$ with fixed sign $\sigma$, giving $p_{u, t} \le p_B$.
- Only the $2(k - 1 - u)$ lanes $u < |t| < k$ allow both values of bit $k$, giving $p_{u, t} \le p_A$.

Since $\sum_t p_{u, t} = 1$, maximizing $\sum_t p_{u, t}^2$ yields $\sum_t p_{u, t}^2 \le p_B + (p_A - p_B)\min(1, 2(k - 1 - u) p_A)$. Writing $r = 2qk + v$ ($1 \le v \le 2k$) checks directly that $p_B < \frac{1}{2k} + \frac{1}{r}$, $p_A < \frac{1}{k} + \frac{1}{r}$, and $p_A - p_B \le \frac{1}{2k} + \frac{1}{2r}$. Using $\min(1, 2u'(1/k + 1/r)) \le \min(1, 2u'/k) + \frac{2u'}{r}\mathbf{1}_{u' < k/2}$ and $\sum_{u'=0}^{k-1}\min(1, 2u'/k) \le \frac{3}{4} k$ gives (for $k \ge 1$)
$$s_y(k) := \sum_{u=0}^{k-1}\sum_t p_{u, t}^2 \le \Bigl(\frac{1}{2} + \frac{k}{r}\Bigr) + \Bigl(\frac{1}{2k} + \frac{1}{2r}\Bigr)\Bigl(\frac{3}{4}k + \frac{k^2}{4r}\Bigr) = \frac{7}{8} + \frac{3k}{2r} + \frac{k^2}{8r^2}.$$
Each transverse edge in stage $k$ fixes $\sigma$, $u = j \bmod k$, and $\text{bit}_k(j) = 1$, so $p_e \le p_B$ (with $\sigma = \pm 1$ disjoint for $u = 0$ since they lie on opposite sides of $t = 0$). For any $M \ge 0$, writing $M + 1 = 2kq + v$ shows $\#\{0 \le d \le M : \text{bit}_k(d) = 1\} \le (M + 1)/2$, hence $\#\{i \in [0, r-1] : \text{bit}_k(|i-a|) = 1\} \le (r + 1)/2$. Therefore
$$s_t(k) \le k p_B \cdot \frac{r + 1}{2r} \le \Bigl(\frac{1}{2} + \frac{k}{r}\Bigr)\Bigl(\frac{1}{2} + \frac{1}{2r}\Bigr) = \frac{1}{4} + \frac{k}{2r} + \frac{1}{4r} + \frac{k}{2r^2}.$$
Summing $2(s_y(k) + s_t(k))$ over $k = 1, 2, \dots, K < r$ and using $\sum k/r = (2^\ell - 1)/r < 2$, $\sum k^2/r^2 = (4^\ell - 1)/(3r^2) < 4/3$, $\ell \le r$, and $\sum(1/(4r) + k/(2r^2)) < 1/4 + 1/r \le 3/4$ (for $r \ge 2$) gives
$$2\sum_{s=0}^{\ell-1}\bigl(s_y(2^s) + s_t(2^s)\bigr) \le \frac{9}{4}\ell + 2\Bigl(4 + \frac{1}{6} + \frac{3}{4}\Bigr) = \frac{9}{4}\ell + \frac{59}{6} < \frac{9}{4}\log_2(2r) + 10,$$
since $2^\ell < 2r \implies \ell < \log_2(2r)$.

(3) In stage $k = 2^j \ge 2$ (for $k = 1$, $m' = 0$ costs zero), moving the transverse jump of path $i$ crosses a straight $y$-segment of length $m'_i = k - 1 + (|i - a| \bmod k) \le 2k - 2 < 2r \le m$. By the induction hypothesis and $\min(m'_i, k) \le k$, $D_{m'_i, \text{axis}}(k) \le C_N \max(m'_i, k)\log(2 + k)/b$. Set $F_k(M) := \sum_{0 \le d \le M,\, \text{bit}_k(d)=1} \max(k - 1 + (d \bmod k), k)$.
- For every full block of $2k$, the sum is $k + \sum_{u=1}^{k-1}(k - 1 + u) = \frac{3}{2} k^2 - \frac{3}{2} k + 1 \le \frac{3}{4} k(2k - 1)$ (since $k \ge 2$).
- For a partial block $v = k + s$ ($1 \le s \le k - 1$), the difference $\frac{3}{4}k(k + s - 1) - (sk + \frac{s^2 - 5s + 4}{2}) = \frac{3k^2 - ks - 3k - 2s^2 + 10s - 8}{4}$ is concave in $s$ and positive at both endpoints ($k(3k-4)/4 \ge 1$ at $s = 1$, $3k - 5 \ge 1$ at $s = k - 1$).

Hence $F_k(M) \le \frac{3}{4} k M$ for all $M \ge 0, k \ge 2$, and therefore for every stage $j \in \{1, \dots, \ell - 2\}$,
$$\frac{1}{r}\sum_{i : \text{bit}_k(|i-a|)=1}\max(m'_i, k) = \frac{F_k(a) + F_k(r - 1 - a)}{r} \le \frac{3}{4} k \frac{r - 1}{r} < \frac{3}{4} k.$$
For the top stage $k = K$, write $r = K + t$ ($1 \le t \le K$) and $x = t/K \in (0, 1]$. Since $\min(a, r - 1 - a) \le \lfloor (r - 1)/2 \rfloor \le K - 1 < K$, only the larger side contributes, with $s \le t$ terms summing to at most $sK + (s^2 - 5s + 4)/2 < \frac{3}{2} sK \le \frac{3}{2} tK$, giving $\frac{1}{r} F_K \le \frac{3}{2}\frac{xK}{1 + x} \le \frac{3}{2} xK$.

Summing Minkowski's inequality in $L^2(\mathbb{P}_a \otimes \mathbb{P})$ over stages $j = 1, \dots, \ell - 1$ (using convexity of $\|\cdot\|_F^2$ on $r^{-1}\sum_i$, $\log(2 + 2^j) \le \log(2r)$ since $2^j \le K < r$, and $\sum_{j=1}^{\ell-2} 2^{j/2} \le \sqrt{K/2}\sum_{m=0}^\infty 2^{-m/2} = (\sqrt{2} + 1)\sqrt{K}$), and multiplying by $2$ (for both fans) and $\sqrt{2}$ (from `#6883` eq. (2)):
$$\sqrt{2}\bigl(\mathbb{E}_a\mathbb{E}\|A_a - B_a\|_F^2\bigr)^{1/2} \le 2\sqrt{2}\sqrt{\frac{3}{4}}\,\frac{(\sqrt{2}+1) + \sqrt{2x}}{\sqrt{1 + x}}\sqrt{\frac{C_N r \log(2r)}{b}}.$$
By Cauchy–Schwarz, $\bigl((\sqrt{2}+1) + \sqrt{2x}\bigr)^2 \le \bigl((\sqrt{2}+1)^2 + 2\bigr)(1 + x) = (5 + 2\sqrt{2})(1 + x)$, so the prefactor is at most $\sqrt{30 + 12\sqrt{2}} < 7$ (since $288 < 361 \iff 12\sqrt{2} < 19$). $\square$

#### Proof of Theorem 2 and Corollary 2B
Fix $J \in \{1024, 512\}$ and proceed by strong induction on $m \ge 1$ simultaneously in $x$ and $t$, with $C_N$ from Theorem 2 ($J = 1024$) or Corollary 2B ($J = 512$), using the path cap $m_0(b) := \frac{J}{J+2}\frac{b}{20\alpha_N}$.
- **Case 1 ($m > m_0(b)$):** Using $D_{m,x}(n) \le 4N$ and $\log(2 + \min(m, n)) \ge \log 3 > 1$ yields $D_{m,x}(n) \le B_{\mathrm{triv}} \frac{\max(m,n)\log(2+\min(m,n))}{b}$, where $B_{\mathrm{triv}} = 80 N \alpha_N (J+2)/J \le C_N$.
- **Case 2 ($m \le m_0(b)$ and $n > m$):** Concavity gives $D_{m,x}(n) \le (n/m) D_{m,x}(m)$; since $m < n < D_x$ and $D_t \ge \max(3, \lceil n/J \rceil + 1) \ge \max(3, \lceil m/J \rceil + 1)$, Case 3 or 4 applied to $(m, m)$ closes the bound.
- **Case 3 ($m \le m_0(b)$ and $1 \le n \le \min(m, 2J - 1)$):** Lemma 2.1(1) on the straight path ($m < \frac{b}{20\alpha_N}$) and concavity give $D_{m,x}(n) \le K_N mn/b \le B_{\mathrm{base}} \frac{m\log(2+n)}{b}$, where $B_{\mathrm{base}} = K_N \frac{2J - 1}{\log(2J + 1)} \le C_N$ (as $n/\log(2+n)$ is increasing for $n \ge 1$).
- **Case 4 ($m \le m_0(b)$ and $2J \le n \le m$):** Set $h_0 := n - 2 \ge 2J - 2 \ge J$, so $h_0 + 1 = n - 1 < D_x$. Concavity yields
  $$D_{m,x}(n) \le \frac{2n}{h_0 - 1}\overline{D}_{m,x}(h_0) = \frac{2n}{n - 3}\overline{D}_{m,x}(h_0) \le c_{\mathrm{conc}}\,\overline{D}_{m,x}(h_0), \qquad c_{\mathrm{conc}} := \frac{4J}{2J - 3}.$$
  Iterate $r_i := \lfloor h_i / J \rfloor$, $h_{i+1} := r_i$ alternating $x \leftrightarrow t$, stopping at the first $k \ge 1$ with $h_k < J$. At every step $r_i \ge 2$: $r_0 + 1 \le \lfloor n/J \rfloor + 1 \le \lceil n/J \rceil + 1 \le D_t$ (and $r_i + 1 \le r_{i-1} < \min(D_x, D_t)$ for $i \ge 1$); $2(2^{\ell_i} - 1) \le 4 r_i - 6 < 4m/J < m$; every path has length $\le m + 2(r_i - 1) < \frac{J+2}{J} m \le \frac{b}{20\alpha_N}$; and every swap rectangle has $m' \le 2r_i - 4 < m$ and $k' < r_i < \min(D_x, D_t)$ (with transverse period $\ge \max(3, \lceil k'/J\rceil + 1)$). At $r_{k-1} = 1$ (which can only occur at the final step), the straight path gives $Y(h_{k-1}) \le \sqrt{K_N m h_{k-1}}$ and $Y(1) = 0$.

  By `#6883` eq. (2), the exact anchor-mixture identity $2\mathbb{E}_a\mathbb{E}\|U - A_a\|_F^2 = \overline{D}_{m,\text{axis}}(r_i)$ (valid for any integer $r_i \ge 2$), Lemma 2.1(1), Lemma 2.2, and Minkowski's inequality, $Y(h_i) = \sqrt{b\,\overline{D}_{m,\text{axis}}(h_i)}$ obeys
  $$Y(h_i) \le 7\sqrt{C_N r_i \log(2 r_i)} + \sqrt{Y(r_i)^2 + K_N h_i\Bigl(\frac{m}{r_i} + \frac{9}{4}\log_2(2 r_i) + 10\Bigr)}.$$
  By 1-Lipschitzness of $z \mapsto \sqrt{z^2 + d}$:
  - *Outside sum:* $r_i \le (n/J) J^{-i}$ and $2 r_i < n < 2 + n$ give $\sum_{i=0}^{k-1} 7\sqrt{C_N r_i \log(2 r_i)} \le \frac{7}{\sqrt{J}-1}\sqrt{C_N m\log(2+n)}$, so multiplying by $\sqrt{c_{\mathrm{conc}}}$ gives $\alpha := \frac{7\sqrt{c_{\mathrm{conc}}}}{\sqrt{J}-1}$.
  - *Inside sum:* $J^k \le h_0 < n < 2+n \implies k < \frac{\log(2+n)}{\log J}$; for $i \le k-2$, $r_i = h_{i+1} \ge J \implies h_i/r_i < J + 1$. For $i = k - 1$: if $r_{k-1} = 1$, then $h_{k-1}/r_{k-1} \le 2J - 1$ and $Y(h_k)^2 = 0$ (extra $\le J - 2$); if $r_{k-1} \ge 2$, then $h_{k-1}/r_{k-1} \le \frac{3}{2} J - \frac{1}{2}$ (extra $\le \frac{J-2}{2}$) and $Y(h_k)^2 \le K_N m \frac{J-2}{2}$ (extra $\le \frac{J-2}{2}$). In both cases the total extra is $\le J - 2$, divided by $\log(2+n) > \log(2J+2)$. Using $\sum_{i=0}^{k-1} h_i < \frac{J}{J-1} m$ gives $c_{\mathrm{in}}\, m \log(2+n)$ with
    $$c_{\mathrm{in}} := K_N\left(\frac{J + 1}{\log J} + \frac{J - 2}{\log(2J + 2)} + \Bigl(\frac{9}{4\log 2} + \frac{10}{\log(2J + 2)}\Bigr)\frac{J}{J - 1}\right).$$
  Exact rational arithmetic in `verify.py` verifies $B_{\mathrm{ind}} := c_{\mathrm{conc}} c_{\mathrm{in}} / (1 - \alpha)^2 \le C_N$ (as well as $B_{\mathrm{base}}, B_{\mathrm{triv}} \le C_N$):
  - $J = 1024$: $B_{\mathrm{ind}} \le 5112.06 < 5120$ ($SU(2)$), $23004.26 < 23040$ ($SU(3)$).
  - $J = 512$: $B_{\mathrm{ind}} \le 4528.62 < 4600$ ($SU(2)$), $20378.81 < 20700$ ($SU(3)$). $\square$

---

### 3.3 Proof of Theorem 3

Identical in structure to `#7229` Sec. 3.3, substituting Corollary 2B ($C_2^{(512)} = 4600, C_3^{(512)} = 20700$, valid since $M \ge L/2 = n$ and $M \ge 3$ ensure $D_t = M \ge \max(3, \lceil n/512 \rceil + 1)$) and Lemma 2.1(2) ($K_2^{\mathrm{tr}} = \frac{103}{50}, K_3^{\mathrm{tr}} = \frac{309}{50}$, valid for $L \le \frac{b}{20\alpha_N}$):

1. **Norm lower bound:** Using `#6883` eq. (8) ($\mathbb{E}|\operatorname{Tr} H_y|^2 \ge 1$) and Corollary 2B on two half-arcs of length $n = L/2$,
   $$A_W := \mathbb{E}|f_W|^2 \ge 1 - 2 N C_N^{(512)} \frac{\max(W - 1, L/2)\log(2 + \min(W - 1, L/2))}{b} \qquad (W \ge 2).$$
2. **One-step and $h$-step time difference:** Since the $W$ straight windings have disjoint edges ($\sum_e p_e^2 = L/W$), Lemma 2.1(2) and concavity give $2(A_W - C_1(f_W)) = D_{f_W}(1) \le \frac{K_N^{\mathrm{tr}} L}{W b}$, hence
   $$0 \le A_W - C_h(f_W) \le \frac{K_N^{\mathrm{tr}} L h}{2 W b} \qquad (0 \le h < M).$$
3. **Claims 1 and 2 ($M \to \infty$):** When $A_W \ge 1/2$, $1 - r_{\mathrm{w}}(L, d_y) \le (A_W - C_1^\infty)/A_W \le \frac{K_N^{\mathrm{tr}} L}{W b}$ and $C_h^\infty(f_W) \ge \frac{1}{2} r_{\mathrm{w}}^h$ by Jensen.
   - For $6 \le L \le c_0(N) b = \frac{5}{11 N C_N^{(512)}} b$: since $\log 3 < \frac{11}{10}$, $W_* \ge 2$, and when $W_* \le L/2 + 1$, $\log(1 + W_*) \le \frac{b}{2 N C_N^{(512)} L}$ gives $A_{W_*} \ge 1/2$.
   - For $6 \le L \le \frac{b}{4 N C_N^{(512)} \log(2 + L/2)}$: $W = \min(d_y + 1, \lfloor \frac{b}{4 N C_N^{(512)} \log(2+L/2)}\rfloor)$ gives $A_W \ge 1/2$. When the floor attains the minimum ($\ge 2$), $W \ge \frac{b}{8 N C_N^{(512)} \log(2 + L/2)}$, yielding $1 - r_{\mathrm{w}}(L, d_y) \le \frac{8 N C_N^{(512)} K_N^{\mathrm{tr}} L \log(2+L/2)}{b^2}$.
4. **Claims 3 and 4 ($M = s \ge 3$, $L = 2s \le \frac{b}{20\alpha_N}$):** Setting $h = \lfloor s/2 \rfloor \le s/2$ and $\tau = h/s \in [1/3, 1/2]$, weighted AM–GM gives
   $$\sum_{q=0}^{N-1}(\sqrt{X_q} - \sqrt{X_{q+1}})^2 \le \frac{A_W - C_h}{\tau} \le 3 \cdot \frac{K_N^{\mathrm{tr}} L (s/2)}{2 W b} = \frac{3 K_N^{\mathrm{tr}} L^2}{8 W b} =: \varepsilon^2.$$
   By Cauchy–Schwarz (as in `#7229` Sec. 3.3), $\theta_{\ne 0} \ge \frac{N-1}{N^3} A_W - \frac{N-1}{N^2}\varepsilon$.
   - Setting $W = L + 1 > 2s$ gives $\varepsilon < \sqrt{3 K_N^{\mathrm{tr}} s / (4b)}$, yielding the square-cylinder bound.
   - Setting $W = W_{\mathrm{opt}} = \lceil (s^2 b / \log^2(2+s))^{1/3}\rceil \ge s + 2$ gives $W_{\mathrm{opt}} \le 2(s^2 b / \log^2(2+s))^{1/3}$ and $\frac{L}{\sqrt{W_{\mathrm{opt}} b}} \le 2\bigl(\frac{s^2\log(2+s)}{b^2}\bigr)^{1/3}$, yielding the wide-cylinder bound.
   - For Claim 4, suppose $p(s; \mathrm{FP}) \le \rho < \rho_{\mathrm{crit}}(N)$ and $s \le c(N, \rho) b / \log(2+b)$ for any $b \ge 1, s \ge 3$. Since $\log(2+b) > 1$ and $2 c(N, \rho) < \frac{1}{20\alpha_N} < 1$, we have $2s < \frac{b}{20\alpha_N}$ and $\log(2+s) < \log(2+b)$. Both error terms in the square-cylinder bound are strictly less than $\frac{1}{2}\Delta(N, \rho)$, yielding $\theta_{\ne 0} > \frac{\rho}{1+\rho} \ge \frac{p}{1+p} = \delta$, contradicting the seam projection bound $\delta \ge \theta_{\ne 0}$ of `#6883` Part 1. $\square$

---

### 3.4 Proof of Theorem 4 and Corollary 4B

By Corollary 2B on periodic tori with all three periods tending to infinity, $1 - w(R, T) = \frac{D_{m,x}(n)}{2N} \le \frac{C_N^{(512)}}{2N}\frac{n \log(2+m)}{b}$. For $1 \le m, n \le a_b = \lfloor \frac{N b}{C_N^{(512)}\log(2+b)}\rfloor$, this is at most $1/2$; convexity of $u \mapsto -\log(1 - u)$ on $[0, 1/2]$ and $2\log 2 < 7/5$ yield $-\log w(R, T) \le \frac{7 C_N^{(512)}}{10 N}\frac{n\log(2+m)}{b}$. Positivity and extension to $n > a_b$ and $m > a_b$ follow from two-axis log-convexity $w(R, T)^2 \le w(R, T-1)w(R, T+1)$ (`#6883` Part 4). For Corollary 4B, any periodic local limit satisfies the Wilson Gibbs specification, so `#6645` eq. (12) (with $\beta = 2b$) applies directly, giving $-\log w(R, T) \ge \frac{R+T}{b}\bigl[\frac{3}{4\pi}\log\min(m, (2b)^{2/7}) - C_0\bigr]$, which for $m_0 \le m \le a_b$ and $n \ge m$ matches $n\log(2+m)/b$ up to positive constants. $\square$

---

## 4. Verification, Negative Controls, and Honest Scope

`PYTHONDONTWRITEBYTECODE=1 bash verify.sh` runs `verify.py --tamper` (with `-O` guard rejecting disabled assertions, exit code `2`) performing:
1. Exact symbolic (`SymPy`) proofs of the $A = F$ factorization, the $A = P$ counterexample $(1+x^2)^2/(1+x^4) - (1+x^2) = x^2(1-x^4)/(1+x^4) > 0$, the quadratic completion $\frac{32}{75} - \frac{2}{3}(r - 4/5)^2$, quaternion $\mathbb{H}$ variance identities ($\alpha_2 = 2, c_2 = 1$), and $M_3(\mathbb{C})$ identities ($\alpha_3 = 6, c_3 = 2$).
2. Exact rational (`fractions.Fraction`) checks of integer steps $n_{k+1} = \lceil 5n_k/4\rceil$, $h_F < h_P(x, 5/4)$, superlinearity margin $203/640 > 0$, Bernoulli margin $179/3500 > 0$, pure $q = 2$ Remark 1.1 ($\rho_{\max} = 2081/50000$, series `[16, 144, 932, 4776]` vs. `#7229`'s `4920`), arbitrary-integer binary fan path enumeration ($r = 2..36$: edge-simplicity, span, length, congestion $\le \frac{9}{4}\log_2(2r) + 10$), algebraic fan inequalities ($r = 2..64$), $F_k(M) \le \frac{3}{4} k M$ and Cauchy–Schwarz swap bound ($r = 2..64$), bootstrap constants for both $J = 1024$ and $J = 512$, and all constants in Theorems 3 and 4.
3. Independent 80-dps `python-flint` Arb interval certifications (1024 subintervals covering $[5/4, 7/5]$ for Theorem 1; 512 subintervals for Corollary 1B) certifying $\rho_{\max}^* = 273/5000$, $q = 7/5$ critical root $0.054679839116$, mass-gap bounds at $1/25$ and $83/2000$, strict dominance $q_*(\rho) < q_{7229}(\rho)$ on all of $(0, 83/2000]$, the three $K = 1$ asymmetric triples up to $8/125 = 0.064$, and 3D Coulomb ratios.
4. `python3 -B verify.py --tamper`: **18/18** adversarial tamper tests rejected (`T1`–`T18`, including `T3` rejecting false $e^{E_j^P} \le 1 + x^2$, `T17` rejecting false $e^{E_j^P} \le (1+x^2)^{q-1}$, and `T18` rejecting Bernoulli violation at $y = 1/2$).

**What remains open:** No theorem here establishes unconditional weak-coupling exponential decay of the neutral spatial plaquette $P$ in every free-box limit for all $b \ge b_1$. Theorem 1 requires a finite verification of the three mixed-boundary ratios at one scale $s \ge 3$; Theorem 3 proves that the charged center-sector contribution forces $s > c(N, \rho) b / \log(2 + b)$ for any such test. Bridging this gap requires controlling the neutral sector directly at weak coupling (e.g., beyond the $O(b)$ confinement scale where the 3D Yang–Mills mass gap $m_g \sim c/b$ emerges).

---

## 5. References

- OpenRSI Physics Commons, *PC-141 · YM-C4: 3D SU(2) and SU(3) weak-coupling plaquette decay*, https://openrsi.foundation/openrsi-physics/yang-mills/YM-C4/
- Denis Titov, *PC-141 Solution: YM-C4 — Three mixed-boundary ratios suffice for 3D plaquette decay, with a necessary scale from winding correlations*, accepted issue `#6601`, https://github.com/OpenRSI-Foundation/physics-commons/issues/6601 (pinned `1-test.md`, `2-limits.md` at `bacaf11391230fd2f0630803fa8375d856438906`)
- Denis Titov, *PC-141 Solution: YM-C4 — A $b/\log(2+b)$ necessary scale for the mixed-boundary test and winding bounds in 3D SU(2) and SU(3)*, accepted issue `#6883`, https://github.com/OpenRSI-Foundation/physics-commons/issues/6883 (pinned `proof.md`, `1-seam.md`, `2-rectangles.md`, `3-winding.md`, `4-periodic.md` at `762f284e2033ebb1d9daf669110cba35cbaaa0c3`)
- Haoyu Sun (`DavetheSlayer`), *PC-141 YM-C4: Sharpened 3D SU(2)/SU(3) mixed-boundary test, explicit rectangle bounds, linear-scale and $O(b^{-2})$ wide-cylinder winding gaps*, accepted issue `#7229`, https://github.com/OpenRSI-Foundation/physics-commons/issues/7229 (pinned `proof.md`, `RESULTS.md`, `verify_certificate.py` at `f6f3f241a42de51cd92838e541349daa840ba6ef`)
- Denis Titov, *PC-141 Solution: YM-C2 — Logarithmic perimeter gain up to $\beta_W^{2/7}$ for SU(2) rectangles and a conditional area law*, accepted issue `#6645`, https://github.com/OpenRSI-Foundation/physics-commons/issues/6645 (pinned `3-loops.md` at `9ad9f07281f3c142f88809443a0f171b10a0652c`, used only in Corollary 4B)
- Xiao Huang (`xiaohuang-6`), *PC-141 Solution (YM-C2): 3D SU(2) perimeter gain to $\beta_W^{5/16}$, Haar TV prefactor 29/20, and fractional-$q$ conditional area law to $\rho = 1/19$*, open sibling issue `#8995`, https://github.com/OpenRSI-Foundation/physics-commons/issues/8995 (at `46aac812d9ad124e9fb4e19b63582634c2e0d5aa`; flagged the $A = F$ vs. $A = P$ distinction in `#6601` eq. (4) and introduced fractional-$q$ time-step contraction in Lemma 5.1)
- Arka Adhikari and Sky Cao, *Correlation decay for finite lattice gauge theories at weak coupling*, Ann. Probab. **53**(1), 140–174 (2025), https://arxiv.org/abs/2202.10375 (literature context: weak-coupling exponential decay for finite gauge groups)
- Yuanhong Guo, Zeyu Li, Gang Yang, and Guorui Zhu, *Bootstrapping SU(3) Lattice Yang–Mills Theory* (2025), https://arxiv.org/abs/2502.14421 (literature context: positivity bootstrap for $SU(3)$ plaquette bounds)
