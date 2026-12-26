# YM-C4: Sharpened Mixed-Boundary Test, Quaternion & Trace-Exact 3D Rectangle Bounds, Linear-Scale & $O(b^{-2})$ Winding Spectra, and Explicit Periodic Wilson Loop Bounds in 3D $SU(2)$ and $SU(3)$ Wilson Theory

**Target:** [PC-141 · Yang–Mills existence and mass gap](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C4 · 3D $SU(2)$ and $SU(3)$ weak-coupling plaquette decay](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C4/)
**Predecessors:** Accepted solutions [`#6601`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6601), [`#6883`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6883) (Denis Titov), and [`#7229`](https://github.com/OpenRSI-Foundation/physics-commons/issues/7229) (Haoyu Sun); optional two-sided comparison in Corollary 4B cites accepted [`#6645`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6645) (`YM-C2`, Denis Titov).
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
| Symmetric threshold $\rho_{\max}$ | $1/25 = 0.04000$ | *(reuses `#6601`)* | $83/2000 = 0.04150$ | **$4637/100000 = 0.04637$** (crit. $0.04637217$) | **+11.73% wider** (+15.93% vs. `#6601`) |
| Asymmetric $\rho_{\mathrm{PP}}$ ($K=1$ / $K=4$) | — | — | — | **$19/400 = 0.0475$** / **$1/20 = 0.0500$** | **New** (+14.5% / +20.5%) |
| Mass gap $m(1/25)\cdot s$ | $0.040822$ | *(reuses `#6601`)* | $0.056143$ | **$0.191320$** ($q_* = 0.825868$) | **$3.41\times$** ($4.69\times$ vs. `#6601`) |
| Mass gap $m(83/2000)\cdot s$ | — | — | $0.003453$ | **$0.144340$** ($q_* = 0.865593$) | **$41.8\times$** |
| Small-$\rho$ contraction $q(\rho)/\rho$ | $24$ | — | $16 + 144\rho + O(\rho^2)$ | **$16 + 96\rho + O(\rho^2)$** | **$-33.3\%$** on $O(\rho)$ term |
| Neutral conditional factor ($\rho = 1/25$) | — | $0.040822$ | $0.056143$ | **$0.191320$** (valid to $4637/100000$) | **$3.41\times$** ($4.69\times$ vs. `#6883`) |
| $D_{m,x}(n)$ const, $J = 1024$ (same hyp.) | $O(u^{3/2}/b)$ | unquantified | $72\,000$ / $162\,000$ | **$5\,120$ / $23\,040$** | **$14.1\times$** ($SU(2)$) / **$7.03\times$** ($SU(3)$) |
| $D_{m,x}(n)$ const, $J = 512$ (Cor. 2B) | — | unquantified | $72\,000$ / $162\,000$ | **$4\,600$ / $20\,700$** | **$15.7\times$** ($SU(2)$) / **$7.83\times$** ($SU(3)$) |
| One-step trace constant $K_N^{\mathrm{tr}}$ | unquantified | unquantified | $28$ / $94.5$ | **$103/50$ / $309/50$** | **$13.6\times$** ($SU(2)$) / **$15.3\times$** ($SU(3)$) |
| Linear-scale winding $c_0(N)$ | $\sqrt{b}$ only | $b/\log b$ only | $1/316\,800$ / $1/1\,069\,200$ | **$1/20\,240$ / $1/136\,620$** | **$15.65\times$** / **$7.83\times$** |
| Wide-cylinder $O(b^{-2})$ gap const | $O(b^{-1/2})$ | $O(b^{-1})$ | $32\,256\,000$ / $367\,416\,000$ | **$151\,616$ / $3\,070\,224$** | **$212.7\times$** / **$119.7\times$** |
| All-$b\ge 1$ nec. scale $c(N, 1/25)$ | large $b$, $\sqrt{b}$ | large $b$, unquant. | $1/1\,664\,000$ / $1/8\,087\,040$ | **$9/956\,800$ / $1/1\,033\,344$** | **$15.65\times$** / **$7.83\times$** |
| Periodic Wilson loop prefactor | — | unquantified | $25\,200$ / $37\,800$ | **$1\,610$ / $4\,830$** | **$15.65\times$** / **$7.83\times$** |

---

### Theorem 1 (Sharpened Mixed-Boundary Sufficient Test)

Define the sharpened enlargement polynomial and adaptive contraction factor
$$g_*(x) := (1 + x)^2(1 + x^2) - 1 = 2x + 2x^2 + 2x^3 + x^4, \qquad q_*(\rho) := \frac{g_*(g_*(\rho))^2}{\rho} \quad (\rho > 0).$$
For every $0 < \rho \le \rho_{\max}^* := \frac{4637}{100000} = 0.04637$ (the exact critical root of $q_*(\rho) = 1$ lies in $(0.046372165, 0.046372166)$), we have $3 g_*(g_*(\rho))^2 < 1$ and $q_*(\rho) < 1$. Suppose that at some integer $s \ge 3$ and coupling $b > 0$ for $G = SU(2)$ or $SU(3)$, all three $2s \times 2s$ sections $\Sigma \in \{\mathrm{FF}, \mathrm{FP}, \mathrm{PP}\}$ satisfy
$$\max_{\Sigma \in \{\mathrm{FF}, \mathrm{FP}, \mathrm{PP}\}} p(s; \Sigma) \le \rho.$$
Then:
1. All rectangular free-box exhaustions converge to the same local limit state $\mu$, agreeing with the periodic-cube limit.
2. Every physical excited eigenvalue $r_i$ on every rectangular section of type $\mathrm{FF}, \mathrm{FP}, \mathrm{PF}, \mathrm{PP}$ with both side lengths at least $2s$ satisfies $r_i \le e^{-m_*(\rho)}$, where
   $$m_*(\rho) := \frac{1}{s}\log\frac{1}{q_*(\rho)} = \frac{1}{s}\log\frac{\rho}{g_*(g_*(\rho))^2} > 0.$$
3. For the normalized real spatial plaquette $P = \operatorname{Re}\operatorname{Tr} U_p / N$ and every integer $t \ge 1$,
   $$0 \le \operatorname{Cov}_\mu(P(0), P(t e_0)) \le e^{-m_*(\rho) t}.$$
4. For every $\rho > 0$, $q_*(\rho) < q_{7229}(\rho) = g(g(\rho))^2 / \rho$ strictly, where $g(x) = [(1+x)(1+x^2)]^2 - 1$. In particular, $q_*(\rho)/\rho = 16 + 96\rho + 432\rho^2 + O(\rho^3)$ versus $16 + 144\rho + 932\rho^2 + O(\rho^3)$ in `#7229`; at $\rho = 1/25$, $m_*(1/25) s \approx 0.191320$ ($3.41\times$ `#7229`, $4.69\times$ `#6601`); at $\rho = 83/2000$, $m_*(83/2000) s \approx 0.144340$ ($41.8\times$ `#7229`).

#### Corollary 1B (Asymmetric 3-Type Thresholds)
Let $F : \mathbb{R}_+^3 \to \mathbb{R}_+^3$ be the exact boundary-type-resolved enlargement-plus-doubling map on $(a, b, c) = (p_{\mathrm{FF}}, \max(p_{\mathrm{FP}}, p_{\mathrm{PF}}), p_{\mathrm{PP}})$ defined by
$$\begin{aligned}
a_{\mathrm{LS}} &= (1+a)(1+b)(1+a^2)-1, & b_{\mathrm{LS}}^{(1)} &= (1+b)(1+c)(1+b^2)-1, \\
b_{\mathrm{LS}}^{(2)} &= (1+b)^2(1+a^2)-1, & c_{\mathrm{LS}} &= (1+c)^2(1+b^2)-1,
\end{aligned}$$
and $F(a, b, c) := \bigl(a'^2, \max(b'^{(1)}, b'^{(2)})^2, c'^2\bigr)$ with
$$\begin{aligned}
a' &= (1+a_{\mathrm{LS}})(1+b_{\mathrm{LS}}^{(1)})(1+a_{\mathrm{LS}}^2)-1, & b'^{(1)} &= (1+b_{\mathrm{LS}}^{(1)})^2(1+a_{\mathrm{LS}}^2)-1, \\
b'^{(2)} &= (1+b_{\mathrm{LS}}^{(2)})(1+c_{\mathrm{LS}})(1+b_{\mathrm{LS}}^{(2)\,2})-1, & c' &= (1+c_{\mathrm{LS}})^2(1+b_{\mathrm{LS}}^{(2)\,2})-1.
\end{aligned}$$
If $p(s; \mathrm{FF}) \le a_0$, $p(s; \mathrm{FP}) \le b_0$, and $p(s; \mathrm{PP}) \le c_0$ with either:
- $K = 1$ exact rational certificate: $(a_0, b_0, c_0) \in \bigl\{(\frac{1}{25}, \frac{1}{25}, \frac{19}{400}),\, (\frac{3}{100}, \frac{3}{100}, \frac{6}{125}),\, (\frac{7}{200}, \frac{7}{200}, \frac{97}{2000})\bigr\}$ (each giving $\lambda_1 < 1$ and $m = s^{-1}\log(1/\lambda_1) > 0$), or
- $K = 4$ Arb-certified triple: $(a_0, b_0, c_0) = (\frac{3}{100}, \frac{3}{100}, \frac{1}{20})$ (giving $\lambda_4 \approx 0.971750 < 1$ and $m = (15 s)^{-1}\log(1/\lambda_4) > 0$),

then conclusions 1–3 of Theorem 1 hold with the corresponding positive rate $m > 0$. In particular, $p(s; \mathrm{PP})$ may strictly exceed the symmetric critical root $\approx 0.046372$ (up to $1/20 = 0.0500$) when the free/mixed ratios are at most $3/100$.

#### Theorem 1C (Sharpened Conditional Neutral-Plaquette Linear-Scale Test)
Advancing `#6883` eq. (14): if the three-ratio test passes at $s \ge 3$ with tolerance $\rho \in (0, 4637/100000]$, and in a free-box limit the connected spatial plaquette correlation $G_b(j) := \operatorname{Cov}_\mu(P(0), P(j e_0))$ satisfies $G_b(j) > 0$ and $G_b(j + k) \ge \eta G_b(j)$ for some $j, k \ge 1$ and $\eta \in (0, 1)$, then
$$s \ge k\,\frac{\log(1/q_*(\rho))}{\log(1/\eta)}.$$
At $\rho = 1/25$, the prefactor $\log(1/q_*(1/25)) \approx 0.191320$ is $4.69\times$ larger than `#6883`'s $\log(25/24) \approx 0.040822$ and $3.41\times$ larger than `#7229`'s $\log(1/q(1/25)) \approx 0.056143$.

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
   - $\rho = 4637/100000$: $c(2, 4637/100000) = \frac{67\,541}{7\,701\,283\,200}$, $c(3, 4637/100000) = \frac{1\,121}{1\,386\,230\,976}$.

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

We retain the transfer-matrix setup and enlargement identity (4) of `#6601` (`1-test.md`), together with the doubling bound $p(2t) \le p(t)^2$ for $p(t) \le 1/\sqrt{3}$ proved in `#7229` Sec. 3.1: writing $R = R_t, B = B_t, p = p(t)$, we have $R \le p$, $R_{2t} \le R^2$, $B_{2t} \le R B$, and $B \le (p - R)/(1 - pR)$ for $p < 1$.

**Key Sharpening Lemma.** *For any section $\Sigma$ with $p(n; \Sigma) \le x \le 1/\sqrt{3}$,*
$$(1 + B_{2n})(1 + R_{2n}) \le 1 + x^2.$$
*Proof.* Using $1 + B_{2n} \le 1 + R_n B_n \le 1 + \frac{R_n(x - R_n)}{1 - x R_n} = \frac{1 - R_n^2}{1 - x R_n}$ and $1 + R_{2n} \le 1 + R_n^2$,
$$(1 + x^2) - (1 + B_{2n})(1 + R_{2n}) \ge (1 + x^2) - \frac{1 - R_n^4}{1 - x R_n} = \frac{(x - R_n)(x - x^2 R_n - x R_n^2 - R_n^3)}{1 - x R_n}.$$
Since $0 \le R_n \le x$ and $3 x^2 \le 1$, we have $x^2 R_n + x R_n^2 + R_n^3 \le 3 x^3 \le x$ and $1 - x R_n > 0$. Thus the right-hand side is nonnegative, with equality at $R_n = x, B_n = 0$. $\square$

*(Equivalently, at $q = 2$, $e^{E_{(2n)^F}} = \frac{1+B_{2n}}{1+B_{4n}}(1+R_{2n}) = 1 + p(2n; (2n)^F, v^D) \le 1 + x^2$ directly from doubling!)*

**Proof of Theorem 1.** In `#6601` eq. (4)–(5), for any real $q = d / (2n) \in [1, 2]$ on the enlarged axis $j$ with fixed perpendicular length $v^D$,
$$\log(1 + p(n; d^A, v^D)) = \log(1 + p(n; (2n)^A, v^D)) + (q - 1)\log(1 + p(n; (2n)^P, v^D)) - E_{n^F} - E_{n^P} + E_{(2n)^F},$$
where $E_{n^F}, E_{n^P} \ge 0$ and
$$e^{E_{(2n)^F}} = \frac{1 + B_{2n}}{1 + B_d}(1 + R_{2n})^{q-1} \le (1 + B_{2n})(1 + R_{2n}) \le 1 + x^2,$$
applying the Key Sharpening Lemma to the rotated section $\Sigma' = ((2n)^F, v^D)$ whenever $p(n; \Sigma') \le x \le 1/\sqrt{3}$. Since both base terms are at most $\log(1 + x)$ and $q \le 2$, we obtain
$$p(n; d^A, v^D) \le (1 + x)^2(1 + x^2) - 1 = g_*(x) \qquad (d \in [2n, 4n]).$$
Notice $g_*(x) = 2x + 2x^2 + 2x^3 + x^4$ has nonnegative coefficients and $g_*(0) = 0$. Repeating twice (first enlarging $d_1 \in [2s, 4n]$, then $d_2 \in [2s, 4n]$) yields $p(n; \Sigma) \le g_*(g_*(x))$ on $[2s, 4n]^2$ for all boundary types.

Let $q_*(x) := g_*(g_*(x))^2 / x$. Because $g_*(g_*(x)) = 4x + O(x^2)$ has nonnegative coefficients, $q_*(x)/x = (g_*(g_*(x))/x)^2$ is strictly increasing on $(0, \infty)$. Exact rational arithmetic in `verify.py` verifies $3 g_*(g_*(\rho_{\max}^*))^2 < 1$ and $q_*(\rho_{\max}^*) < 1$ at $\rho_{\max}^* = \frac{4637}{100000}$, hence for all $\rho \in (0, \rho_{\max}^*]$ by monotonicity. The adaptive dyadic induction $n_k = 2^k s$, $x_k = \rho q_*(\rho)^{2^k - 1}$ gives:
$$p(n_{k+1}; \Sigma) \le g_*(g_*(x_k))^2 = x_k q_*(x_k) \le x_k \cdot \frac{x_k}{\rho} q_*(\rho) = \rho q_*(\rho)^{2^{k+1} - 1} = x_{k+1}.$$
Thus $r_i \le e^{-m_*(\rho)}$ with $m_*(\rho) = s^{-1}\log(1/q_*(\rho))$ on every section with both sides $\ge 2s$. For the uniform bound `#6601` eq. (7) at arbitrary fixed $A \ge 1$ ($q \le A$), for $q \ge 2$ the Key Sharpening Lemma together with $R_{2n} \le x^2$ gives
$$e^{E_{(2n)^F}} \le \bigl[(1 + B_{2n})(1 + R_{2n})\bigr](1 + R_{2n})^{q-2} \le (1 + x^2)^{q-1},$$
so $p(n; d^A, v^D) \le (1 + x)^q (1 + x^2)^{q-1} - 1 = O(x)$ as $x \to 0^+$. Hence `#6601` (`2-limits.md`) applies verbatim with $m = m_*(\rho)$, giving claims 1–3. Claim 4 follows because $g(x) - g_*(x) = x^2 + 2x^3 + 2x^4 + 2x^5 + x^6$ has strictly positive coefficients on $(0, \infty)$, and exact series expansion in `verify.py` yields the Taylor coefficients. $\square$

**Proof of Corollary 1B.** Tracking the three boundary classes $(a, b, c) = (p_{\mathrm{FF}}, \max(p_{\mathrm{FP}}, p_{\mathrm{PF}}), p_{\mathrm{PP}})$ at time $n$ on $[2s, 2n]^2$: in the first enlargement ($d_1 \in [2s, 4n]$ with $d_2 \in [2s, 2n]$, transfer along $i$, enlarge $d_1^A$, fixed $d_2^D$), base 1 has section $((2n)^A, d_2^D)$, base 2 has $((2n)^P, d_2^D)$, and the error section is $((2n)^F, d_2^D)$, giving $(a_{\mathrm{LS}}, b_{\mathrm{LS}}^{(1)}, b_{\mathrm{LS}}^{(2)}, c_{\mathrm{LS}})$. In the second enlargement ($d_2 \in [2s, 4n]$ with $d_1 \in [2s, 4n]$), base 1 is $(d_1^A, (2n)^D)$, base 2 is $(d_1^A, (2n)^P)$, and error is $(d_1^A, (2n)^F)$, giving $(a', b'^{(1)}, b'^{(2)}, c')$. Every coordinate of $F(a, b, c)$ is a polynomial in $(a, b, c)$ with nonnegative coefficients and every monomial of total degree at least $2$ (verified symbolically in `verify.py`), so $F$ is componentwise monotone and satisfies $F(t v) \le t^2 F(v)$ for all $t \in [0, 1]$ and $v \in \mathbb{R}_+^3$.
- For $K = 1$: if $3 \max F(v_0) < 1$ and $F(v_0) \le \lambda_1 v_0$ ($\lambda_1 \in (0, 1)$), induction yields $v_k \le \lambda_1^{2^k - 1} v_0$ for all $k \ge 0$, so $r_i \le \lambda_1^{1/s}$.
- For $K = 4$: if $3 \max F^r(v_0) < 1$ ($r = 1, 2, 3, 4$) and $F^4(v_0) \le \lambda_4 v_0$ ($\lambda_4 \in (0, 1)$), then $F^4(t v_0) \le t^{16} F^4(v_0) \le t^{16} \lambda_4 v_0$ gives $v_{4m} \le \lambda_4^{(16^m - 1)/15} v_0$ and $v_{4m+r} \le \lambda_4^{2^r(16^m - 1)/15} F^r(v_0)$, whence $r_i \le \lambda_4^{1/(15 s)}$ on taking $m \to \infty$ (with $n_{4m} = 2^{4m} s = 16^m s$). The uniform bound `#6601` eq. (7) follows immediately from exponential decay of all three classes. $\square$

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
1. Exact symbolic (`SymPy`) proofs of the Key Sharpening Lemma, doubling factorization, series comparison ($16 + 96\rho$ vs. $16 + 144\rho$), degree-$\ge 2$ homogeneity of $F(a,b,c)$, quaternion $\mathbb{H}$ variance identities ($\alpha_2 = 2, c_2 = 1$), and $M_3(\mathbb{C})$ identities ($\alpha_3 = 6, c_3 = 2$).
2. Exact rational (`fractions.Fraction`) checks of $\rho_{\max}^* = \frac{4637}{100000}$, $K = 1$ asymmetric triples, arbitrary-integer binary fan path enumeration ($r = 2..36$: edge-simplicity, span, length, congestion $\le \frac{9}{4}\log_2(2r) + 10$), algebraic fan inequalities ($r = 2..64$), $F_k(M) \le \frac{3}{4} k M$ and Cauchy–Schwarz swap bound ($r = 2..64$), bootstrap constants for both $J = 1024$ and $J = 512$, and all constants in Theorems 3 and 4.
3. Independent 80-dps `python-flint` Arb interval certifications for $\rho_{\mathrm{crit}}^* \in (0.046372165, 0.046372166)$, mass-gap ratios, the $K = 4$ asymmetric triple $(\frac{3}{100}, \frac{3}{100}, \frac{1}{20})$, and 3D Coulomb ratios.
4. `python3 -B verify.py --tamper`: **16/16** adversarial tamper tests rejected (`T1`–`T16`).

**What remains open:** No theorem here establishes unconditional weak-coupling exponential decay of the neutral spatial plaquette $P$ in every free-box limit for all $b \ge b_1$. Theorem 1 requires a finite verification of the three mixed-boundary ratios at one scale $s \ge 3$; Theorem 3 proves that the charged center-sector contribution forces $s > c(N, \rho) b / \log(2 + b)$ for any such test. Bridging this gap requires controlling the neutral sector directly at weak coupling (e.g., beyond the $O(b)$ confinement scale where the 3D Yang–Mills mass gap $m_g \sim c/b$ emerges).

---

## 5. References

- OpenRSI Physics Commons, *PC-141 · YM-C4: 3D SU(2) and SU(3) weak-coupling plaquette decay*, https://openrsi.foundation/openrsi-physics/yang-mills/YM-C4/
- Denis Titov, *PC-141 Solution: YM-C4 — Three mixed-boundary ratios suffice for 3D plaquette decay, with a necessary scale from winding correlations*, accepted issue `#6601`, https://github.com/OpenRSI-Foundation/physics-commons/issues/6601 (pinned `1-test.md`, `2-limits.md` at `bacaf11391230fd2f0630803fa8375d856438906`)
- Denis Titov, *PC-141 Solution: YM-C4 — A $b/\log(2+b)$ necessary scale for the mixed-boundary test and winding bounds in 3D SU(2) and SU(3)*, accepted issue `#6883`, https://github.com/OpenRSI-Foundation/physics-commons/issues/6883 (pinned `proof.md`, `1-seam.md`, `2-rectangles.md`, `3-winding.md`, `4-periodic.md` at `762f284e2033ebb1d9daf669110cba35cbaaa0c3`)
- Haoyu Sun (`DavetheSlayer`), *PC-141 YM-C4: Sharpened 3D SU(2)/SU(3) mixed-boundary test, explicit rectangle bounds, linear-scale and $O(b^{-2})$ wide-cylinder winding gaps*, accepted issue `#7229`, https://github.com/OpenRSI-Foundation/physics-commons/issues/7229 (pinned `proof.md`, `RESULTS.md`, `verify_certificate.py` at `f6f3f241a42de51cd92838e541349daa840ba6ef`)
- Denis Titov, *PC-141 Solution: YM-C2 — Logarithmic perimeter gain up to $\beta_W^{2/7}$ for SU(2) rectangles and a conditional area law*, accepted issue `#6645`, https://github.com/OpenRSI-Foundation/physics-commons/issues/6645 (pinned `3-loops.md` at `9ad9f07281f3c142f88809443a0f171b10a0652c`, used only in Corollary 4B)
- Arka Adhikari and Sky Cao, *Correlation decay for finite lattice gauge theories at weak coupling*, Ann. Probab. **53**(1), 140–174 (2025), https://arxiv.org/abs/2202.10375 (literature context: weak-coupling exponential decay for finite gauge groups)
- Yuanhong Guo, Zeyu Li, Gang Yang, and Guorui Zhu, *Bootstrapping SU(3) Lattice Yang–Mills Theory* (2025), https://arxiv.org/abs/2502.14421 (literature context: positivity bootstrap for $SU(3)$ plaquette bounds)
