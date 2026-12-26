# PC-141 · YM-C4: Sharpened Mixed-Boundary Test, Quaternion & Trace-Exact 3D Rectangle Bounds, and $120\times$–$213\times$ Tighter Winding & Loop Constants

**Partial result** toward [PC-141 · Yang–Mills existence and mass gap](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/), block [`YM-C4`](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C4/) (*3D $SU(2)$ and $SU(3)$ weak-coupling plaquette decay*).

This submission strictly advances beyond all three prior accepted `YM-C4` solutions — [`#6601`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6601), [`#6883`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6883), and [`#7229`](https://github.com/OpenRSI-Foundation/physics-commons/issues/7229) — across every quantitative metric, while remaining strictly honest that unconditional weak-coupling exponential decay of the neutral spatial plaquette for all $b \ge b_1$ remains **open**.

## Headline Advances vs. `#7229`

| Result | `#6601` / `#6883` | `#7229` | **This work** | Gain vs. `#7229` |
|---|---|---|---|---|
| Mixed-boundary threshold $\rho_{\max}$ | `1/25` (`0.04000`) | `83/2000` (`0.04150`) | **`273/5000` (`0.05460`)** | **+31.57% wider** |
| Asymmetric $\rho_{\mathrm{PP}}$ ($K=1$, $\mathrm{FF},\mathrm{FP}\le 1/25$) | — | — | **`8/125` (`0.06400`)** | **New** (+54.2%) |
| Mass gap $m(1/25)\cdot s$ | `0.040822` | `0.056143` | **`0.461397`** (cert. `>= 0.460501`) | **`8.22×`** (`11.30×` `#6601`) |
| Mass gap $m(83/2000)\cdot s$ | — | `0.003453` | **`0.409415`** (cert. `>= 0.408534`) | **`118.6×`** |
| Small-$\rho$ limit $q(\rho)/\rho$ | `24` | `16` | **`(7/5)^7 ≈ 10.541`** | **`-34.1%`** |
| Rectangle const $C_2, C_3$ ($J=1024$, same hyp.) | unquantified | `72,000` / `162,000` | **`5,120` / `23,040`** | **`14.1×` / `7.03×`** |
| Rectangle const $C_2, C_3$ ($J=512$, Cor. 2B) | unquantified | `72,000` / `162,000` | **`4,600` / `20,700`** | **`15.7×` / `7.83×`** |
| One-step trace const $K_N^{\mathrm{tr}}$ | unquantified | `28` / `94.5` | **`103/50` / `309/50`** | **`13.6×` / `15.3×`** |
| Linear-scale winding $c_0(N)$ | $\sqrt{b}$ / $b/\log b$ | `1/316,800` / `1/1,069,200` | **`1/20,240` / `1/136,620`** | **`15.65×` / `7.83×`** |
| Wide-cylinder $O(b^{-2})$ gap const | $O(b^{-1/2})$ / $O(b^{-1})$ | `32,256,000` / `367,416,000` | **`151,616` / `3,070,224`** | **`212.7×` / `119.7×`** |
| All-$b\ge 1$ nec. scale $c(N, 1/25)$ | large $b$ | `1/1,664,000` / `1/8,087,040` | **`9/956,800` / `1/1,033,344`** | **`15.65×` / `7.83×`** |
| Periodic Wilson loop prefactor | unquantified | `25,200` / `37,800` | **`1,610` / `4,830`** | **`15.65×` / `7.83×`** |

## Key Technical Ingredients

1. **Corrected $A = F / A = P$ Enlargement & Fractional-$q$ Test (Theorem 1, Cor. 1B, Thm. 1C):** Distinguishes $e^{E_j^F} \le 1 + x^2/2$ ($A = F$, $q \in [1, 7/5], x \le 1/4$) from the sharp periodic bound $e^{E_j^P} \le (1+x^2)^q/(1+x^{2q})$ ($A = P$, after sibling `#8995` flagged that $e^{E_j^P}$ exceeds $1 + x^2$), combined with integer steps $n_{k+1} = \lceil 5n_k/4\rceil$ ($q_k \in [5/4, 7/5]$) and fractional time-step contraction (`Lemma 1.2`), widening $\rho_{\max}^*$ to `273/5000 = 0.05460` (and pure $q=2$ Remark 1.1 to `2081/50000 = 0.04162` vs. `#7229`'s `83/2000`). Corollary 1B certifies $K = 1$ asymmetric triples up to `p_PP = 8/125 = 0.064`.
2. **Quaternion $\mathbb{H}$ Gaussian shift for $SU(2)$ and exact closed-loop trace variance identity (Lemma 2.1):** Cuts the $SU(2)$ Frobenius bound in half ($\alpha_2 = 2$ vs. $4$), proves $\mathbb{E}|\operatorname{Tr}\tilde{P}_1 - \operatorname{Tr} P_1(U)|^2 = (1 + \alpha_N/b)^k - 1$ exactly (cutting trace constants by $8\times$/$9\times$), and optimizes the path cap to $\theta = 1/20$ ($\mu = 103/100$).
3. **Sharpened arbitrary-integer binary fan bootstrap (Lemma 2.2 & Theorem 2):** Top concavity window $h_0 = n - 2$ ($c_{\mathrm{conc}} \approx 2.00$ vs. $4.01$), arbitrary-integer $r_i = \lfloor h_i / J \rfloor$ ($h_i / r_i \approx J$ vs. $2J$), exact 3-line congestion bound $\frac{9}{4}\log_2(2r) + 10$ (vs. $8\log_2 r$), and exact $F_k(M) \le \frac{3}{4} k M$ + Cauchy–Schwarz top-stage swap bound $\sqrt{30 + 12\sqrt{2}} < 7$ (vs. $10$).

## Reproduction

Requires Python 3 with `python-flint` and `sympy` (for the 80-dps Arb and symbolic checks alongside pure-stdlib `fractions.Fraction`).

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py --tamper
```

- `verify.sh` runs `verify.py --tamper`, emits deterministic output matching `check_output.txt` byte-for-byte, checks SHA-256 digests in `manifest.json`, rejects `18/18` adversarial tamper tests (`TAMPER_TESTS_REJECTED=18/18`), and ends with `SUMMARY_JSON={...}`.
- Running with `-O` (`python3 -O -B verify.py`) exits with code `2`.

## Files

- `proof.md` — full proofs of Theorems 1–4, Lemma 2.1–2.2, Corollaries 1B/2B/4B, Theorem 1C, and references.
- `verify.py` — dual-engine verifier (`fractions.Fraction` + 80-dps `python-flint` Arb + `SymPy`) with `--tamper` (18 tests).
- `verify.sh` — canonical deterministic verification entrypoint.
- `manifest.json` — SHA-256 digests and summary metadata.
- `check_output.txt` — captured stdout of `verify.sh`.
- `trace/events.jsonl` — technical work trace (sanitized).
- `log.md` — development log documenting caught issues and fixes.
- `LICENSE` — Apache-2.0 (code) / CC BY 4.0 (text and proofs).
