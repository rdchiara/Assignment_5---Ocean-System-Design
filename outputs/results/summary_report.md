# Technical Report — Multi-Objective Optimization of a Deck Barge (Tietê–Paraná Waterway)

## 1. Model Validation ($x_{\text{check}} = [55.0, 11.0, 3.1, 2.4]$)

- **Displacement ($\Delta$)**: 1452.000 t
- **Structural steel weight ($W_s$)**: 194.304 t (reference: 194.3 t) — **PASS**
- **Ballast weight ($W_b$)**: 257.696 t (reference: 257.7 t) — **PASS**
- **Vertical center of gravity ($KG$)**: 4.5841 m (reference: 4.584 m) — **PASS**
- **Initial metacentric height ($GM$)**: 0.8173 m (reference: 0.817 m) — **PASS**
- **Maximum analytical vs. finite-difference Jacobian error**: `9.99e-07`

| Constraint | Description | Value $g_i(x)$ | Status |
| :--- | :--- | ---: | :--- |
| $g_1$ | Maximum draft ($T_{\max} - T \ge 0$) | 0.40000 | Slack |
| $g_2$ | Maximum beam ($B_{\max} - B \ge 0$) | 0.00000 | Active (binding) |
| $g_3$ | Maximum length ($L_{\max} - L \ge 0$) | 5.00000 | Slack |
| $g_4$ | Minimum freeboard ($(D - T) - f_{\min} \ge 0$) | 0.10000 | Slack |
| $g_5$ | Minimum initial stability ($GM - GM_{\min} \ge 0$) | 0.51733 | Slack |
| $g_6$ | Non-negative ballast ($W_b \ge 0$) | 257.69600 | Slack |
| $g_7$ | Ballast tank capacity ($\varphi_b L B D - W_b / \rho \ge 0$) | 23.62900 | Slack |
| $g_8$ | Maximum length-to-depth ratio ($(L/D)_{\max} - L/D \ge 0$) | 0.25806 | Slack |
| $g_9$ | Minimum length-to-beam ratio ($L/B - (L/B)_{\min} \ge 0$) | 0.00000 | Active (binding) |

## 2. Single-Objective Optima (SLSQP + Multi-Start)

| Problem | $L$ (m) | $B$ (m) | $D$ (m) | $T$ (m) | $\Delta$ (t) | $W_s$ (t) | $W_b$ (t) | $KG$ (m) | $GM$ (m) | Active Constraints |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| $\min W_s$ | 53.040 | 10.608 | 2.947 | 2.347 | 1320.4 | **180.05** | 140.3 | 4.869 | 0.3000 | $\{g_4, g_5, g_8, g_9\}$ |
| $\max GM$ | 60.000 | 11.000 | 3.333 | 2.341 | 1545.2 | 215.20 | 330.0 | 4.514 | **0.9638** | $\{g_2, g_3, g_7, g_8\}$ |

### Physical Explanation of Active Constraints

- **Minimum-steel optimum ($\{g_4, g_5, g_8, g_9\}$)**:
  - $g_5$ ($GM = 0.30$ m): stability is the primary cost driver; any excess $GM$ above the regulatory minimum requires a wider/longer hull or extra ballast, increasing steel weight.
  - $g_9$ ($L/B = 5.0$): beam $B$ boosts $BM = B^2/(12T)$ quadratically while steel area scales linearly with $L$ and $B$, so the optimizer makes the barge as beamy (short) as allowed by course-stability/convoy proportion.
  - $g_8$ ($L/D = 18.0$): minimizing depth $D$ directly cuts side/bulkhead steel area and lowers the deck cargo vertical position $KG_c = D + h_c$, so $D$ is pushed down to its structural slenderness limit.
  - $g_4$ ($D - T = 0.60$ m): with $D$ already at its minimum, the optimizer uses the largest draft allowed by freeboard ($T = D - f_{\min}$) so it can carry low-lying bottom ballast to reduce $KG$.
- **Maximum-stability optimum ($\{g_2, g_3, g_7, g_8\}$)**:
  - $g_2$ ($B = 11.0$ m): maximum beam maximizes the waterplane inertia term $BM = B^2/(12T)$.
  - $g_3$ ($L = 60.0$ m): maximum length maximizes deck/bottom area $L \cdot B$, lowering draft $T$ for a fixed deck cargo weight $W_c$ (which raises $BM$) and expanding total hull volume for ballast.
  - $g_8$ ($L/D = 18.0$): keeping depth at its minimum feasible value ($D = 60.0/18.0 = 3.333$ m) keeps the high deck cargo ($KG_c = D + h_c$) as low as possible.
  - $g_7$ ($W_b = \rho \varphi_b L B D = 330.0$ t): filling the double-bottom ballast tanks completely pulls the overall $KG$ down as much as physically permitted.
- **Why the minimum-steel design already uses ballast ($W_b = 140.3$ t) even though ballast increases draft**:
  - With $1000$ t of deck cargo sitting high at $KG_c = D + 3.2$ m, an unballasted hull ($W_b = 0$) has a very high $KG$ and must widen and lengthen the hull ($L = 53.87$ m, $B = 10.77$ m, $D = 2.99$ m, $T = 2.04$ m, $W_s = 185.75$ t) just to reach $GM = 0.30$ m through $BM$ alone.
  - Adding bottom water ballast at $KG_b = h_b/2 \approx 0.125$ m lowers $KG$ strongly (and slightly increases $KB = T/2$), which more than offsets the drop in $BM = B^2/(12T)$ caused by the deeper draft ($T = 2.35$ m). As a result, ballast allows a smaller, lighter hull ($L = 53.04$ m, $B = 10.61$ m) that saves **5.70 t of steel** compared to the zero-ballast design.

## 3. Pareto Front: $\varepsilon$-constraint vs. Weighted Sum

- **$\varepsilon$-constraint**: 81 evenly spaced points across $GM \in [0.3000, 0.9638]$ m (runtime: 0.83 s), smoothly capturing all active-constraint regimes.
- **Weighted sum**: 21 uniform weights $w \in [0, 1]$ (runtime: 0.73 s). Geometrically, minimizing $w \tilde{W}_s + (1 - w)\tilde{f}_{GM}$ finds the point where a line of slope proportional to $(1 - w)/w$ is tangent to the Pareto front. Because this front is nearly piecewise linear across Regimes 1–3 with sharp kinks at the regime transitions (especially the $7.2\times$ slope jump at $B = B_{\max}$), 18 of the 21 uniform weights collapse onto just three points—the endpoints and the knee (6/21 at $GM = 0.300$ m, 8/21 at $GM = 0.866$ m, and 4/21 at $GM = 0.964$ m)—leaving wide unpopulated gaps along the linear stretches.

![Pareto Front: Epsilon-Constraint vs. Weighted Sum](../figures/fig01_pareto_comparison.png)

## 4. Active-Constraint Regimes and Marginal Slope ($dW_s/dGM$)

| Regime | $GM$ Range (m) | $W_s$ Range (t) | Active Constraints | Mean $dW_s/dGM$ (t/m) | Secant $dW_s/dGM$ (t/m) |
| :---: | :---: | :---: | :--- | ---: | ---: |
| 1 | [0.3000, 0.8062] | [180.05, 191.81] | $\{g_4, g_8, g_9\}$ | 23.23 | 23.23 |
| 2 | [0.8145, 0.8643] | [192.02, 193.55] | $\{g_7, g_8, g_9\}$ | 30.82 | 30.82 |
| 3 | [0.8726, 0.9638] | [195.01, 215.20] | $\{g_2, g_7, g_8\}$ | 221.29 | 221.24 |

### Regime Transitions, Marginal Cost of Stability, and Draft Peak

- **Regime 1 ($\{g_4, g_8, g_9\}$)**: The hull scales homothetically along minimum freeboard ($g_4$), maximum slenderness $L/D = 18.0$ ($g_8$), and minimum $L/B = 5.0$ ($g_9$). Increasing beam $B$ raises $BM = B^2/(12T)$ while added ballast $W_b$ lowers $KG$, yielding stability at a low marginal cost of **23.23 t/m**.
- **Transition 1 → 2 ($GM \approx 0.8145$ m)**: Ballast capacity ($g_7$) **enters** and minimum freeboard ($g_4$) **leaves**. The double-bottom tanks become full ($h_b = \varphi_b D$), so the slope rises moderately from **23.23 t/m** to **30.82 t/m**.
- **Regime 2 ($\{g_7, g_8, g_9\}$)**: With ballast tanks saturated ($g_7$), freeboard gains slack while beam $B$ keeps increasing toward the lock limit ($10.95 \to 11.00$ m).
- **Transition 2 → 3 ($GM = 0.8659$ m, knee)**: Maximum beam ($g_2$, $B = B_{\max} = 11.0$ m) **enters** and minimum $L/B$ ($g_9$) **leaves**. Once the beam hits the lock wall, the marginal cost of stability jumps sharply from **30.82 t/m** to **221.29 t/m** (a **$7.2\times$** increase, or **$9.5\times$** relative to Regime 1).
- **Regime 3 ($\{g_2, g_7, g_8\}$)**: Unable to widen $B$ further, additional $GM$ requires stretching $L$ from $55.0$ m up to $60.0$ m (with $D = L/18.0$) to expand ballast volume and reduce draft $T$, which is structurally very expensive.
- **When and why draft $T$ stops increasing with $GM$**: Draft increases throughout Regime 1 and reaches its peak of **$T = 2.4430$ m at $GM = 0.8145$ m** (exactly at the Regime 1 → 2 transition where ballast tanks become full, $g_7$ enters, and $g_4$ leaves). In Regime 1, stability is bought primarily by adding bottom ballast $W_b$, which increases displacement $\Delta$ and pushes draft upward along $T = D - f_{\min}$. Once $g_7$ saturates, no extra ballast per unit hull volume can be added; growing $L$ and $B$ increases waterplane area $L \cdot B$ faster than displacement $\Delta = W_c + W_s + W_b$ (because $W_c = 1000$ t is fixed), so $T = \Delta / (\rho L B)$ **decreases** with $GM$ across Regimes 2 and 3—which also helps stability by boosting $BM = B^2/(12T)$.

![Design Variables, Marginal Slope, and Active-Constraint Regimes](../figures/fig02_regimes_and_variables.png)

## 5. Sensitivity Analysis

### A Priori Predictions from Base-Case Active Sets (Before Re-Optimization)

Using the base-case active sets ($\{g_4, g_8, g_9\}$ in Regime 1, $\{g_7, g_8, g_9\}$ in Regime 2, $\{g_2, g_7, g_8\}$ in Regime 3) and the base draft/beam profiles:

1. **Drought ($T_{\max}: 2.80 \to 2.40$ m)**: $g_1$ was never active in the base case, where draft exceeded $2.40$ m only in the intermediate stretch ($GM \in [0.60, 0.90]$ m, peaking at $2.443$ m). **Prediction**: endpoints ($W_{s,\min}$ and $GM_{\max}$) remain unchanged; the frontier worsens slightly only along the intermediate stretch around the knee where $g_1$ becomes active.
2. **Narrower lock ($B_{\max}: 11.0 \to 10.0$ m)**: Although $g_2$ was active only in Regime 3, the base case already required $B \ge 10.61$ m even at $GM = 0.30$ m. **Prediction**: cutting $B_{\max}$ to $10.0$ m invalidates the entire base frontier and reduces $BM \propto B^2$ by $\sim 17\%$, risking complete infeasibility.
3. **Larger ballast tanks ($\varphi_b: 0.15 \to 0.25$)**: $g_7$ is inactive throughout Regime 1 and active only in Regimes 2 and 3 ($GM > 0.8145$ m). **Prediction**: zero impact on Regime 1 (identical $W_{s,\min}$); substantial improvement across Regimes 2 and 3 with a higher $GM_{\max}$ and a delayed transition.
4. **Cargo $+10\%$ heavier ($W_c: 1000 \to 1100$ t)**: $W_c$ directly enters the weight equilibrium and $KG$ (hence $g_5$, $g_7$, and the $\varepsilon$-constraint), which bind across the entire frontier. **Prediction**: shifts the entire frontier strongly upward (higher $W_{s,\min}$) and leftward (lower $GM_{\max}$), because heavier cargo raises $KG$, increases draft, and consumes ballast margin.
5. **Cargo CG $+0.3$ m higher ($h_c: 3.2 \to 3.5$ m)**: $h_c$ directly raises $KG_c = D + h_c$ and hence overall $KG$ along the entire frontier. **Prediction**: shifts the entire frontier upward and leftward across all regimes, though less severely than the $+10\%$ cargo weight increase since total displacement is unchanged.

### Re-Optimization Results vs. Predictions

| Scenario | Feasible | $W_{s,\min}$ (t) | $W_{s,\max}$ (t) | $GM_{\min}$ (m) | $GM_{\max}$ (m) | $\Delta W_{s,\min}$ (t) | $\Delta GM_{\max}$ (m) | Notes |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| Base Case | Yes | 180.049 | 215.200 | 0.3000 | 0.9638 | 0.000 | 0.0000 | Reference |
| 1. Drought ($T_{\max} = 2.40$ m) | Yes | 180.049 | 215.200 | 0.3000 | 0.9638 | 0.000 | 0.0000 | Unchanged extremes; local penalty up to +1.86 t near the knee ($g_1$ active) |
| 2. Narrower lock ($B_{\max} = 10.0$ m) | No | - | - | - | - | - | - | Infeasible: $\max GM$ relaxing $g_5$ = -0.0444 m ($< 0.30$ m) |
| 3. Larger ballast tanks ($\varphi_b = 0.25$) | Yes | 180.049 | 215.200 | 0.3000 | 1.0732 | 0.000 | +0.1093 | Continuous Pareto front generated |
| 4. Cargo +10% heavier ($W_c = 1100$ t) | Yes | 189.453 | 215.200 | 0.3000 | 0.6550 | +9.403 | -0.3088 | Continuous Pareto front generated |
| 5. Cargo CG +0.3 m higher ($h_c = 3.5$ m) | Yes | 184.883 | 215.200 | 0.3000 | 0.7697 | +4.834 | -0.1941 | Continuous Pareto front generated |

All five a priori predictions matched the re-optimized frontiers exactly.

![Pareto Front Sensitivity Analysis Panel](../figures/fig03_sensitivity_panel.png)

![Consolidated Pareto Front Comparison — Sensitivity Analysis](../figures/fig04_sensitivity_overlay.png)

## 6. Set-Based Design Approach (Vectorized 4D Grid)

- **Grid dimensions**: `(36, 36, 36, 36)` = **1,679,616** design combinations evaluated without Python `for` loops.
- **Explored ranges**: $L \in [48.0, 60.0]$ m, $B \in [10.0, 11.0]$ m, $D \in [2.7, 3.9]$ m, $T \in [1.9, 2.8]$ m.
- **Feasible designs**: **53,476** (3.18% of the grid).
- **Non-dominated designs (discrete Pareto front)**: **27**.
- **Computational cost vs. resolution**: Vectorized SBD evaluated $1.68 \times 10^6$ candidates in **0.1699 s** versus **0.8271 s** for the 81-point $\varepsilon$-constraint sweep (4.9× faster here) without requiring derivatives or starting guesses, while revealing the full feasible cloud. However, its resolution is limited by the finite grid spacing ($W_s$ lies $\sim 1$ to $3$ t above the continuous front and misses the exact extremes), and grid cost grows exponentially with the number of design variables ($O(N^d)$), whereas gradient-based $\varepsilon$-constraint achieves machine-precision optima on active boundaries.

![Set-Based Design (4D Grid) vs. Continuous Epsilon-Constraint](../figures/fig05_set_based_design.png)

## 7. Shipowner Recommendation — Candidate Design Specification (Knee Point)

- **Selection criterion**: Exact critical transition $B = B_{\max}$ (vertex $\{g_2, g_7, g_8, g_9\}$).
- **Marginal cost transition**: from **30.82 t/m** before the knee to **221.29 t/m** beyond $B = B_{\max}$ (a **7.2×** jump).

| Quantity | Value | Unit |
| :--- | ---: | :--- |
| Length ($L$) | 55.0000 | m |
| Beam ($B$) | 11.0000 | m |
| Depth ($D$) | 3.0556 | m |
| Draft ($T$) | 2.4312 | m |
| Freeboard ($f = D - T$) | 0.6243 | m |
| Length-to-depth ratio ($L/D$) | 18.0000 | - |
| Length-to-beam ratio ($L/B$) | 5.0000 | - |
| Displacement ($\Delta$) | 1470.892 | t |
| Structural steel weight ($W_s$) | 193.600 | t |
| Ballast weight ($W_b$) | 277.292 | t |
| Deck cargo weight ($W_c$) | 1000.000 | t |
| Equivalent ballast layer height ($h_b$) | 0.4583 | m |
| Center of gravity ($KG$) | 4.4972 | m |
| Center of buoyancy ($KB$) | 1.2156 | m |
| Metacentric radius ($BM$) | 4.1474 | m |
| Initial metacentric height ($GM$) | 0.8659 | m |
| Active constraints | $\{g_2, g_7, g_8, g_9\}$ | - |

**Naval architecture rationale**: This candidate design makes full use of the waterway lock width ($B = 11.00$ m) at the shortest length permitted by the proportion constraint ($L = 55.00$ m, $L/B = 5.0$), delivering $GM = 0.866$ m (nearly $3\times$ the regulatory minimum of $0.30$ m) for only $+13.55$ t of additional steel above the absolute minimum ($180.05$ t). Pushing stability beyond this knee requires stretching the barge up to $60.0$ m to gain only $+0.098$ m of $GM$ at the expense of $+21.60$ t of extra steel—strongly diminishing returns for the shipowner.

![Recommended Design for Shipowner — Critical Transition](../figures/fig06_knee_recommendation.png)
