# Technical Report — Multi-Objective Optimization of a Deck Barge (Tietê–Paraná Waterway)

## 1. Model Validation (`x_check = [55.0, 11.0, 3.1, 2.4]`)

- **Displacement ($\Delta$)**: 1452.000 t
- **Structural steel weight ($W_s$)**: 194.304 t (reference: 194.3 t) — **PASS**
- **Ballast weight ($W_b$)**: 257.696 t (reference: 257.7 t) — **PASS**
- **Vertical center of gravity ($KG$)**: 4.5841 m (reference: 4.584 m) — **PASS**
- **Initial metacentric height ($GM$)**: 0.8173 m (reference: 0.817 m) — **PASS**
- **Maximum analytical vs. finite-difference Jacobian error**: `9.99e-07`

| Constraint | Description | Value $g_i(x)$ | Status |
| :--- | :--- | ---: | :--- |
| `g1` | Maximum draft (T_max - T >= 0) | 0.40000 | Slack |
| `g2` | Maximum beam (B_max - B >= 0) | 0.00000 | Active (binding) |
| `g3` | Maximum length (L_max - L >= 0) | 5.00000 | Slack |
| `g4` | Minimum freeboard ((D - T) - f_min >= 0) | 0.10000 | Slack |
| `g5` | Minimum initial stability (GM - GM_min >= 0) | 0.51733 | Slack |
| `g6` | Non-negative ballast (W_b >= 0) | 257.69600 | Slack |
| `g7` | Ballast tank capacity (phi_b*L*B*D - W_b/rho >= 0) | 23.62900 | Slack |
| `g8` | Maximum length-to-depth ratio ((L/D)_max - L/D >= 0) | 0.25806 | Slack |
| `g9` | Minimum length-to-beam ratio (L/B - (L/B)_min >= 0) | 0.00000 | Active (binding) |

## 2. Single-Objective Optima (SLSQP + Multi-Start)

| Problem | $L$ (m) | $B$ (m) | $D$ (m) | $T$ (m) | $\Delta$ (t) | $W_s$ (t) | $W_b$ (t) | $KG$ (m) | $GM$ (m) | Active Constraints |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| $\min W_s$ | 53.040 | 10.608 | 2.947 | 2.347 | 1320.4 | **180.05** | 140.3 | 4.869 | 0.3000 | `{g4, g5, g8, g9}` |
| $\max GM$ | 60.000 | 11.000 | 3.333 | 2.341 | 1545.2 | 215.20 | 330.0 | 4.514 | **0.9638** | `{g2, g3, g7, g8}` |

## 3. Pareto Front: $\varepsilon$-constraint vs. Weighted Sum

- **$\varepsilon$-constraint**: 81 evenly spaced points across $GM \in [0.3000, 0.9638]$ m (runtime: 0.86 s), smoothly capturing all active-constraint regimes.
- **Weighted sum**: 21 uniform weights $w \in [0, 1]$ (runtime: 0.73 s). Because the Pareto front is nearly piecewise linear with a sharp kink at $B = B_{\max}$, uniform weights cluster heavily at the endpoints and the knee, leaving wide gaps along the intermediate segments.

## 4. Active-Constraint Regimes and Marginal Slope ($dW_s/dGM$)

| Regime | $GM$ Range (m) | $W_s$ Range (t) | Active Constraints | Mean $dW_s/dGM$ (t/m) | Secant $dW_s/dGM$ (t/m) |
| :---: | :---: | :---: | :--- | ---: | ---: |
| 1 | [0.3000, 0.8062] | [180.05, 191.81] | `{g4, g8, g9}` | 23.23 | 23.23 |
| 2 | [0.8145, 0.8643] | [192.02, 193.55] | `{g7, g8, g9}` | 30.82 | 30.82 |
| 3 | [0.8726, 0.9638] | [195.01, 215.20] | `{g2, g7, g8}` | 221.29 | 221.24 |

### Naval Architecture Interpretation of Regime Transitions

- **Regime 1 (`{g4, g8, g9}`)**: The hull scales homothetically along minimum freeboard ($g_4$), maximum slenderness $L/D = 18$ ($g_8$), and minimum $L/B = 5$ ($g_9$). Increasing beam $B$ raises $BM = B^2/(12T)$ while added ballast $W_b$ lowers $KG$, yielding stability gains at low structural steel cost.
- **Regime 2 (`{g7, g8, g9}`)**: Ballast tanks reach full capacity ($g_7$ becomes active). Freeboard gains slack ($g_4$ becomes inactive) as draft $T$ stops tracking $D - f_{\min}$, while beam continues growing toward the lock limit.
- **Regime 3 (`{g2, g7, g8}`)**: Beam saturates at the lock width limit ($B = B_{\max} = 11.0$ m, $g_2$ active) and $L/B > 5$ ($g_9$ inactive). Unable to increase $B$ further, additional $GM$ can only be obtained by elongating $L$ (up to $60$ m) and raising $D = L/18$ to create extra ballast volume and reduce draft, causing the marginal steel cost $dW_s/dGM$ to jump sharply.

## 5. Sensitivity Analysis

| Scenario | Feasible | $W_{s,\min}$ (t) | $W_{s,\max}$ (t) | $GM_{\min}$ (m) | $GM_{\max}$ (m) | $\Delta W_{s,\min}$ (t) | $\Delta GM_{\max}$ (m) | Notes |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| Base Case | Yes | 180.049 | 215.200 | 0.3000 | 0.9638 | 0.000 | 0.0000 | Reference |
| 1. Drought ($T_{\max} = 2.40$ m) | Yes | 180.049 | 215.200 | 0.3000 | 0.9638 | +0.000 | +0.0000 | Unchanged extremes; local penalty up to +1.86 t near the knee (g1 active) |
| 2. Narrower lock ($B_{\max} = 10.0$ m) | No | - | - | - | - | - | - | Infeasible: max GM relaxing g5 = -0.0444 m (< 0.30 m) |
| 3. Larger ballast tanks ($\varphi_b = 0.25$) | Yes | 180.049 | 215.200 | 0.3000 | 1.0732 | -0.000 | +0.1093 | Continuous Pareto front generated |
| 4. Cargo +10% heavier ($W_c = 1100$ t) | Yes | 189.453 | 215.200 | 0.3000 | 0.6550 | +9.403 | -0.3088 | Continuous Pareto front generated |
| 5. Cargo CG +0.3 m higher ($h_c = 3.5$ m) | Yes | 184.883 | 215.200 | 0.3000 | 0.7697 | +4.834 | -0.1941 | Continuous Pareto front generated |

## 6. Set-Based Design Approach (Vectorized 4D Grid)

- **Grid dimensions**: `(36, 36, 36, 36)` = **1,679,616** design combinations evaluated without Python `for` loops.
- **Explored ranges**: $L \in (48.0, 60.0)$ m, $B \in (10.0, 11.0)$ m, $D \in (2.7, 3.9)$ m, $T \in (1.9, 2.8)$ m.
- **Feasible designs**: **53,476** (3.18% of the grid).
- **Non-dominated designs (discrete Pareto front)**: **27**.
- **Runtime comparison**: **0.1817 s** for vectorized SBD vs. **0.8574 s** for continuous $\varepsilon$-constraint (4.7× faster for broad design-space exploration, with a small discretization gap relative to continuous SLSQP).

## 7. Shipowner Recommendation — Candidate Design Specification (Knee Point)

- **Selection criterion**: Exact critical transition B = B_max (vertex {g2, g7, g8, g9}).
- **Marginal cost transition**: from **30.82 t/m** before the knee to **221.29 t/m** beyond $B = B_{\max}$ (a **7.2×** jump).

| Quantity | Value | Unit |
| :--- | ---: | :--- |
| Length (L) | 55.0000 | m |
| Beam (B) | 11.0000 | m |
| Depth (D) | 3.0556 | m |
| Draft (T) | 2.4312 | m |
| Freeboard (f = D - T) | 0.6243 | m |
| Length-to-depth ratio (L/D) | 18.0000 | - |
| Length-to-beam ratio (L/B) | 5.0000 | - |
| Displacement (Delta) | 1470.892 | t |
| Structural steel weight (W_s) | 193.600 | t |
| Ballast weight (W_b) | 277.292 | t |
| Deck cargo weight (W_c) | 1000.000 | t |
| Equivalent ballast layer height (h_b) | 0.4583 | m |
| Center of gravity (KG) | 4.4972 | m |
| Center of buoyancy (KB) | 1.2156 | m |
| Metacentric radius (BM) | 4.1474 | m |
| Initial metacentric height (GM) | 0.8659 | m |
| Active constraints | {g2, g7, g8, g9} | - |

**Naval architecture rationale**: This candidate design makes full use of the waterway lock width ($B = 11.00$ m) at the shortest length permitted by the proportion constraint ($L = 55.00$ m, $L/B = 5.0$), delivering $GM = 0.866$ m (nearly $3\times$ the regulatory minimum of $0.30$ m) for only $+13.55$ t of additional steel above the absolute minimum ($180.05$ t). Pushing stability beyond this knee requires stretching the barge up to $60$ m to gain only $+0.098$ m of $GM$ at the expense of $+21.60$ t of extra steel—strongly diminishing returns for the shipowner.
