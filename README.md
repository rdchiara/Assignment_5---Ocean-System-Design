# Multi-Objective Optimization of a Deck Barge (Tietê–Paraná Waterway)

**Ocean System Design · Lecture 10 — Synthesis Model (Assignment 5)**

This repository implements the numerical modeling, multi-objective optimization, active-constraint regime analysis, sensitivity study, and Set-Based Design (SBD) exploration for a container deck barge operating in a two-barge pushed convoy on the **Tietê–Paraná Waterway**.

The goal is to determine the main hull dimensions $x = [L, B, D, T]$ that balance **structural steel weight** ($W_s$, proxy for acquisition cost) against **initial transverse stability** ($GM$), while interpreting the governing constraints along each stretch of the Pareto front.

---

## Problem Summary

- **Design variables**: Length $L$, Beam $B$, Depth $D$, and Draft $T$ (in meters).
- **Objectives**:
  - Minimize structural steel weight: $\min W_s(x)$
  - Maximize initial metacentric height: $\max GM(x)$
- **Constraints** ($g_i(x) \ge 0$, active when $|g_i(x)| < 10^{-4}$):
  - `g1`: Maximum navigable draft ($T \le 2.80\text{ m}$)
  - `g2`: Lock beam limit ($B \le 11.0\text{ m}$)
  - `g3`: Lock length limit ($L \le 60.0\text{ m}$)
  - `g4`: Minimum freeboard ($D - T \ge 0.60\text{ m}$)
  - `g5`: Minimum initial stability ($GM \ge 0.30\text{ m}$)
  - `g6`: Non-negative ballast ($W_b \ge 0$)
  - `g7`: Double-bottom ballast capacity ($W_b / \rho \le 0.15\,L B D$)
  - `g8`: Longitudinal strength slenderness ($L/D \le 18.0$)
  - `g9`: Course-stability / convoy proportion ($L/B \ge 5.0$)

---

## Repository Structure

```text
.
├── model.py                     # Physical synthesis model, 9 constraints, exact analytical Jacobian & vectorized NumPy evaluation
├── optimization.py              # Feasibility check (Phase I), SLSQP multi-start, epsilon-constraint, weighted sum, and 4D SBD
├── analysis.py                  # Active-constraint regime detection, marginal slopes dW_s/dGM, knee detection, plots & export
├── main.py                      # End-to-end runner for Tasks 1–7
├── Lecture 10 - Exercise_deck_barge_optimization.md
├── outputs/
│   ├── figures/                 # High-resolution plots (.pdf and .png at 300 dpi)
│   └── results/                 # Numerical tables (.csv) and full technical report (summary_report.md)
└── README.md
```

---

## How to Run

### Prerequisites
- Python 3.10+
- `numpy`, `scipy`, `matplotlib`

```bash
pip install numpy scipy matplotlib
```

### Execute the Full Pipeline (Tasks 1–7)

```bash
python3 main.py
```

The script automatically:
1. Validates the synthesis model and analytical Jacobian at `x_check = [55.0, 11.0, 3.1, 2.4]` using `assert`.
2. Solves the single-objective optima ($\min W_s$ and $\max GM$) via multi-start `SLSQP`.
3. Builds the Pareto front via $\varepsilon$-constraint (81 points) and normalized weighted sum (21 uniform weights).
4. Detects active-constraint regimes, transitions, and marginal slopes $dW_s/dGM$.
5. Runs the 5 sensitivity scenarios (including formal infeasibility detection for $B_{\max} = 10.0\text{ m}$).
6. Performs a vectorized 4D Set-Based Design search ($36^4 = 1{,}679{,}616$ designs without Python `for` loops).
7. Identifies the critical knee point ($B = B_{\max}$) and exports all figures (`.pdf`/`.png`), CSV tables, and [outputs/results/summary_report.md](outputs/results/summary_report.md).

---

## Key Results

### Single-Objective Optima & Recommended Design

| Design | $L$ (m) | $B$ (m) | $D$ (m) | $T$ (m) | $\Delta$ (t) | $W_s$ (t) | $W_b$ (t) | $KG$ (m) | $GM$ (m) | Active Constraints |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **$\min W_s$** | 53.04 | 10.61 | 2.95 | 2.35 | 1320.4 | **180.05** | 140.3 | 4.869 | 0.300 | `{g4, g5, g8, g9}` |
| **Recommended (Knee)** | **55.00** | **11.00** | **3.06** | **2.43** | **1470.9** | **193.60** | **277.3** | **4.497** | **0.866** | **`{g2, g7, g8, g9}`** |
| **$\max GM$** | 60.00 | 11.00 | 3.33 | 2.34 | 1545.2 | 215.20 | 330.0 | 4.514 | **0.964** | `{g2, g3, g7, g8}` |

### Active-Constraint Regimes Along the Pareto Front

| Regime | $GM$ Range (m) | Active Set | Marginal Cost $dW_s/dGM$ (t/m) | Physical Driver |
| :---: | :---: | :--- | ---: | :--- |
| **1** | `[0.300, 0.806]` | `{g4, g8, g9}` | **23.2** | Homothetic scaling with increasing beam and bottom ballast (`T` rises up to `2.443 m`). |
| **2** | `[0.815, 0.864]` | `{g7, g8, g9}` | **30.8** | Ballast tanks saturate (`g7` enters, `g4` leaves); draft begins decreasing as beam reaches `11.0 m`. |
| **3** | `[0.873, 0.964]` | `{g2, g7, g8}` | **221.3** | Beam hits lock limit (`g2` enters, `g9` leaves); stability can only grow by elongating `L` to `60 m` (**7.2× jump** in marginal cost). |

### Sensitivity & Set-Based Design Highlights

- **Drought ($T_{\max} = 2.40\text{ m}$)**: Endpoints remain unchanged; local penalty up to $+1.86\text{ t}$ near the knee where draft exceeds $2.40\text{ m}$.
- **Narrower lock ($B_{\max} = 10.0\text{ m}$)**: **Infeasible** — even relaxing $GM \ge 0.30\text{ m}$, the maximum achievable stability is $GM = -0.044\text{ m}$ (unstable) due to the quadratic drop in $BM = B^2/(12T)$.
- **Larger ballast tanks ($\varphi_b = 0.25$)**: No effect in Regime 1; extends maximum stability to $GM_{\max} = 1.073\text{ m}$ ($+0.109\text{ m}$).
- **Heavier cargo ($W_c = 1100\text{ t}$) & higher cargo CG ($h_c = 3.5\text{ m}$)**: Degrade the entire frontier ($W_{s,\min}$ rises by $+9.40\text{ t}$ and $+4.83\text{ t}$; $GM_{\max}$ drops to $0.655\text{ m}$ and $0.770\text{ m}$, respectively).
- **Set-Based Design ($36^4 = 1{,}679{,}616$ points)**: Finds **53,476 feasible designs** and **27 discrete Pareto points** in ~`0.16 s` (vs. ~`0.94 s` for continuous $\varepsilon$-constraint).

---

## Figures

### Pareto Front: $\varepsilon$-constraint vs. Weighted Sum
![Pareto Comparison](outputs/figures/fig01_pareto_comparison.png)

### Design Variables, Marginal Slope, and Active-Constraint Regimes
![Regimes and Design Variables](outputs/figures/fig02_regimes_and_variables.png)

### Sensitivity Analysis
![Sensitivity Panel](outputs/figures/fig03_sensitivity_panel.png)

### Set-Based Design (4D Grid) vs. Continuous $\varepsilon$-constraint
![Set-Based Design](outputs/figures/fig05_set_based_design.png)

### Shipowner Recommendation (Knee Point at $B = B_{\max}$)
![Recommended Design](outputs/figures/fig06_knee_recommendation.png)

---

## Full Report & Data Tables

For the complete naval architecture analysis, a priori sensitivity predictions, and detailed discussion of every task, see:
- **Technical Report**: [outputs/results/summary_report.md](outputs/results/summary_report.md)
- **CSV Datasets**: [outputs/results/](outputs/results/)
