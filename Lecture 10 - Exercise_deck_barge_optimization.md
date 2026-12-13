# Exercise — Multi-objective optimization of a deck barge

Ocean System Design · Lecture 10 · Synthesis Model — Prof. Daniel Prata Vieira · 2026-11-24

## **Context**

A logistics operator wants to order a deck barge to carry containers on the Tietê–Paraná waterway, in a two-barge pushed convoy. You must size the main dimensions (L, B, D and draft T) with the Lecture 10 synthesis model, using only weights and initial stability, and give the owner the Pareto frontier between cost (steel weight) and stability (GM).

The focus of this assignment is interpreting constraints: which constraints drive the design along each stretch of the frontier, how much stability costs along each stretch (the frontier slope), and what changes when a waterway or owner requirement changes.

Homework, individual or in pairs. Language: Python (NumPy, SciPy, Matplotlib). Complete the manual formulation before using AI, as specified under Tasks.

## **Problem data**

Requirements come from three sources: the owner (cargo), the waterway (locks and draft) and the design rules (structure and stability). Values are representative and adopted for teaching purposes.

|**Source**|**Parameter**|**Symbol**|**Value**|
|---|---|---|---|
|Owner|Deck cargo(≈ 60 loaded TEU,2 tiers)|Wc|1000 t|
|Owner|Cargo CG height above deck|hc|3.2 m|
|Waterway|Maximum navigable draft|T_max|2.80 m|
|Waterway|Maximum beam(12 m wide locks)|B_max|11.0 m|
|Waterway|Maximum length(two barges +pusher in the 142 m lock)|L_max|60.0 m|
|Waterway|Fresh water density|ρ|1.000 t/m³|
|Rule|Minimum freeboard|f_min|0.60 m|
|Rule|Minimum metacentric height|GM_min|0.30 m|
|Rule|Maximum L/D ratio(longitudinal strength)|(L/D)_max|18|
|Rule|Minimum L/B ratio(course stability,convoyformation)|(L/B)_min|5.0|
|Arrangement|Fraction of depth available for ballast tanks (double<br>bottom)|φ_b|0.15|
|Structure|Steel massperplated area,includingstiffeners|c_s|0.12 t/m²|

## **Synthesis model**

The hull is a rectangular box. Draft T is free: ballast Wb closes the weight balance, so flotation equilibrium holds by construction.

### **Weights**

𝛥= 𝜌𝐿𝐵𝑇 𝑊𝑠 = 𝑐𝑠[2𝐿𝐵+ 2𝐷(𝐿+ 𝐵)] 𝑊𝑏 = 𝛥−𝑊𝑠 −𝑊𝑐

The plated area covers the bottom, deck, sides, and end bulkheads. Ballast is fresh water represented by an equivalent uniform layer over the full bottom area L·B. Its mass varies continuously, and h_b is the equivalent layer height, so KG_b = h_b/2. The ballast-volume constraint limits this height to h_b ≤ φ_b D.

### **Centers of gravity**

<!-- Start of picture text -->
𝐾𝐺𝑠 =  𝐿𝐵𝐷+ 𝐷(𝐿+ 𝐵)𝐷 ℎ𝑏 = 𝑊𝑏 𝐾𝐺𝑏 =  ℎ𝑏 𝐾𝐺𝑐 = 𝐷+ ℎ𝑐<br>2𝐿𝐵+ 2𝐷(𝐿+ 𝐵) 𝜌𝐿𝐵 2<br>𝐾𝐺=  𝑊𝑠𝐾𝐺𝑠 + 𝑊𝑏𝐾𝐺𝑏 + 𝑊𝑐𝐾𝐺𝑐<br>𝛥<br><!-- End of picture text -->

### **Initial stability**

<!-- Start of picture text -->
𝐾𝐵=  𝑇 𝐵𝑀= 𝐵2 𝐺𝑀= 𝐾𝐵+ 𝐵𝑀−𝐾𝐺<br>2 12𝑇<br><!-- End of picture text -->

Assumptions: cargo and ballast on the centreline; fresh water; ballast free-surface effects neglected. This is a teaching idealization: the equivalent layer determines ballast volume and vertical moment but does not specify a tank layout or filling strategy. It does not imply that partially filled tanks have no freesurface effect. Do not impose a pressed-full condition or apply a free-surface correction in this exercise. Check the design to verify your implementation: with L = 55 m, B = 11 m, D = 3.1 m and T = 2.4 m, the model must give Ws = 194.3 t, Wb = 257.7 t, KG = 4.584 m and GM = 0.817 m.

## **Formulation**

The problem is bi-objective, with four continuous variables x = (L, B, D, T) and nine inequality constraints.

𝑚𝑖𝑛𝑥𝑊𝑠(𝑥) 𝑚𝑎𝑥𝑥𝐺𝑀(𝑥)

|**#**|**Constraint**|**Formg(x) ≥ 0**|**Source**|
|---|---|---|---|
|g1|Maximum draft|T_max − T|Waterway|
|g2|Maximum beam|B_max − B|Lock|
|g3|Maximum length|L_max − L|Lock|
|g4|Minimum freeboard|(D − T)− f_min|Rule|
|g5|Initial stability|GM − GM_min|Rule|
|g6|Non-negative ballast|Wb|Equilibrium|
|g7|Ballast tank volume|φ_b·L·B·D − Wb/ρ|Arrangement|
|g8|Longitudinal strength|(L/D)_max − L/D|Rule|
|g9|Minimumslenderness|L/B −(L/B)_min|Rule|

To build the frontier, use the **ε-constraint** method: minimize Ws subject to g(x) ≥ 0 and GM(x) ≥ ε, sweeping ε from the GM of the minimum-steel design up to the maximum feasible GM. The slope dWs/dGM of the frontier is the marginal cost of stability, in tonnes of steel per meter of GM.

<!-- Start of picture text -->
𝑚𝑖𝑛𝑥𝑊𝑠(𝑥)  s.t.  𝑔𝑖(𝑥) ≥0, 𝑖= 1, … ,9, 𝐺𝑀(𝑥) ≥𝜀<br><!-- End of picture text -->

## **Tasks**

Stage 1 — Manual hypotheses and formulation: Before using AI for implementation, independently prepare a handwritten formulation. State and justify hypotheses, including the prescribed ballast idealization; define variables, units and domains; derive the weight balance, centers of gravity and stability; and write both objectives and all constraints with their physical meaning. Complete this work before consulting the supplied formulation or implementing the model.

Stage 2 — Numerical implementation with AI assistance. Only after completing Stage 1 may you use AI for implementation in Python. Validate the code against your manual formulation and the check design and resolve discrepancies. Submit the handwritten formulation with the code and results; you remain responsible for their correctness and interpretation.

1. Synthesis model. Implement the model and the nine constraints as functions of x. Check it against the check design and state which constraints it satisfies with slack and which are at their limit.

2. Single-objective optima. Solve min Ws and max GM (SLSQP with multiple starting points). For each optimum, list the active constraints and explain physically why each one is active.

   - The minimum-steel design already needs ballast. Explain why, given that ballast increases draft.

3. Pareto frontier. Build the frontier with the ε-constraint method (at least 40 points) and with the weighted-sum method using normalized objectives (21 weights).

   - Compare how the points of the two methods are distributed and explain why the weighted sum concentrates on a few designs.

4. Active-constraint regimes. Along the frontier, identify the stretches that share the same active set, and plot L, B, D, T, Wb and KG against GM.

   - Explain each transition: which constraint enters, which leaves, and what happens to the slope of the frontier.

   - Estimate the slope dWs/dGM of each stretch by finite differences. How many tonnes of steel does one more meter of GM cost before and after the beam reaches the lock limit?

   - At what point does draft stop increasing with GM? Why?

5. Sensitivity to requirements. Before re-optimizing, use the active sets you found to predict whether each change below should affect the frontier, and on which stretch. Then re-optimize and compare.

   - Drought: T_max drops from 2.80 m to 2.40 m.

   - Narrower lock: B_max = 10 m. What happens to the problem?

   - Larger ballast tanks: φ_b = 0.25.

   - Cargo 10% heavier, or with its CG 0.3 m higher.

6. Set-based approach. Repeat the search as in Lecture 10: evaluate a grid of designs (at least 10⁶ combinations), filter the feasible ones and extract the non-dominated set. Compare with the ε- constraint frontier and discuss computational cost and resolution.

7. Recommendation to the owner. Choose a design on the frontier, justify it using the regimes and the frontier slope, and report its main dimensions, weights, and GM.

Hints: scale the objective (for example, Ws/100) to help SLSQP converge. Use several starting points, because the feasible set is narrow. Treat a constraint as active when its slack is |g| < 10⁻⁴.
