"""
Rotinas de otimização mono-objetivo, multiobjetivo (epsilon-constraint e soma
ponderada), verificação de factibilidade e abordagem Set-Based Design (SBD)
para a barcaça de convés da Hidrovia Tietê–Paraná.
"""

from __future__ import annotations

import time
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import minimize

from model import (
    BargeParameters,
    CONSTRAINT_NAMES,
    evaluate_barge,
    evaluate_barge_vectorized,
    evaluate_constraints,
    evaluate_gm_and_grad,
    get_active_constraints,
    grad_steel_weight,
    is_feasible,
    jacobian_constraints,
    objective_steel_weight,
)


# Fatores de escala internos para melhorar o condicionamento numérico no SLSQP.
# g6 (W_b) e g7 (capacidade de lastro) têm ordem 10^2-10^3; as demais têm ordem 10^0-10^1.
_CONSTRAINT_SCALES = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 100.0, 100.0, 10.0, 1.0], dtype=float)
_WS_SCALE = 100.0


def get_variable_bounds(params: BargeParameters) -> List[Tuple[float, float]]:
    """Define limites físicos razoáveis para [L, B, D, T]."""
    return [
        (25.0, params.L_max),
        (5.0, params.B_max),
        (1.5, 7.0),
        (0.8, params.T_max),
    ]


def generate_initial_guesses(
    params: BargeParameters,
    n_starts: int = 40,
    seed: int = 42,
) -> np.ndarray:
    """
    Gera chutes iniciais variados dentro dos limites físicos usando amostragem
    estratificada (Hipercubo Latino simplificado) somada a pontos de referência.
    """
    bounds = get_variable_bounds(params)
    lo = np.array([b[0] for b in bounds], dtype=float)
    hi = np.array([b[1] for b in bounds], dtype=float)

    # Pontos determinísticos de referência relevantes para a física da barcaça
    anchors = np.array(
        [
            [min(55.0, params.L_max), params.B_max, 3.1, min(2.4, params.T_max)],
            [params.L_max, params.B_max, 3.4, params.T_max],
            [min(50.0, params.L_max), params.B_max, 3.0, min(2.2, params.T_max)],
            [min(45.0, params.L_max), min(9.0, params.B_max), 3.4, params.T_max],
            [params.L_max, min(10.0, params.B_max), 3.4, params.T_max],
            [min(58.0, params.L_max), params.B_max, 3.33, min(2.7, params.T_max)],
        ],
        dtype=float,
    )
    anchors = np.clip(anchors, lo + 1e-3, hi - 1e-3)

    n_lhs = max(n_starts - len(anchors), 0)
    rng = np.random.default_rng(seed)
    lhs = np.zeros((n_lhs, 4), dtype=float)
    if n_lhs > 0:
        for j in range(4):
            perm = rng.permutation(n_lhs)
            u = (perm + rng.uniform(0.0, 1.0, size=n_lhs)) / n_lhs
            # Prioriza levemente a região útil de D (2.2 a 5.0 m) e T (1.4 a T_max)
            low_j = lo[j]
            high_j = hi[j]
            if j == 2:
                low_j = max(lo[j], 2.0)
                high_j = min(hi[j], 5.5)
            elif j == 3:
                low_j = max(lo[j], 1.2)
            lhs[:, j] = low_j + u * (high_j - low_j)
        return np.vstack([anchors, lhs])
    return anchors[:n_starts]


def _base_constraints_slsqp(params: BargeParameters) -> List[Dict[str, object]]:
    """Constrói a lista de restrições escalonadas para o SLSQP."""

    def fun(x: np.ndarray) -> np.ndarray:
        return evaluate_constraints(x, params) / _CONSTRAINT_SCALES

    def jac(x: np.ndarray) -> np.ndarray:
        return jacobian_constraints(x, params) / _CONSTRAINT_SCALES[:, None]

    return [{"type": "ineq", "fun": fun, "jac": jac}]


def _pack_solution(
    x: np.ndarray,
    params: BargeParameters,
    success: bool,
    message: str,
    nit: int,
    active_tol: float = 1e-4,
) -> Dict[str, object]:
    """Empacota o resultado completo de um ponto ótimo."""
    ev = evaluate_barge(x, params)
    g = ev["g"]
    return {
        "x": np.array(x, dtype=float),
        "L": ev["L"],
        "B": ev["B"],
        "D": ev["D"],
        "T": ev["T"],
        "delta": ev["delta"],
        "W_s": ev["W_s"],
        "W_b": ev["W_b"],
        "h_b": ev["h_b"],
        "KG_s": ev["KG_s"],
        "KG_b": ev["KG_b"],
        "KG_c": ev["KG_c"],
        "KG": ev["KG"],
        "KB": ev["KB"],
        "BM": ev["BM"],
        "GM": ev["GM"],
        "freeboard": ev["freeboard"],
        "L_over_D": ev["L_over_D"],
        "L_over_B": ev["L_over_B"],
        "g": g,
        "min_g": float(np.min(g)),
        "feasible": is_feasible(g),
        "active_constraints": get_active_constraints(g, tol=active_tol),
        "success": bool(success),
        "message": str(message),
        "nit": int(nit),
    }


def check_feasibility(
    params: BargeParameters,
    n_starts: int = 40,
    seed: int = 123,
) -> Dict[str, object]:
    """
    Verifica rigorosamente se existe ao menos um projeto factível para os
    parâmetros fornecidos, resolvendo o problema de fase I:
        max s   sujeito a   g_i(x) / scale_i >= s.

    Caso seja infactível, calcula também o máximo GM atingível ignorando apenas
    g5 (GM >= GM_min) para diagnóstico físico.
    """
    bounds_x = get_variable_bounds(params)
    bounds_z = bounds_x + [(-10.0, 10.0)]
    guesses_x = generate_initial_guesses(params, n_starts=n_starts, seed=seed)

    def obj(z: np.ndarray) -> float:
        return float(-z[4])

    def grad_obj(_: np.ndarray) -> np.ndarray:
        return np.array([0.0, 0.0, 0.0, 0.0, -1.0], dtype=float)

    def con_fun(z: np.ndarray) -> np.ndarray:
        return evaluate_constraints(z[:4], params) / _CONSTRAINT_SCALES - z[4]

    def con_jac(z: np.ndarray) -> np.ndarray:
        J = np.zeros((9, 5), dtype=float)
        J[:, :4] = jacobian_constraints(z[:4], params) / _CONSTRAINT_SCALES[:, None]
        J[:, 4] = -1.0
        return J

    best_s = -np.inf
    best_x = None

    for x0 in guesses_x:
        s0 = float(np.min(evaluate_constraints(x0, params) / _CONSTRAINT_SCALES))
        z0 = np.append(x0, np.clip(s0, -5.0, 5.0))
        res = minimize(
            obj,
            z0,
            jac=grad_obj,
            method="SLSQP",
            bounds=bounds_z,
            constraints=[{"type": "ineq", "fun": con_fun, "jac": con_jac}],
            options={"ftol": 1e-10, "maxiter": 400, "disp": False},
        )
        g_scaled = evaluate_constraints(res.x[:4], params) / _CONSTRAINT_SCALES
        real_s = float(np.min(g_scaled))
        if real_s > best_s:
            best_s = real_s
            best_x = res.x[:4].copy()

    ev = evaluate_barge(best_x, params)
    feasible = is_feasible(ev["g"], tol=1e-6)

    # Diagnóstico adicional quando infactível: qual o máximo GM respeitando as demais restrições?
    relaxed_gm_sol = None
    if not feasible:
        mask_no_g5 = np.array([i != 4 for i in range(9)], dtype=bool)
        scales_no_g5 = _CONSTRAINT_SCALES[mask_no_g5]

        def obj_gm(x: np.ndarray) -> float:
            gm, _ = evaluate_gm_and_grad(x, params)
            return -gm

        def grad_gm(x: np.ndarray) -> np.ndarray:
            _, d_gm = evaluate_gm_and_grad(x, params)
            return -d_gm

        def con_no_g5(x: np.ndarray) -> np.ndarray:
            return evaluate_constraints(x, params)[mask_no_g5] / scales_no_g5

        def jac_no_g5(x: np.ndarray) -> np.ndarray:
            return jacobian_constraints(x, params)[mask_no_g5] / scales_no_g5[:, None]

        best_gm_relaxed = -np.inf
        best_x_relaxed = None
        for x0 in guesses_x:
            res = minimize(
                obj_gm,
                x0,
                jac=grad_gm,
                method="SLSQP",
                bounds=bounds_x,
                constraints=[{"type": "ineq", "fun": con_no_g5, "jac": jac_no_g5}],
                options={"ftol": 1e-10, "maxiter": 400, "disp": False},
            )
            g_all = evaluate_constraints(res.x, params)
            if np.all(g_all[mask_no_g5] >= -1e-6):
                gm_val = evaluate_barge(res.x, params)["GM"]
                if gm_val > best_gm_relaxed:
                    best_gm_relaxed = gm_val
                    best_x_relaxed = res.x.copy()
        if best_x_relaxed is not None:
            relaxed_gm_sol = _pack_solution(
                best_x_relaxed, params, True, "Máximo GM relaxando g5", 0
            )

    return {
        "feasible": feasible,
        "max_min_scaled_margin": best_s,
        "best_point": _pack_solution(best_x, params, feasible, "Fase I", 0),
        "relaxed_max_gm": relaxed_gm_sol,
    }


def solve_single_objective(
    objective: str,
    params: BargeParameters = BargeParameters(),
    n_starts: int = 40,
    seed: int = 42,
    extra_guesses: Optional[List[np.ndarray]] = None,
) -> Dict[str, object]:
    """
    Tarefa 2 — Resolve os problemas mono-objetivo via SLSQP com multi-start:
        - objective == 'min_Ws': minimiza W_s(x) / 100
        - objective == 'max_GM': maximiza GM(x) (minimiza -GM(x))
    """
    if objective not in ("min_Ws", "max_GM"):
        raise ValueError("objective deve ser 'min_Ws' ou 'max_GM'.")

    bounds = get_variable_bounds(params)
    constraints = _base_constraints_slsqp(params)
    guesses = generate_initial_guesses(params, n_starts=n_starts, seed=seed)
    if extra_guesses:
        guesses = np.vstack([np.asarray(extra_guesses, dtype=float), guesses])

    if objective == "min_Ws":
        def obj_fun(x: np.ndarray) -> float:
            return objective_steel_weight(x, params) / _WS_SCALE

        def obj_jac(x: np.ndarray) -> np.ndarray:
            return grad_steel_weight(x, params) / _WS_SCALE
    else:
        def obj_fun(x: np.ndarray) -> float:
            gm, _ = evaluate_gm_and_grad(x, params)
            return -gm

        def obj_jac(x: np.ndarray) -> np.ndarray:
            _, d_gm = evaluate_gm_and_grad(x, params)
            return -d_gm

    best_sol = None
    best_metric = np.inf
    n_converged = 0

    for x0 in guesses:
        res = minimize(
            obj_fun,
            x0,
            jac=obj_jac,
            method="SLSQP",
            bounds=bounds,
            constraints=constraints,
            options={"ftol": 1e-11, "maxiter": 500, "disp": False},
        )
        g = evaluate_constraints(res.x, params)
        if is_feasible(g, tol=1e-6):
            if res.success:
                n_converged += 1
            metric = obj_fun(res.x)
            if metric < best_metric:
                best_metric = metric
                best_sol = _pack_solution(res.x, params, res.success, res.message, res.nit)

    if best_sol is None:
        raise RuntimeError(
            f"Nenhuma solução factível encontrada para '{objective}'."
        )

    best_sol["n_starts"] = int(len(guesses))
    best_sol["n_converged_feasible"] = int(n_converged)
    return best_sol


def _solve_single_epsilon_point(
    eps_gm: float,
    params: BargeParameters,
    guesses: List[np.ndarray],
) -> Optional[Dict[str, object]]:
    """Resolve min W_s/100 sujeito a g_i(x) >= 0 e GM(x) >= eps_gm."""
    bounds = get_variable_bounds(params)
    base_cons = _base_constraints_slsqp(params)

    def gm_con_fun(x: np.ndarray) -> float:
        gm, _ = evaluate_gm_and_grad(x, params)
        return gm - eps_gm

    def gm_con_jac(x: np.ndarray) -> np.ndarray:
        _, d_gm = evaluate_gm_and_grad(x, params)
        return d_gm

    constraints = base_cons + [{"type": "ineq", "fun": gm_con_fun, "jac": gm_con_jac}]

    def obj_fun(x: np.ndarray) -> float:
        return objective_steel_weight(x, params) / _WS_SCALE

    def obj_jac(x: np.ndarray) -> np.ndarray:
        return grad_steel_weight(x, params) / _WS_SCALE

    best_sol = None
    best_ws = np.inf

    for x0 in guesses:
        res = minimize(
            obj_fun,
            x0,
            jac=obj_jac,
            method="SLSQP",
            bounds=bounds,
            constraints=constraints,
            options={"ftol": 1e-11, "maxiter": 500, "disp": False},
        )
        ev = evaluate_barge(res.x, params)
        if is_feasible(ev["g"], tol=1e-6) and (ev["GM"] >= eps_gm - 1e-6):
            if ev["W_s"] < best_ws:
                best_ws = ev["W_s"]
                best_sol = _pack_solution(res.x, params, res.success, res.message, res.nit)
                best_sol["epsilon"] = float(eps_gm)

    return best_sol


def solve_epsilon_constraint(
    params: BargeParameters = BargeParameters(),
    n_points: int = 81,
    n_starts_extremes: int = 40,
    seed: int = 42,
) -> Dict[str, object]:
    """
    Tarefa 3 — Gera a fronteira de Pareto contínua pelo método epsilon-constraint.
    Usa warm start em varredura progressiva + chutes de backup + polimento reverso
    para garantir convergência global, suavidade e monotonicidade estrita de W_s(GM).
    """
    t0 = time.perf_counter()

    feas_check = check_feasibility(params, n_starts=30, seed=seed)
    if not feas_check["feasible"]:
        elapsed = time.perf_counter() - t0
        return {
            "feasible": False,
            "feasibility_report": feas_check,
            "points": [],
            "elapsed_seconds": elapsed,
        }

    # Extremos mono-objetivo
    sol_min_ws = solve_single_objective(
        "min_Ws",
        params,
        n_starts=n_starts_extremes,
        seed=seed,
        extra_guesses=[feas_check["best_point"]["x"]],
    )
    sol_max_gm = solve_single_objective(
        "max_GM",
        params,
        n_starts=n_starts_extremes,
        seed=seed + 1,
        extra_guesses=[sol_min_ws["x"], feas_check["best_point"]["x"]],
    )

    gm_lo = float(sol_min_ws["GM"])
    gm_hi = float(sol_max_gm["GM"])
    eps_grid = np.linspace(gm_lo, gm_hi, n_points)

    backup_pool = generate_initial_guesses(params, n_starts=12, seed=seed + 10)

    points: List[Dict[str, object]] = []
    # Primeiro ponto: exatamente o ótimo de min W_s
    first_pt = dict(sol_min_ws)
    first_pt["epsilon"] = float(eps_grid[0])
    points.append(first_pt)

    # Varredura progressiva com warm start
    for k in range(1, n_points):
        eps_k = float(eps_grid[k])
        # No último ponto, aplicamos folga numérica minúscula (1e-8) para evitar
        # infactibilidade por arredondamento exatamente no limite GM_max
        eps_eff = eps_k - 1e-8 if k == n_points - 1 else eps_k

        prev_x = points[-1]["x"]
        alpha = k / max(n_points - 1, 1)
        interp_x = (1.0 - alpha) * sol_min_ws["x"] + alpha * sol_max_gm["x"]

        primary_guesses = [prev_x, interp_x, sol_max_gm["x"]]
        sol = _solve_single_epsilon_point(eps_eff, params, primary_guesses)

        # Backup com chutes extras caso não converja ou dê salto anômalo
        need_backup = sol is None or (not sol["success"])
        if sol is not None and len(points) >= 2:
            prev_ws = points[-1]["W_s"]
            if sol["W_s"] < prev_ws - 1e-4:
                # O novo ponto tem GM maior e W_s menor -> o anterior era subótimo!
                need_backup = False
        if need_backup:
            extra = [prev_x, sol_max_gm["x"], sol_min_ws["x"]] + list(backup_pool)
            sol_backup = _solve_single_epsilon_point(eps_eff, params, extra)
            if sol_backup is not None and (
                sol is None or sol_backup["W_s"] < sol["W_s"]
            ):
                sol = sol_backup

        if sol is None:
            if k == n_points - 1:
                sol = dict(sol_max_gm)
                sol["epsilon"] = eps_k
            else:
                raise RuntimeError(
                    f"Falha de convergência no ponto epsilon={eps_k:.6f}."
                )
        else:
            sol["epsilon"] = eps_k
        points.append(sol)

    # Passagem de polimento reverso (do maior GM para o menor GM):
    # garante que nenhum ponto intermediário ficou preso em mínimo local.
    for k in range(n_points - 2, 0, -1):
        eps_k = float(eps_grid[k])
        cand = _solve_single_epsilon_point(
            eps_k,
            params,
            [points[k + 1]["x"], points[k - 1]["x"]],
        )
        if cand is not None and cand["W_s"] < points[k]["W_s"] - 1e-6:
            cand["epsilon"] = eps_k
            points[k] = cand

    # Garantir que o último ponto tenha o menor W_s possível em GM_max
    if sol_max_gm["W_s"] < points[-1]["W_s"] - 1e-6:
        last_pt = dict(sol_max_gm)
        last_pt["epsilon"] = float(eps_grid[-1])
        points[-1] = last_pt

    elapsed = time.perf_counter() - t0
    return {
        "feasible": True,
        "feasibility_report": feas_check,
        "sol_min_ws": sol_min_ws,
        "sol_max_gm": sol_max_gm,
        "eps_grid": eps_grid,
        "points": points,
        "elapsed_seconds": elapsed,
    }


def solve_weighted_sum(
    params: BargeParameters,
    sol_min_ws: Dict[str, object],
    sol_max_gm: Dict[str, object],
    n_weights: int = 21,
    seed: int = 99,
) -> Dict[str, object]:
    """
    Tarefa 3 — Gera a fronteira de Pareto pelo método da soma ponderada,
    normalizando os dois objetivos entre 0 e 1 a partir dos extremos da Tarefa 2:
        J(x; w) = w * (W_s - W_s_min)/(W_s_max - W_s_min)
                + (1 - w) * (GM_max - GM)/(GM_max - GM_min)
    para n_weights pesos uniformes w in [0, 1].
    """
    t0 = time.perf_counter()
    ws_min = float(sol_min_ws["W_s"])
    ws_max = float(sol_max_gm["W_s"])
    gm_min = float(sol_min_ws["GM"])
    gm_max = float(sol_max_gm["GM"])

    d_ws = max(ws_max - ws_min, 1e-9)
    d_gm = max(gm_max - gm_min, 1e-9)

    weights = np.linspace(0.0, 1.0, n_weights)
    bounds = get_variable_bounds(params)
    constraints = _base_constraints_slsqp(params)
    base_guesses = list(generate_initial_guesses(params, n_starts=15, seed=seed))

    points: List[Dict[str, object]] = []
    prev_x = sol_max_gm["x"]

    for w in weights:
        w_val = float(w)

        def obj_fun(x: np.ndarray) -> float:
            ws = objective_steel_weight(x, params)
            gm, _ = evaluate_gm_and_grad(x, params)
            f1_norm = (ws - ws_min) / d_ws
            f2_norm = (gm_max - gm) / d_gm
            return w_val * f1_norm + (1.0 - w_val) * f2_norm

        def obj_jac(x: np.ndarray) -> np.ndarray:
            g_ws = grad_steel_weight(x, params)
            _, g_gm = evaluate_gm_and_grad(x, params)
            return w_val * (g_ws / d_ws) + (1.0 - w_val) * (-g_gm / d_gm)

        guesses = [prev_x, sol_min_ws["x"], sol_max_gm["x"]] + base_guesses
        best_sol = None
        best_val = np.inf

        for x0 in guesses:
            res = minimize(
                obj_fun,
                x0,
                jac=obj_jac,
                method="SLSQP",
                bounds=bounds,
                constraints=constraints,
                options={"ftol": 1e-11, "maxiter": 500, "disp": False},
            )
            ev = evaluate_barge(res.x, params)
            if is_feasible(ev["g"], tol=1e-6):
                val = obj_fun(res.x)
                if val < best_val:
                    best_val = val
                    best_sol = _pack_solution(
                        res.x, params, res.success, res.message, res.nit
                    )
                    best_sol["weight_w"] = w_val
                    best_sol["weighted_obj"] = float(val)

        if best_sol is None:
            raise RuntimeError(f"Falha na soma ponderada para w={w_val:.3f}.")
        prev_x = best_sol["x"]
        points.append(best_sol)

    elapsed = time.perf_counter() - t0
    return {
        "weights": weights,
        "points": points,
        "elapsed_seconds": elapsed,
    }


def extract_non_dominated_2d(
    ws: np.ndarray, gm: np.ndarray
) -> np.ndarray:
    """
    Extrai os índices dos pontos não dominados para:
        minimizar W_s  e  maximizar GM
    de forma vetorizada em O(M log M).
    """
    if len(ws) == 0:
        return np.array([], dtype=int)

    # Ordena por W_s crescente e, em caso de empate, GM decrescente
    order = np.lexsort((-gm, ws))
    gm_sorted = gm[order]
    ws_sorted = ws[order]

    # Um ponto é estritamente não dominado se seu GM supera estritamente
    # o máximo GM acumulado de todos os pontos anteriores (com W_s menor ou igual)
    cum_max_gm = np.maximum.accumulate(gm_sorted)
    is_nd = np.empty(len(order), dtype=bool)
    is_nd[0] = True
    is_nd[1:] = gm_sorted[1:] > cum_max_gm[:-1]

    # Trata eventuais duplicatas exatas mantendo apenas a primeira
    dup = np.zeros(len(order), dtype=bool)
    dup[1:] = (ws_sorted[1:] == ws_sorted[:-1]) & (gm_sorted[1:] == gm_sorted[:-1])
    is_nd &= ~dup

    return order[is_nd]


def run_set_based_design(
    params: BargeParameters = BargeParameters(),
    grid_shape: Tuple[int, int, int, int] = (36, 36, 36, 36),
) -> Dict[str, object]:
    """
    Tarefa 6 — Abordagem Set-Based Design (grade 4D totalmente vetorizada em NumPy,
    sem laços for em Python puro).

    Por padrão, grid_shape = (36, 36, 36, 36) gera 1.679.616 combinações (> 10^6),
    com intervalos bem escolhidos ao redor da região factível do caso base.
    """
    nL, nB, nD, nT = grid_shape
    total_points = int(nL * nB * nD * nT)
    assert total_points >= 1_000_000, "A grade SBD deve conter ao menos 10^6 pontos."

    # Intervalos bem escolhidos ao redor da região factível do caso base
    # (fisicamente, B <= 10 m é infactível e L >= 5*B > 50 m; deixamos pequena margem)
    L_vec = np.linspace(48.0, params.L_max, nL, dtype=np.float64)
    B_vec = np.linspace(10.0, params.B_max, nB, dtype=np.float64)
    D_vec = np.linspace(2.7, 3.9, nD, dtype=np.float64)
    T_vec = np.linspace(1.9, params.T_max, nT, dtype=np.float64)

    t0 = time.perf_counter()

    # Broadcasting 4D vetorizado (evita copiar todas as 4 coordenadas antes de filtrar)
    L4 = L_vec[:, None, None, None]
    B4 = B_vec[None, :, None, None]
    D4 = D_vec[None, None, :, None]
    T4 = T_vec[None, None, None, :]

    res = evaluate_barge_vectorized(L4, B4, D4, T4, params)
    mask = res["feasible_mask"]

    # Extração vetorizada das coordenadas e objetivos factíveis
    idx_L, idx_B, idx_D, idx_T = np.nonzero(mask)
    feas_L = L_vec[idx_L]
    feas_B = B_vec[idx_B]
    feas_D = D_vec[idx_D]
    feas_T = T_vec[idx_T]
    # W_s não depende de T (dim 3 == 1) e delta não depende de D (dim 2 == 1)
    feas_ws = res["W_s"][idx_L, idx_B, idx_D, 0]
    feas_gm = res["GM"][mask]
    feas_wb = res["W_b"][mask]
    feas_kg = res["KG"][mask]
    feas_delta = res["delta"][idx_L, idx_B, 0, idx_T]

    # Fronteira de Pareto discreta (não dominados)
    nd_idx = extract_non_dominated_2d(feas_ws, feas_gm)

    elapsed = time.perf_counter() - t0

    return {
        "grid_shape": grid_shape,
        "total_points": total_points,
        "ranges": {
            "L": (float(L_vec[0]), float(L_vec[-1])),
            "B": (float(B_vec[0]), float(B_vec[-1])),
            "D": (float(D_vec[0]), float(D_vec[-1])),
            "T": (float(T_vec[0]), float(T_vec[-1])),
        },
        "n_feasible": int(len(feas_ws)),
        "n_non_dominated": int(len(nd_idx)),
        "elapsed_seconds": float(elapsed),
        "feasible": {
            "L": feas_L,
            "B": feas_B,
            "D": feas_D,
            "T": feas_T,
            "W_s": feas_ws,
            "GM": feas_gm,
            "W_b": feas_wb,
            "KG": feas_kg,
            "delta": feas_delta,
        },
        "pareto": {
            "L": feas_L[nd_idx],
            "B": feas_B[nd_idx],
            "D": feas_D[nd_idx],
            "T": feas_T[nd_idx],
            "W_s": feas_ws[nd_idx],
            "GM": feas_gm[nd_idx],
            "W_b": feas_wb[nd_idx],
            "KG": feas_kg[nd_idx],
            "delta": feas_delta[nd_idx],
        },
    }
