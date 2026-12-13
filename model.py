"""
Modelo físico-matemático de síntese de uma barcaça de convés
(Hidrovia Tietê–Paraná) para otimização multiobjetivo.

Variáveis de projeto:
    x = [L, B, D, T] (em metros)
    L : comprimento total (m)
    B : boca (m)
    D : pontal (m)
    T : calado (m)
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Dict, List, Tuple

import numpy as np


# Nomes curtos e descrições legíveis das 9 restrições g_i(x) >= 0
CONSTRAINT_NAMES: Tuple[str, ...] = (
    "g1",
    "g2",
    "g3",
    "g4",
    "g5",
    "g6",
    "g7",
    "g8",
    "g9",
)

CONSTRAINT_DESCRIPTIONS: Dict[str, str] = {
    "g1": "Calado máximo (T_max - T >= 0)",
    "g2": "Boca máxima (B_max - B >= 0)",
    "g3": "Comprimento máximo (L_max - L >= 0)",
    "g4": "Borda-livre mínima ((D - T) - f_min >= 0)",
    "g5": "Estabilidade inicial mínima (GM - GM_min >= 0)",
    "g6": "Lastro não negativo (W_b >= 0)",
    "g7": "Capacidade dos tanques de lastro (phi_b*L*B*D - W_b/rho >= 0)",
    "g8": "Esbeltez longitudinal máxima ((L/D)_max - L/D >= 0)",
    "g9": "Razão comprimento/boca mínima (L/B - (L/B)_min >= 0)",
}

CONSTRAINT_SHORT_LABELS: Dict[str, str] = {
    "g1": "g1 (T <= T_max)",
    "g2": "g2 (B <= B_max)",
    "g3": "g3 (L <= L_max)",
    "g4": "g4 (f >= f_min)",
    "g5": "g5 (GM >= GM_min)",
    "g6": "g6 (W_b >= 0)",
    "g7": "g7 (Lastro <= cap.)",
    "g8": "g8 (L/D <= 18)",
    "g9": "g9 (L/B >= 5)",
}


@dataclass(frozen=True)
class BargeParameters:
    """Parâmetros padrão da barcaça de convés na Hidrovia Tietê–Paraná."""

    W_c: float = 1000.0         # Peso da carga no convés (t)
    h_c: float = 3.2            # Altura do CG da carga acima do convés (m)
    T_max: float = 2.80         # Calado máximo (m)
    B_max: float = 11.0         # Boca máxima das eclusas (m)
    L_max: float = 60.0         # Comprimento máximo (m)
    rho: float = 1.000          # Massa específica da água doce (t/m³)
    f_min: float = 0.60         # Borda-livre mínima (m)
    GM_min: float = 0.30        # Altura metacêntrica mínima (m)
    LD_max: float = 18.0        # Razão máxima L/D (-)
    LB_min: float = 5.0         # Razão mínima L/B (-)
    phi_b: float = 0.15         # Fração de volume disponível para lastro (-)
    c_s: float = 0.12           # Peso específico estrutural de aço (t/m²)

    def with_updates(self, **kwargs: float) -> "BargeParameters":
        """Retorna uma nova instância alterando os parâmetros informados."""
        return replace(self, **kwargs)


def evaluate_barge(
    x: np.ndarray | Tuple[float, float, float, float] | List[float],
    params: BargeParameters = BargeParameters(),
) -> Dict[str, float | np.ndarray]:
    """
    Avalia o modelo físico e todas as 9 restrições para um projeto x = [L, B, D, T].

    Retorna dicionário contendo variáveis geométricas, pesos, centros de gravidade,
    estabilidade inicial e vetor de restrições g (g_i >= 0).
    """
    L, B, D, T = [float(v) for v in x]

    # Deslocamento (t)
    delta = params.rho * L * B * T

    # Área estrutural equivalente e peso de aço (t)
    area_s = 2.0 * L * B + 2.0 * D * (L + B)
    W_s = params.c_s * area_s

    # Peso de lastro necessário (t) e altura equivalente da camada (m)
    W_b = delta - W_s - params.W_c
    h_b = W_b / (params.rho * L * B)

    # Centros de gravidade verticais (m)
    KG_s = (L * B * D + D * (L + B) * D) / area_s
    KG_b = h_b / 2.0
    KG_c = D + params.h_c
    KG = (W_s * KG_s + W_b * KG_b + params.W_c * KG_c) / delta

    # Estabilidade inicial (m)
    KB = T / 2.0
    BM = (B ** 2) / (12.0 * T)
    GM = KB + BM - KG

    # Vetor de restrições na forma g_i(x) >= 0
    g = np.array(
        [
            params.T_max - T,                                  # g1
            params.B_max - B,                                  # g2
            params.L_max - L,                                  # g3
            (D - T) - params.f_min,                            # g4
            GM - params.GM_min,                                # g5
            W_b,                                               # g6
            params.phi_b * L * B * D - W_b / params.rho,       # g7
            params.LD_max - (L / D),                           # g8
            (L / B) - params.LB_min,                           # g9
        ],
        dtype=float,
    )

    return {
        "L": L,
        "B": B,
        "D": D,
        "T": T,
        "delta": delta,
        "W_s": W_s,
        "W_b": W_b,
        "h_b": h_b,
        "KG_s": KG_s,
        "KG_b": KG_b,
        "KG_c": KG_c,
        "KG": KG,
        "KB": KB,
        "BM": BM,
        "GM": GM,
        "freeboard": D - T,
        "L_over_D": L / D,
        "L_over_B": L / B,
        "g": g,
    }


def objective_steel_weight(
    x: np.ndarray, params: BargeParameters = BargeParameters()
) -> float:
    """Peso de aço W_s(x) em toneladas."""
    L, B, D, _ = x
    return float(params.c_s * (2.0 * L * B + 2.0 * D * (L + B)))


def grad_steel_weight(
    x: np.ndarray, params: BargeParameters = BargeParameters()
) -> np.ndarray:
    """Gradiente analítico de W_s(x) em relação a [L, B, D, T]."""
    L, B, D, _ = x
    c = params.c_s
    return np.array(
        [
            c * (2.0 * B + 2.0 * D),
            c * (2.0 * L + 2.0 * D),
            c * (2.0 * (L + B)),
            0.0,
        ],
        dtype=float,
    )


def evaluate_gm_and_grad(
    x: np.ndarray, params: BargeParameters = BargeParameters()
) -> Tuple[float, np.ndarray]:
    """
    Calcula GM(x) e seu gradiente analítico exato em relação a [L, B, D, T].

    Simplificação algébrica verificada:
        KG_s = [L*B*D + D^2*(L+B)] / [2*L*B + 2*D*(L+B)] = D / 2.
    """
    L, B, D, T = [float(v) for v in x]
    rho = params.rho
    c = params.c_s
    W_c = params.W_c
    h_c = params.h_c

    LB = L * B
    delta = rho * LB * T
    W_s = c * (2.0 * LB + 2.0 * D * (L + B))
    W_b = delta - W_s - W_c

    # Derivadas parciais de delta e W_s
    d_delta = np.array([rho * B * T, rho * L * T, 0.0, rho * LB], dtype=float)
    d_Ws = grad_steel_weight(x, params)
    d_Wb = d_delta - d_Ws

    # Termos de momento vertical M = W_s*(D/2) + W_b^2/(2*rho*L*B) + W_c*(D + h_c)
    inv_2rhoLB = 1.0 / (2.0 * rho * LB)
    M_s = 0.5 * D * W_s
    M_b = (W_b ** 2) * inv_2rhoLB
    M_c = W_c * (D + h_c)
    M = M_s + M_b + M_c

    # Gradiente de M_s
    d_Ms = 0.5 * D * d_Ws
    d_Ms[2] += 0.5 * W_s

    # Gradiente de M_b = W_b^2 / (2 * rho * L * B)
    d_Mb = (W_b / (rho * LB)) * d_Wb
    d_Mb[0] -= M_b / L
    d_Mb[1] -= M_b / B

    # Gradiente de M_c
    d_Mc = np.array([0.0, 0.0, W_c, 0.0], dtype=float)

    d_M = d_Ms + d_Mb + d_Mc

    KG = M / delta
    d_KG = (d_M * delta - M * d_delta) / (delta ** 2)

    KB = 0.5 * T
    d_KB = np.array([0.0, 0.0, 0.0, 0.5], dtype=float)

    BM = (B ** 2) / (12.0 * T)
    d_BM = np.array(
        [
            0.0,
            B / (6.0 * T),
            0.0,
            -(B ** 2) / (12.0 * (T ** 2)),
        ],
        dtype=float,
    )

    GM = KB + BM - KG
    d_GM = d_KB + d_BM - d_KG
    return float(GM), d_GM


def evaluate_constraints(
    x: np.ndarray, params: BargeParameters = BargeParameters()
) -> np.ndarray:
    """Retorna o vetor das 9 restrições g_i(x) >= 0."""
    return evaluate_barge(x, params)["g"]


def jacobian_constraints(
    x: np.ndarray, params: BargeParameters = BargeParameters()
) -> np.ndarray:
    """Retorna a matriz Jacobiana (9 x 4) analítica das restrições g(x)."""
    L, B, D, T = [float(v) for v in x]
    rho = params.rho
    phi_b = params.phi_b

    _, d_GM = evaluate_gm_and_grad(x, params)
    d_delta = np.array([rho * B * T, rho * L * T, 0.0, rho * L * B], dtype=float)
    d_Ws = grad_steel_weight(x, params)
    d_Wb = d_delta - d_Ws

    # g7 = phi_b * L * B * D - W_b / rho
    d_cap = np.array(
        [phi_b * B * D, phi_b * L * D, phi_b * L * B, 0.0],
        dtype=float,
    )
    d_g7 = d_cap - d_Wb / rho

    J = np.zeros((9, 4), dtype=float)
    J[0] = [0.0, 0.0, 0.0, -1.0]                     # g1 = T_max - T
    J[1] = [0.0, -1.0, 0.0, 0.0]                     # g2 = B_max - B
    J[2] = [-1.0, 0.0, 0.0, 0.0]                     # g3 = L_max - L
    J[3] = [0.0, 0.0, 1.0, -1.0]                     # g4 = D - T - f_min
    J[4] = d_GM                                      # g5 = GM - GM_min
    J[5] = d_Wb                                      # g6 = W_b
    J[6] = d_g7                                      # g7 = phi_b*L*B*D - W_b/rho
    J[7] = [-1.0 / D, 0.0, L / (D ** 2), 0.0]        # g8 = LD_max - L/D
    J[8] = [1.0 / B, -L / (B ** 2), 0.0, 0.0]        # g9 = L/B - LB_min
    return J


def get_active_constraints(
    g: np.ndarray, tol: float = 1e-4
) -> Tuple[str, ...]:
    """Identifica as restrições ativas (|g_i(x)| < tol)."""
    return tuple(
        name for name, val in zip(CONSTRAINT_NAMES, g) if abs(float(val)) < tol
    )


def is_feasible(g: np.ndarray, tol: float = 1e-6) -> bool:
    """Verifica se todas as 9 restrições são satisfeitas dentro da tolerância."""
    return bool(np.all(g >= -tol))


def evaluate_barge_vectorized(
    L: np.ndarray,
    B: np.ndarray,
    D: np.ndarray,
    T: np.ndarray,
    params: BargeParameters = BargeParameters(),
) -> Dict[str, np.ndarray]:
    """
    Avaliação totalmente vetorizada em NumPy (sem laços Python) para a abordagem
    Set-Based Design. Aceita arrays 1D ou N-D compatíveis por broadcasting.
    """
    rho = params.rho
    LB = L * B
    delta = rho * LB * T
    area_s = 2.0 * LB + 2.0 * D * (L + B)
    W_s = params.c_s * area_s
    W_b = delta - W_s - params.W_c
    h_b = W_b / (rho * LB)

    KG_s = (LB * D + D * (L + B) * D) / area_s
    KG_b = 0.5 * h_b
    KG_c = D + params.h_c
    KG = (W_s * KG_s + W_b * KG_b + params.W_c * KG_c) / delta

    KB = 0.5 * T
    BM = (B * B) / (12.0 * T)
    GM = KB + BM - KG

    feasible_mask = (
        (params.T_max - T >= 0.0)
        & (params.B_max - B >= 0.0)
        & (params.L_max - L >= 0.0)
        & ((D - T) - params.f_min >= 0.0)
        & (GM - params.GM_min >= 0.0)
        & (W_b >= 0.0)
        & (params.phi_b * LB * D - W_b / rho >= 0.0)
        & (params.LD_max - (L / D) >= 0.0)
        & ((L / B) - params.LB_min >= 0.0)
    )

    return {
        "delta": delta,
        "W_s": W_s,
        "W_b": W_b,
        "h_b": h_b,
        "KG": KG,
        "GM": GM,
        "feasible_mask": feasible_mask,
    }


def validate_check_point(
    params: BargeParameters = BargeParameters(),
    active_tol: float = 1e-4,
) -> Dict[str, object]:
    """
    Tarefa 1 — Valida o modelo no ponto x_check = [55.0, 11.0, 3.1, 2.4]
    com verificações via assert e retorna resumo completo das 9 restrições.
    """
    x_check = np.array([55.0, 11.0, 3.1, 2.4], dtype=float)
    res = evaluate_barge(x_check, params)

    # Validação via assert com tolerância adequada aos valores arredondados do enunciado
    assert np.isclose(res["W_s"], 194.3, atol=0.05), f"W_s incorreto: {res['W_s']}"
    assert np.isclose(res["W_b"], 257.7, atol=0.05), f"W_b incorreto: {res['W_b']}"
    assert np.isclose(res["KG"], 4.584, atol=0.001), f"KG incorreto: {res['KG']}"
    assert np.isclose(res["GM"], 0.817, atol=0.001), f"GM incorreto: {res['GM']}"

    # Verificação numérica adicional dos gradientes analíticos contra diferenças finitas
    eps_fd = 1e-7
    J_ana = jacobian_constraints(x_check, params)
    J_num = np.zeros_like(J_ana)
    for j in range(4):
        dx = np.zeros(4)
        dx[j] = eps_fd
        J_num[:, j] = (
            evaluate_constraints(x_check + dx, params)
            - evaluate_constraints(x_check - dx, params)
        ) / (2.0 * eps_fd)
    max_jac_err = float(np.max(np.abs(J_ana - J_num)))
    assert max_jac_err < 1e-6, f"Erro na Jacobiana analítica: {max_jac_err}"

    g = res["g"]
    constraints_table = []
    for name, val in zip(CONSTRAINT_NAMES, g):
        v = float(val)
        if v < -active_tol:
            status = "Violada"
        elif abs(v) < active_tol:
            status = "No limite (ativa)"
        else:
            status = "Com folga"
        constraints_table.append(
            {
                "restricao": name,
                "descricao": CONSTRAINT_DESCRIPTIONS[name],
                "valor": v,
                "status": status,
            }
        )

    return {
        "x_check": x_check,
        "evaluation": res,
        "constraints_table": constraints_table,
        "active_constraints": get_active_constraints(g, tol=active_tol),
        "max_jacobian_error": max_jac_err,
    }
