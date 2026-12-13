"""
Script principal — Etapa 2: Otimização Multiobjetivo de Barcaça de Convés
(Hidrovia Tietê–Paraná).

Executa todas as 7 tarefas em sequência, imprime os resultados no terminal,
gera os gráficos em alta resolução (.pdf e .png) em outputs/figures/ e exporta
as tabelas numéricas (.csv) e o relatório técnico (summary_report.md) em
outputs/results/.
"""

from __future__ import annotations

import os
from pathlib import Path

# Garante diretório gravável para cache de fontes do Matplotlib quando executado em sandbox
os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib_cache")

from analysis import (
    analyze_regimes_and_slopes,
    configure_matplotlib_style,
    export_all_results,
    format_active_set,
    identify_knee_point,
    plot_knee_recommendation,
    plot_pareto_comparison,
    plot_regimes_and_variables,
    plot_sensitivity_analysis,
    plot_set_based_design,
)
from model import BargeParameters, validate_check_point
from optimization import (
    run_set_based_design,
    solve_epsilon_constraint,
    solve_weighted_sum,
)


def _print_header(title: str) -> None:
    line = "=" * 78
    print(f"\n{line}\n{title}\n{line}")


def main() -> None:
    base_dir = Path(__file__).resolve().parent
    fig_dir = base_dir / "outputs" / "figures"
    res_dir = base_dir / "outputs" / "results"
    fig_dir.mkdir(parents=True, exist_ok=True)
    res_dir.mkdir(parents=True, exist_ok=True)

    chosen_font = configure_matplotlib_style()
    params = BargeParameters()

    print(f"Fonte configurada para os gráficos: {chosen_font}")

    # =========================================================================
    # TAREFA 1 — VALIDAÇÃO DO MODELO
    # =========================================================================
    _print_header("TAREFA 1 — VALIDAÇÃO DO MODELO (x_check = [55.0, 11.0, 3.1, 2.4])")
    validation = validate_check_point(params)
    ev = validation["evaluation"]
    print(
        f"Resultados em x_check:\n"
        f"  Delta = {ev['delta']:.3f} t | W_s = {ev['W_s']:.3f} t | W_b = {ev['W_b']:.3f} t | h_b = {ev['h_b']:.4f} m\n"
        f"  KG_s  = {ev['KG_s']:.4f} m | KG_b = {ev['KG_b']:.4f} m | KG_c = {ev['KG_c']:.4f} m | KG = {ev['KG']:.4f} m\n"
        f"  KB    = {ev['KB']:.4f} m | BM   = {ev['BM']:.4f} m | GM   = {ev['GM']:.4f} m\n"
        f"  Verificações assert: APROVADAS (erro máx. Jacobiana = {validation['max_jacobian_error']:.2e})\n"
    )
    print(f"{'Restrição':<10} {'Valor g_i(x)':>14}  {'Situação':<20} Descrição")
    print("-" * 78)
    for row in validation["constraints_table"]:
        print(
            f"{row['restricao']:<10} {row['valor']:>14.5f}  {row['status']:<20} {row['descricao']}"
        )

    # =========================================================================
    # TAREFAS 2 E 3 — ÓTIMOS MONO-OBJETIVO E FRONTEIRA DE PARETO
    # =========================================================================
    _print_header("TAREFA 2 — ÓTIMOS MONO-OBJETIVO (SLSQP + MULTI-START)")
    eps_base = solve_epsilon_constraint(
        params,
        n_points=81,
        n_starts_extremes=40,
        seed=42,
    )
    assert eps_base["feasible"], "Caso base deveria ser factível."

    for label, sol in [("min W_s", eps_base["sol_min_ws"]), ("max GM", eps_base["sol_max_gm"])]:
        print(
            f"[{label}] ({sol['n_converged_feasible']}/{sol['n_starts']} partidas convergiram factíveis)\n"
            f"  L = {sol['L']:.4f} m | B = {sol['B']:.4f} m | D = {sol['D']:.4f} m | T = {sol['T']:.4f} m\n"
            f"  Delta = {sol['delta']:.2f} t | W_s = {sol['W_s']:.3f} t | W_b = {sol['W_b']:.2f} t | h_b = {sol['h_b']:.4f} m\n"
            f"  KG = {sol['KG']:.4f} m | KB = {sol['KB']:.4f} m | BM = {sol['BM']:.4f} m | GM = {sol['GM']:.4f} m\n"
            f"  Restrições ativas: {format_active_set(sol['active_constraints'])}\n"
        )

    _print_header("TAREFA 3 — FRONTEIRA DE PARETO (EPSILON-CONSTRAINT vs. SOMA PONDERADA)")
    ws_base = solve_weighted_sum(
        params,
        eps_base["sol_min_ws"],
        eps_base["sol_max_gm"],
        n_weights=21,
        seed=99,
    )
    print(
        f"Epsilon-constraint: {len(eps_base['points'])} pontos gerados em {eps_base['elapsed_seconds']:.3f} s.\n"
        f"Soma ponderada    : {len(ws_base['points'])} pesos uniformes w in [0, 1] em {ws_base['elapsed_seconds']:.3f} s."
    )

    # =========================================================================
    # TAREFA 4 — REGIMES DE RESTRIÇÕES ATIVAS E INCLINAÇÃO dW_s/dGM
    # =========================================================================
    _print_header("TAREFA 4 — REGIMES DE RESTRIÇÕES ATIVAS E INCLINAÇÃO MARGINAL")
    regime_analysis = analyze_regimes_and_slopes(eps_base["points"])
    print(
        f"{'Regime':<8} {'Intervalo GM (m)':<22} {'Restrições Ativas':<20} "
        f"{'dW_s/dGM médio':>15} {'dW_s/dGM sec.':>15}"
    )
    print("-" * 84)
    for r in regime_analysis["regimes_summary"]:
        gm_span = f"[{r['gm_min']:.4f}, {r['gm_max']:.4f}]"
        print(
            f"{r['regime_id']:<8} {gm_span:<22} {r['active_constraints_str']:<20} "
            f"{r['slope_mean']:>12.2f} t/m {r['slope_secant']:>12.2f} t/m"
        )

    print("\nTransições detectadas:")
    for td in regime_analysis["transition_details"]:
        print(
            f"  Regime {td['from_regime']} -> Regime {td['to_regime']} em GM ≈ {td['gm_mid']:.4f} m "
            f"(sai: {format_active_set(td['leaving_constraints'])}, "
            f"entra: {format_active_set(td['entering_constraints'])})"
        )

    # =========================================================================
    # TAREFA 5 — ANÁLISE DE SENSIBILIDADE (5 CENÁRIOS)
    # =========================================================================
    _print_header("TAREFA 5 — ANÁLISE DE SENSIBILIDADE")
    scenario_specs = [
        ("seca", "1. Seca ($T_{\\max} = 2.40$ m)", "$T_{\\max} = 2.40$ m", params.with_updates(T_max=2.40)),
        ("eclusa_estreita", "2. Eclusa mais estreita ($B_{\\max} = 10.0$ m)", "$B_{\\max} = 10.0$ m", params.with_updates(B_max=10.0)),
        ("lastro_maior", "3. Tanques de lastro maiores ($\\varphi_b = 0.25$)", "$\\varphi_b = 0.25$", params.with_updates(phi_b=0.25)),
        ("carga_pesada", "4. Carga +10% mais pesada ($W_c = 1100$ t)", "$W_c = 1100$ t", params.with_updates(W_c=1100.0)),
        ("cg_mais_alto", "5. CG da carga +0.3 m ($h_c = 3.5$ m)", "$h_c = 3.5$ m", params.with_updates(h_c=3.5)),
    ]

    sensitivity_results = []
    for key, title, short_label, sp in scenario_specs:
        res = solve_epsilon_constraint(sp, n_points=61, n_starts_extremes=35, seed=42)
        sensitivity_results.append(
            {
                "key": key,
                "title": title,
                "short_label": short_label,
                "params": sp,
                "result": res,
            }
        )
        if res["feasible"]:
            p0, p1 = res["sol_min_ws"], res["sol_max_gm"]
            print(
                f"  {key:<16} | FACTÍVEL   | W_s = [{p0['W_s']:.2f}, {p1['W_s']:.2f}] t | "
                f"GM = [{p0['GM']:.4f}, {p1['GM']:.4f}] m ({res['elapsed_seconds']:.2f} s)"
            )
        else:
            rel = res["feasibility_report"].get("relaxed_max_gm")
            extra = (
                f"max GM relaxando g5 = {rel['GM']:.4f} m (< 0.30 m)"
                if rel is not None
                else ""
            )
            print(
                f"  {key:<16} | INFACTÍVEL | Nenhuma solução satisfaz g1..g9 | {extra}"
            )

    # =========================================================================
    # TAREFA 6 — SET-BASED DESIGN (GRADE 4D VETORIZADA)
    # =========================================================================
    _print_header("TAREFA 6 — SET-BASED DESIGN (GRADE 4D VETORIZADA)")
    sbd_result = run_set_based_design(params, grid_shape=(36, 36, 36, 36))
    print(
        f"Grade 4D          : {sbd_result['grid_shape']} = {sbd_result['total_points']:,} combinações\n"
        f"Projetos factíveis: {sbd_result['n_feasible']:,} "
        f"({100.0 * sbd_result['n_feasible'] / sbd_result['total_points']:.2f}%)\n"
        f"Não dominados     : {sbd_result['n_non_dominated']} pontos na fronteira discreta\n"
        f"Tempo SBD         : {sbd_result['elapsed_seconds']:.4f} s\n"
        f"Tempo eps-const.  : {eps_base['elapsed_seconds']:.4f} s\n"
        f"Faixa SBD Pareto  : W_s = [{sbd_result['pareto']['W_s'].min():.2f}, {sbd_result['pareto']['W_s'].max():.2f}] t | "
        f"GM = [{sbd_result['pareto']['GM'].min():.4f}, {sbd_result['pareto']['GM'].max():.4f}] m"
    )

    # =========================================================================
    # TAREFA 7 — DADOS PARA RECOMENDAÇÃO AO ARMADOR (JOELHO / B = B_max)
    # =========================================================================
    _print_header("TAREFA 7 — FICHA TÉCNICA DO PROJETO RECOMENDADO AO ARMADOR")
    knee_info = identify_knee_point(eps_base["points"], regime_analysis, params)
    rec = knee_info["recommended"]
    print(f"Critério: {knee_info['selection_source']}")
    print(
        f"Salto de custo marginal: {knee_info['slope_before_knee']:.2f} t/m -> "
        f"{knee_info['slope_after_knee']:.2f} t/m ({knee_info['slope_jump_ratio']:.1f}x)\n"
    )
    print(
        f"  Comprimento (L)        : {rec['L']:.4f} m\n"
        f"  Boca (B)               : {rec['B']:.4f} m\n"
        f"  Pontal (D)             : {rec['D']:.4f} m\n"
        f"  Calado (T)             : {rec['T']:.4f} m\n"
        f"  Borda-livre (f = D - T): {rec['freeboard']:.4f} m\n"
        f"  Razões L/D e L/B       : L/D = {rec['L_over_D']:.3f} | L/B = {rec['L_over_B']:.3f}\n"
        f"  Deslocamento (Delta)   : {rec['delta']:.2f} t\n"
        f"  Peso de aço (W_s)      : {rec['W_s']:.3f} t\n"
        f"  Peso de lastro (W_b)   : {rec['W_b']:.2f} t\n"
        f"  Altura de lastro (h_b) : {rec['h_b']:.4f} m\n"
        f"  Centro de gravidade KG : {rec['KG']:.4f} m (KB = {rec['KB']:.4f} m, BM = {rec['BM']:.4f} m)\n"
        f"  Altura metacêntrica GM : {rec['GM']:.4f} m\n"
        f"  Restrições ativas      : {format_active_set(rec['active_constraints'])}"
    )

    # =========================================================================
    # GERAÇÃO DOS GRÁFICOS E EXPORTAÇÃO DOS RESULTADOS
    # =========================================================================
    _print_header("GERAÇÃO DE GRÁFICOS E EXPORTAÇÃO DE RESULTADOS")
    fig_files = []
    fig_files.append(plot_pareto_comparison(eps_base, ws_base, knee_info, fig_dir))
    fig_files.append(plot_regimes_and_variables(eps_base["points"], regime_analysis, params, fig_dir))
    p_panel, p_overlay = plot_sensitivity_analysis(eps_base, sensitivity_results, fig_dir)
    fig_files.extend([p_panel, p_overlay])
    fig_files.append(plot_set_based_design(sbd_result, eps_base, fig_dir))
    fig_files.append(plot_knee_recommendation(eps_base["points"], regime_analysis, knee_info, fig_dir))

    report_path = export_all_results(
        res_dir,
        validation,
        eps_base,
        ws_base,
        regime_analysis,
        sensitivity_results,
        sbd_result,
        knee_info,
        params,
    )

    print("Figuras salvas em outputs/figures/:")
    for pdf_p, png_p in fig_files:
        print(f"  - {pdf_p.name} / {png_p.name}")
    print(f"Resultados e relatório salvos em: {res_dir}")
    print(f"Relatório principal: {report_path}")


if __name__ == "__main__":
    main()
