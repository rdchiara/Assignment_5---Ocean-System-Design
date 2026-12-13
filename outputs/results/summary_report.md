# Relatório Técnico — Otimização Multiobjetivo de Barcaça de Convés (Hidrovia Tietê–Paraná)

## 1. Validação do Modelo (`x_check = [55.0, 11.0, 3.1, 2.4]`)

- **Deslocamento ($\Delta$)**: 1452.000 t
- **Peso de aço ($W_s$)**: 194.304 t (referência: 194.3 t) — **OK**
- **Peso de lastro ($W_b$)**: 257.696 t (referência: 257.7 t) — **OK**
- **Centro de gravidade ($KG$)**: 4.5841 m (referência: 4.584 m) — **OK**
- **Altura metacêntrica ($GM$)**: 0.8173 m (referência: 0.817 m) — **OK**
- **Erro máximo da Jacobiana analítica vs. diferenças finitas**: `9.99e-07`

| Restrição | Descrição | Valor $g_i(x)$ | Situação |
| :--- | :--- | ---: | :--- |
| `g1` | Calado máximo (T_max - T >= 0) | 0.40000 | Com folga |
| `g2` | Boca máxima (B_max - B >= 0) | 0.00000 | No limite (ativa) |
| `g3` | Comprimento máximo (L_max - L >= 0) | 5.00000 | Com folga |
| `g4` | Borda-livre mínima ((D - T) - f_min >= 0) | 0.10000 | Com folga |
| `g5` | Estabilidade inicial mínima (GM - GM_min >= 0) | 0.51733 | Com folga |
| `g6` | Lastro não negativo (W_b >= 0) | 257.69600 | Com folga |
| `g7` | Capacidade dos tanques de lastro (phi_b*L*B*D - W_b/rho >= 0) | 23.62900 | Com folga |
| `g8` | Esbeltez longitudinal máxima ((L/D)_max - L/D >= 0) | 0.25806 | Com folga |
| `g9` | Razão comprimento/boca mínima (L/B - (L/B)_min >= 0) | 0.00000 | No limite (ativa) |

## 2. Ótimos Mono-Objetivo (SLSQP + Multi-start)

| Problema | $L$ (m) | $B$ (m) | $D$ (m) | $T$ (m) | $\Delta$ (t) | $W_s$ (t) | $W_b$ (t) | $KG$ (m) | $GM$ (m) | Restrições Ativas |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| $\min W_s$ | 53.040 | 10.608 | 2.947 | 2.347 | 1320.4 | **180.05** | 140.3 | 4.869 | 0.3000 | `{g4, g5, g8, g9}` |
| $\max GM$ | 60.000 | 11.000 | 3.333 | 2.341 | 1545.2 | 215.20 | 330.0 | 4.514 | **0.9638** | `{g2, g3, g7, g8}` |

## 3. Fronteira de Pareto: $\varepsilon$-constraint vs. Soma Ponderada

- **$\varepsilon$-constraint**: 81 pontos uniformemente espaçados em $GM \in [0.3000, 0.9638]$ m (tempo: 0.80 s), cobrindo de forma contínua todos os regimes de restrições ativas.
- **Soma ponderada**: 21 pesos uniformes $w \in [0, 1]$ (tempo: 0.69 s). Por conta da estrutura quase linear por trechos e da forte quina em $B = B_{\max}$, a soma ponderada concentra a maioria dos pesos nos extremos e no joelho, deixando grandes lacunas nos trechos intermediários.

## 4. Regimes de Restrições Ativas e Inclinação Marginal ($dW_s/dGM$)

| Regime | Intervalo de $GM$ (m) | Intervalo de $W_s$ (t) | Restrições Ativas | $dW_s/dGM$ médio (t/m) | $dW_s/dGM$ secante (t/m) |
| :---: | :---: | :---: | :--- | ---: | ---: |
| 1 | [0.3000, 0.8062] | [180.05, 191.81] | `{g4, g8, g9}` | 23.23 | 23.23 |
| 2 | [0.8145, 0.8643] | [192.02, 193.55] | `{g7, g8, g9}` | 30.82 | 30.82 |
| 3 | [0.8726, 0.9638] | [195.01, 215.20] | `{g2, g7, g8}` | 221.29 | 221.24 |

### Interpretação Física das Transições

- **Regime 1 (`{g4, g8, g9}`)**: O casco cresce de forma homotética respeitando a borda-livre mínima ($g_4$), a esbeltez máxima $L/D = 18$ ($g_8$) e $L/B = 5$ ($g_9$). O aumento de boca $B$ amplia $BM = B^2/(12T)$ e o lastro $W_b$ reduz $KG$, gerando ganho de estabilidade com baixo custo estrutural.
- **Regime 2 (`{g7, g8, g9}`)**: Os tanques de lastro atingem sua capacidade máxima ($g_7$ ativa). A borda-livre passa a ter folga ($g_4$ inativa), pois $T$ deixa de acompanhar $D - f_{\min}$; a boca ainda cresce até o limite da eclusa.
- **Regime 3 (`{g2, g7, g8}`)**: A boca atinge o limite das eclusas ($B = B_{\max} = 11.0$ m, $g_2$ ativa) e $L/B > 5$ ($g_9$ inativa). Sem poder aumentar $B$, o único mecanismo restante para elevar $GM$ é alongar $L$ (até $60$ m) e elevar $D = L/18$ para ganhar volume de lastro, fazendo o custo marginal $dW_s/dGM$ saltar drasticamente.

## 5. Análise de Sensibilidade

| Cenário | Factível | $W_{s,\min}$ (t) | $W_{s,\max}$ (t) | $GM_{\min}$ (m) | $GM_{\max}$ (m) | $\Delta W_{s,\min}$ (t) | $\Delta GM_{\max}$ (m) | Observação |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| Caso Base | Sim | 180.049 | 215.200 | 0.3000 | 0.9638 | 0.000 | 0.0000 | Referência |
| 1. Seca ($T_{\max} = 2.40$ m) | Sim | 180.049 | 215.200 | 0.3000 | 0.9638 | +0.000 | +0.0000 | Extremos iguais; impacto local até +1.86 t na região do joelho (g1 ativa) |
| 2. Eclusa mais estreita ($B_{\max} = 10.0$ m) | Não | - | - | - | - | - | - | Infactível: max GM relaxando g5 = -0.0444 m (< 0.30 m) |
| 3. Tanques de lastro maiores ($\varphi_b = 0.25$) | Sim | 180.049 | 215.200 | 0.3000 | 1.0732 | -0.000 | +0.1093 | Fronteira contínua gerada |
| 4. Carga +10% mais pesada ($W_c = 1100$ t) | Sim | 189.453 | 215.200 | 0.3000 | 0.6550 | +9.403 | -0.3088 | Fronteira contínua gerada |
| 5. CG da carga +0.3 m ($h_c = 3.5$ m) | Sim | 184.883 | 215.200 | 0.3000 | 0.7697 | +4.834 | -0.1941 | Fronteira contínua gerada |

## 6. Abordagem Set-Based Design (Grade 4D Vetorizada)

- **Dimensões da grade**: `(36. 36. 36. 36)` = **1.679.616** combinações avaliadas sem laços `for` em Python.
- **Intervalos explorados**: $L \in (48.0, 60.0)$ m, $B \in (10.0, 11.0)$ m, $D \in (2.7, 3.9)$ m, $T \in (1.9, 2.8)$ m.
- **Projetos factíveis**: **53.476** (3.18% da grade).
- **Pontos não dominados (Pareto discreto)**: **27**.
- **Tempo de execução SBD**: **0.0877 s** vs. **0.7975 s** do $\varepsilon$-constraint (9.1× mais rápido na avaliação bruta vetorizada, embora com resolução discreta ligeiramente subótima frente ao SLSQP contínuo).

## 7. Recomendação ao Armador — Ficha Técnica do Projeto Candidato (Joelho)

- **Critério de seleção**: Transição crítica exata B = B_max (vértice {g2, g7, g8, g9}).
- **Transição de custo marginal**: de **30.82 t/m** antes da quina para **221.29 t/m** após $B = B_{\max}$ (salto de **7.2×**).

| Grandeza | Valor | Unidade |
| :--- | ---: | :--- |
| Comprimento (L) | 55.0000 | m |
| Boca (B) | 11.0000 | m |
| Pontal (D) | 3.0556 | m |
| Calado (T) | 2.4312 | m |
| Borda-livre (f = D - T) | 0.6243 | m |
| Razão L/D | 18.0000 | - |
| Razão L/B | 5.0000 | - |
| Deslocamento (Delta) | 1470.892 | t |
| Peso de aço (W_s) | 193.600 | t |
| Peso de lastro (W_b) | 277.292 | t |
| Peso da carga (W_c) | 1000.000 | t |
| Altura equivalente de lastro (h_b) | 0.4583 | m |
| Centro de gravidade (KG) | 4.4972 | m |
| Centro de carena (KB) | 1.2156 | m |
| Raio metacêntrico (BM) | 4.1474 | m |
| Altura metacêntrica (GM) | 0.8659 | m |
| Restrições ativas | {g2, g7, g8, g9} | - |

**Justificativa de engenharia naval**: Este projeto aproveita integralmente a largura útil das eclusas ($B = 11.00$ m) com o menor comprimento permitido pela proporção estrutural ($L = 55.00$ m, $L/B = 5.0$), entregando $GM = 0.866$ m (quase $3\times$ o mínimo regulamentar de $0.30$ m) por apenas $+13.55$ t de aço em relação ao mínimo absoluto ($180.05$ t). Buscar estabilidade adicional acima desse ponto exige alongar a barcaça até $60$ m para adicionar $+0.098$ m de $GM$ ao custo de $+21.60$ t extras de aço — um retorno decrescente desfavorável para o armador.
