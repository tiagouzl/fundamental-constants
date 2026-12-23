# FCE v2.0 — continuação do ramo p256 em amplitude cúbica

## Pergunta

O ramo de bifurcações flip p256 recuperado em `c=-0.01` na v1.9 pode ser acompanhado continuamente até `c=+0.01`, sem troca de ramo, perda de período mínimo ou falha de estabilidade numérica?

## Sistema

`x' = 1 - a*x² + c*x³ + y`, `y' = 0.30*x`. O parâmetro de continuação é `c`, com 41 pontos de `-0.010` a `+0.010`, passo `0.0005`. São acompanhados p64, p128 e p256, cada um com multiple shooting de 8 e 16 segmentos.

## Âncoras e continuação

Uma tentativa inicial com passo `0.001` foi rejeitada: o corretor p256 não convergiu no primeiro deslocamento (`c=-0.009`, resíduo 9.44×10⁻³). Testes de passo mostraram convergência com 0.0005; a continuação publicada usa esse passo menor em toda a faixa. A falha da tentativa grosseira não foi incorporada aos dados válidos.

- p64 e p128 partem das soluções Hénon (`c=0`) da v1.2 e são transportados até `c=-0.01` em passos de `-0.0005`.
- A v1.9 não gravou a fase inicial p256 no CSV. Por isso, em `c=-0.01`, a fase é recuperada com um burn-in de 500.000 iterações, usando a órbita p128 e a janela entre p64/p128. O parâmetro p256 já corrigido e validado pela v1.9 é mantido; a fase é recuperada resolvendo o fechamento de período 256 e verificada contra a condição flip.
- As duas segmentações p256 são construídas a partir dessa mesma órbita recuperada, não são tratadas como duas fases independentes.
- Todos os seis ramos são então continuados de `c=-0.01` até `+0.01`, usando a solução anterior como chute do próximo passo.
- Não há burn-in nas etapas intermediárias; a continuação resolve diretamente o sistema de fechamento+flip. O corretor usa resíduo em `long double`; cada ponto é auditado novamente com `mpmath` a 80 dígitos.

Em cada ponto são verificadas a norma do resíduo de multiple shooting, o fechamento direto, a condição flip avaliada com 80 dígitos e o período mínimo, incluindo todos os divisores próprios testados. As segmentações 8/16 são comparadas. A ordem `a64 < a128 < a256` é checada antes de calcular `(a128-a64)/(a256-a128)`.

## Resultados

- `transitions_v20_p256_continuation.csv`: resultados de cada ramo, período, segmentação e valor de c.
- `summary_v20_p256_continuation.csv`: parâmetros e razão finita nos valores de c em que os seis ramos estão completos e concordantes.
- `failures_v20_p256_continuation.csv`: qualquer falha ou perda da condição de ordenação, sem forçar a continuação.

## Limitações

A continuação é numérica e parametrizada por c; não é uma busca cega de bifurcações nem uma prova de universalidade assintótica. A faixa de c é curta, b permanece fixo em 0.30, e a razão usa períodos finitos. O resultado não constitui medição física nem descoberta de constante fundamental.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v20
PYTHONPATH=. venv/bin/pytest -q tests/test_fce_v20.py
```
