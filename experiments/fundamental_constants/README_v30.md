# FCE v3.0 — período 1024 em malha bidimensional 3×3

## Pergunta

A estabilidade da razão p256/p512/p1024 observada no ponto central (v2.9) persiste quando `b` e `c` variam independentemente?

Malha: `b ∈ {0.28, 0.30, 0.32}` e `c ∈ {-0.002, 0, +0.002}`. Para cada célula, os valores p256 e p512 vêm das soluções já auditadas na malha 5×5 da v2.8.

## Método

- Semente p1024 em `a_seed = a512 + 0.05*(a512-a256)`.
- Um milhão de iterações de aquecimento por célula.
- Correção p1024 por multiple shooting com 16 segmentos.
- Segunda correção independente com 8 segmentos.
- Verificação do retorno p512 e dos divisores próprios até 512.
- Fechamento e resíduo Floquet recalculados; Floquet em 80 dígitos.

## Resultados

- 9/9 células concluídas.
- 9/9 auditorias independentes aprovadas.
- Zero falhas.
- Média da razão `(a512-a256)/(a1024-a512)`: `4.669196905599`.
- Desvio padrão populacional: `1.063e-6`.
- Mínimo: `4.669193930567`; máximo: `4.669197492401`.
- Amplitude relativa: `0.00007628%`.
- Diferença entre soluções de 8 e 16 segmentos: zero na precisão registrada.
- Erro de fechamento p1024: entre `1.02e-14` e `8.10e-14`.
- Resíduo de shooting: entre `9.69e-11` e `1.18e-10`.
- Resíduo Floquet: entre `4.91e-11` e `1.26e-9`.
- Retorno mínimo p512: entre `2.69e-5` e `2.75e-5`; período primitivo p1024 confirmado em todas as células.

## Interpretação e limites

A extensão para p1024 preservou a estabilidade em nove pontos independentes do plano `(b,c)`. A amplitude relativa observada é menor que `0.00008%`. Junto à malha 5×5 até p512, isso é evidência numérica forte de robustez local da razão para esta família de mapas.

Ainda não é prova de convergência assintótica: p1024 é um período finito, a malha p1024 é 3×3 e a família de mapas é específica. A próxima pergunta séria é se a sequência converge ao se avançar para p2048 e se o resultado sobrevive a mudanças estruturais do mapa, não apenas a pequenas variações de `b` e `c`.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v30
venv/bin/pytest -q tests/test_fce_v30.py
```
