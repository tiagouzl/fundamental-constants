# FCE v2.8 — malha bidimensional refinada 5×5

## Pergunta

A estabilidade observada na malha 3×3 da v2.7 persiste em uma amostragem espacial mais densa do plano de parâmetros independentes `(b,c)`?

O mapa é

\[
x_{n+1}=1-a x_n^2+c x_n^3+y_n,\qquad y_{n+1}=b x_n.
\]

A malha refinada usa `b ∈ {0.28, 0.29, 0.30, 0.31, 0.32}` e `c ∈ {-0.002, -0.001, 0, +0.001, +0.002}`: 25 combinações independentes.

## Método

Para cada período, o chute inicial é o preditor aditivo `q(b,c) ≈ q(b,0) + q(0.30,c) - q(0.30,0)`, construído com as soluções axiais previamente validadas nas v2.5 e v2.6. Cada ponto é corrigido em parâmetros fixos com 16 segmentos de multiple shooting e auditado com uma segunda correção independente em 8 segmentos. A órbita, o período primitivo e o multiplicador de Floquet são verificados; o último é recalculado com 80 dígitos.

## Resultado

- 25/25 células concluídas.
- 75/75 auditorias aprovadas (25 células × 3 períodos).
- Zero falhas.
- Média da razão `(a256-a128)/(a512-a256)`: `4.669181523448`.
- Desvio padrão populacional: `1.112e-6`.
- Mínimo: `4.669179832753`; máximo: `4.669183944589`.
- Amplitude relativa: `0.00008806%`.
- Maior diferença entre soluções de 8 e 16 segmentos: `4.32e-13`.
- Maior erro de fechamento: `1.03e-11` (16 segmentos).
- Maior resíduo Floquet: `1.47e-7` (16 segmentos).
- Ordem das bifurcações e período primitivo verificados em todas as células.

## Interpretação e limites

O refinamento de 3×3 para 5×5 não revelou uma região de instabilidade na faixa testada: a razão permaneceu dentro de uma faixa de aproximadamente `4.11e-6`, com todas as correções e auditorias aprovadas. A variação entre células é pequena, mas não nula; não deve ser confundida com erro numérico nem extrapolada para fora da faixa amostrada.

O resultado é evidência numérica forte de robustez local nesta família de mapas e nos períodos 128, 256 e 512. Ainda não demonstra convergência assintótica, universalidade global ou identidade com uma constante física. Próxima etapa recomendada: ampliar o limite de período (1024) e testar se a razão converge com o aumento de período, antes de expandir indefinidamente a malha espacial.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v28
venv/bin/pytest -q tests/test_fce_v28.py
```
