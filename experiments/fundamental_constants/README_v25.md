# FCE v2.5 — deformação cúbica isolada

## Pergunta

A estabilidade observada na trajetória diagonal conjunta da v2.4 permanece quando a deformação cúbica `c` varia sozinha, com a dissipação `b` rigorosamente fixa?

O mapa continua sendo

\[
x_{n+1}=1-a x_n^2+c x_n^3+y_n,\qquad y_{n+1}=b x_n.
\]

Nesta experiência, `b=0.30` e `c=0.002s`, para `s` entre -1 e +1. Portanto, `c` percorre [-0.002,+0.002] sem qualquer mudança em `b`. Isso fornece uma direção independente da trajetória diagonal da v2.4.

## Método

- Períodos 128, 256 e 512.
- Continuação pseudo-arclength a partir das âncoras centrais já validadas.
- 16 segmentos de multiple shooting; auditorias independentes em 8 e 16 segmentos.
- Resíduo Floquet recalculado com 80 dígitos.
- Verificação de período primitivo pelos divisores próprios.
- Nove controles igualmente espaçados, com correção independente em parâmetros fixos.

## Resultados

- 183 pontos PAL: 61 por período, com ambos os extremos alcançados e zero falhas.
- 27/27 auditorias independentes passaram; todas as nove razões foram corrigidas em parâmetros fixos.
- Média da razão: `4.669181442248`; desvio padrão populacional: `7.518e-8`.
- Intervalo: `4.669181363919`–`4.669181611856`; amplitude relativa: `0.00000531%`.
- Maior resíduo PAL: `1.77e-9`; maior erro de fechamento: `1.36e-12`; maior resíduo Floquet nos pontos PAL: `7.09e-8`.
- Maior diferença entre segmentações 8/16: `6.51e-14`; maior resíduo Floquet nas auditorias: `6.72e-8`.
- Os quatro testes específicos passaram; Ruff e `git diff --check` passaram.

A razão permaneceu estável ao variar `c` isoladamente, com `b=0.30`. O resultado é consistente com a trajetória diagonal da v2.4, mas não deve ser interpretado como prova de universalidade.

## Limites

Esta é uma seção unidimensional com `b` fixo. Ela não prova universalidade em toda a superfície (b,c), nem comportamento assintótico. O resultado é evidência numérica finita para a família e faixa testadas.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v25
venv/bin/pytest -q tests/test_fce_v25.py
```
