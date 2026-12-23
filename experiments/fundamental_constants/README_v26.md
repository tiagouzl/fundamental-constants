# FCE v2.6 — dissipação isolada

## Pergunta

A estabilidade observada nas trajetórias v2.4 (b e c variando juntos) e v2.5 (c isolado) também aparece quando a dissipação `b` varia sozinha, com a deformação cúbica fixa em zero?

O mapa é

\[
x_{n+1}=1-a x_n^2+c x_n^3+y_n,\qquad y_{n+1}=b x_n.
\]

Nesta experiência, `c=0` e `b=0.30+0.02s`, para `s` entre -1 e +1. Portanto, `b` percorre [0.28,0.32] sem alteração de `c`.

## Método

- Períodos 128, 256 e 512.
- Continuação pseudo-arclength nos dois sentidos a partir da âncora central.
- 16 segmentos de multiple shooting; auditorias independentes em 8 e 16 segmentos.
- Resíduo Floquet recalculado com 80 dígitos.
- Verificação do período primitivo pelos divisores próprios.
- Nove controles com correção independente em parâmetros fixos.

## Resultados

- 183 pontos PAL: 61 por período, ambos os extremos alcançados, zero falhas.
- 27/27 auditorias independentes passaram; as nove razões foram corrigidas em parâmetros fixos.
- Média: `4.669181633207`; desvio padrão populacional: `1.107e-6`.
- Intervalo: `4.669179963052`–`4.669183945099`; amplitude relativa: `0.00008528%`.
- Maior resíduo PAL: `1.77e-9`; maior erro de fechamento: `1.36e-12`; maior resíduo Floquet nos pontos PAL: `7.09e-8`.
- Maior diferença entre segmentações 8/16: `3.08e-13`; maior resíduo Floquet nas auditorias: `1.32e-7`.

Os quatro testes específicos passaram; Ruff e `git diff --check` passaram.

## Limites

Esta é uma seção unidimensional com `c=0`, não uma varredura bidimensional. A razão finita até períodos 512 é evidência numérica de estabilidade na faixa testada, não prova de universalidade assintótica ou de uma constante física.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v26
venv/bin/pytest -q tests/test_fce_v26.py
```
