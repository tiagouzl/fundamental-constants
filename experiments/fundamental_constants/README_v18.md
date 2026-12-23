# FCE v1.8 — continuação em amplitude da deformação cúbica

## Pergunta

A estabilidade observada na v1.7 para `c=±0.001` persiste quando a amplitude da deformação aumenta, ou o ramo de ciclos flip perde regularidade, muda de ramo ou deixa de satisfazer as validações numéricas?

## Sistema e desenho

`x' = 1 - a*x² + c*x³ + y`, `y' = b*x`, com `b=0.30`. São acompanhados os períodos 32, 64 e 128, com multiple shooting de 8 e 16 segmentos. A deformação é percorrida separadamente nos sentidos positivo e negativo, desde `c=0` até `|c|=0.01`, em incrementos de `0.001`. Cada solução corrigida é a semente da seguinte; os pontos publicados em `c=±0.002`, `±0.005` e `±0.010` são extraídos da mesma trajetória de continuação, não resolvidos independentemente desde a origem.

A dinâmica e a matriz de monodromia são avaliadas com 80 dígitos decimais. Cada ponto precisa satisfazer resíduo de multiple shooting, fechamento direto, condição flip e período mínimo. As duas segmentações precisam concordar em `a_flip` dentro de `2×10⁻⁷`; para cada amplitude completa, exige-se `a32 < a64 < a128`. Também é calculado o número de condição da Jacobiana do sistema reduzido de fechamento + flip por diferenças finitas, como diagnóstico (não como critério de seleção). Uma falha interrompe somente aquele ramo e é registrada em `failures_v18_cubic_amplitude.csv`, sem forçar a convergência.

## Quantidade comparada

`finite_delta = (a64-a32)/(a128-a64)`. A mudança relativa é calculada em relação à razão finita do Hénon original no mesmo conjunto de períodos. Essa comparação não usa a constante assintótica como critério de aceitação.

## Limitações

A varredura cobre um único `b`, três períodos finitos e uma família específica de deformações cúbicas. A preservação da ordem crítica local em `x=0` não garante que a órbita crítica relevante permaneça no mesmo regime para amplitudes grandes. A concordância numérica, mesmo se excelente, não prova universalidade assintótica nem identifica uma constante física fundamental.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v18
PYTHONPATH=. venv/bin/pytest -q tests/test_fce_v18.py
```

Os dados completos ficam em `transitions_v18_cubic_amplitude.csv`, os agregados em `summary_v18_cubic_amplitude.csv` e eventuais falhas em `failures_v18_cubic_amplitude.csv`.
