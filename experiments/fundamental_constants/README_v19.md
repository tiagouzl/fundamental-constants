# FCE v1.9 — ciclos de período 256 na deformação cúbica

## Pergunta

A estabilidade observada para os períodos 32, 64 e 128 na v1.8 persiste ao avançar para o período 256, nos dois extremos da deformação testada (`c=±0.01`)?

## Sistema e método

`x' = 1 - a*x² + c*x³ + y`, `y' = 0.30*x`. São investigados `c=-0.01` e `c=+0.01`. Os ramos p64 e p128 são transportados desde as soluções Hénon em `c=0` por homotopia em passos de 0.001. A fase p128 fornece a condição inicial para selecionar uma órbita atratora p256 por burn-in de 500.000 iterações. O parâmetro-semente fica em `a128 + 0.20*(a128-a64)`; essa escolha é guiada pela janela p64→p128 e serve somente para inicialização.

A bifurcação p256 é então corrigida independentemente por multiple shooting com 8 e 16 segmentos, usando fechamento e condição flip. Dinâmica e Floquet são avaliados com 80 dígitos. São verificados resíduo do sistema, fechamento direto, condição flip, período mínimo (todos os divisores próprios) e concordância entre segmentações dentro de `2×10⁻⁷`. Não se aceita uma solução apenas porque a semente tem período 256 aproximado.

A razão finita reportada é `(a128-a64)/(a256-a128)`. Ela é comparada conceitualmente à razão v1.8 `(a64-a32)/(a128-a64)`, mas são estimativas finitas diferentes.

## Resultados e falhas

Os dados individuais ficam em `transitions_v19_p256_c_extremes.csv`, os agregados em `summary_v19_p256_c_extremes.csv` e falhas em `failures_v19_p256_c_extremes.csv`. Um lado que não converge é registrado sem forçar a solução.

## Limitações

A semente p256 é guiada por uma órbita atratora e por uma fração do intervalo p64→p128; não é descoberta cega. Um único valor de `b`, dois valores de `c` e períodos finitos não demonstram universalidade assintótica. O experimento é matemático-computacional, não uma medição física nem a descoberta de uma constante fundamental.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v19
PYTHONPATH=. venv/bin/pytest -q tests/test_fce_v19.py
```
