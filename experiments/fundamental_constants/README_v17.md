# FCE v1.7 — deformação cúbica do mapa de Hénon

## Pergunta

A sequência de bifurcações flip e sua razão finita sobrevivem a uma mudança estrutural suave que preserva a não linearidade quadrática local?

## Sistema

`x' = 1 - a*x² + c*x³ + y`, `y' = b*x`, com `b=0.30` e `c=±0.001`. O determinante do Jacobiano permanece `-b`. Em `x=0`, a derivada da não linearidade é zero e a segunda derivada é `-2a`, portanto a ordem crítica local continua quadrática. A perturbação cúbica quebra a simetria global da função sem trocar a ordem crítica local.

## Método

Para períodos 32, 64 e 128, os ciclos de Hénon sem deformação (v1.2) servem apenas como sementes. Cada bifurcação é corrigida em sistema próprio por multiple shooting com 8 e 16 segmentos, exigindo concordância entre segmentações inferior a 2×10⁻⁷. Para evitar saltos entre ramos, a deformação é introduzida por homotopia em dez passos, usando a solução anterior como semente da correção seguinte. Dinâmica e produto de Floquet são avaliados a 80 dígitos. Verificam-se fechamento direto, condição flip (tolerância de 2×10⁻⁷ para acomodar o condicionamento da correção float64 em p=128) e período mínimo. Também é exigida a ordenação `a32 < a64 < a128`.

A razão reportada é `(a64-a32)/(a128-a64)`. Ela é uma razão finita de três bifurcações; não é o limite assintótico. Os valores conhecidos de Feigenbaum não entram no solucionador nem no critério de aceitação.

## Resultados

As duas deformações foram continuadas sem troca de ramo detectada. A razão finita permanece próxima da referência não deformada obtida no mesmo mapa de Hénon: os resultados e resíduos individuais estão em `transitions_v17_cubic.csv`.

## Limitações

A experiência cobre duas pequenas deformações cúbicas, um único valor de dissipação e três períodos finitos. A concordância numérica é evidência de robustez nesta família perturbada, não prova de universalidade geral ou assintótica. O mapa cúbico também pode ter outras regiões dinâmicas fora da vizinhança investigada.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v17
PYTHONPATH=. venv/bin/pytest -q tests/test_fce_v17.py
```
