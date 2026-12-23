# FCE v1.1 — continuação em dissipação no mapa de Hénon

## Objetivo

Eliminar as sementes independentes escolhidas para cada valor de dissipação na v1.0. A v1.1 parte de uma solução de bifurcação flip em `b=0.30` e continua numericamente o mesmo ramo para ambos os lados, com preditor secante e correção por Newton (`scipy.optimize.root`). A grade publicada é `b=0.10, 0.15, ..., 0.40`.

O sistema estudado é o mapa de Hénon

\[
x_{n+1}=1-a x_n^2+y_n,\qquad y_{n+1}=b x_n.
\]

Para cada período `p`, o solucionador impõe fechamento do ciclo e a condição de Floquet `tr(M)+(-b)^p+1=0`, usando o determinante analítico do Jacobiano do mapa. A solução é validada por resíduo, fechamento, período mínimo e condição flip. Passos internos de no máximo `0.01` em `b` evitam saltos grandes entre pontos publicados.

## Resultado

A continuação completou **42 soluções**: seis níveis de período (`p=1,2,4,8,16,32`) em sete valores de `b`. Não são 42 simulações com sementes independentes: cada sequência parte da âncora `b=0.30` e segue o ramo nos dois sentidos.

As estimativas tardias `delta(p=8,16,32)` foram:

| b | delta |
|---:|---:|
| 0.10 | 4.663175265 |
| 0.15 | 4.662508915 |
| 0.20 | 4.661669465 |
| 0.25 | 4.660680797 |
| 0.30 | 4.659568698 |
| 0.35 | 4.658347650 |
| 0.40 | 4.657000067 |

A variação entre os extremos é aproximadamente **0,132%** da média. A tendência é suave e monotônica nesta faixa, mas não é correto extrapolá-la para todo `b` nem concluir que o limite assintótico foi demonstrado. As estimativas continuam sendo razões em escala finita.

## Limite encontrado: período 64

A continuação de `p=64`, iniciada na solução de referência em `b=0.30`, falhou ao tentar avançar para `b=0.29`: o corretor Newton não obteve resíduo aceitável (aprox. `0.543`). Os ramos até `p=32` continuaram normalmente. Isso pode refletir forte condicionamento, proximidade de dobra/estrutura de ramo ou perda de precisão no produto de matrizes; os dados disponíveis não distinguem essas causas.

Por isso, `p=64` foi deliberadamente excluído da grade quantitativa v1.1. Não se deve preencher essa lacuna com extrapolação. O próximo avanço exige uma formulação de continuação pseudo-arclength e/ou uma representação numericamente estável do multiplicador de Floquet, não apenas mais tentativas de Newton com sementes manuais. `p=128` não foi alegado nem testado nesta versão.

## Reprodutibilidade

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v11
PYTHONPATH=. venv/bin/pytest -q tests/test_fce_v11.py
```

Saídas: `transitions_v11.csv` e `ratios_v11.csv`.

## Interpretação e limites

- É uma experiência numérica em um mapa dinâmico conhecido, não uma descoberta de constante física fundamental.
- A referência externa de Feigenbaum não participa do solucionador nem do critério de aceitação.
- A família estudada é o mapa de Hénon com `b` dentro do intervalo amostrado; não há prova de universalidade para sistemas arbitrários.
- A continuação é automatizada a partir de uma âncora por período, mas a âncora inicial ainda é obtida pelas rotinas já validadas nas versões anteriores.
- A falha em `p=64` é um resultado negativo relevante e permanece documentada.
