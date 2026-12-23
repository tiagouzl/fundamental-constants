# FCE v4.3 — período 2048 com memória transversal eta = ±0,30

## Objetivo

Subir mais um nível da cascata sob memória transversal, com o mesmo método
da v4.2 (semeadura direta + corretor multiple-shooting + auditoria
segmentada em mpmath), agora no período 2048.

O mapa permanece

\[
x_{n+1}=1-a x_n^2+c x_n^3+y_n,\qquad
y_{n+1}=b x_n+\eta y_n,
\]

com `b=0.30` e `c=0`. A condição de flip é `tr(M)+det(M)+1=0`.

## Método

`a_2048` é extrapolado da cascata validada da v4.2,
`a_2048 ≈ a_1024 + (a_1024-a_512)/delta`, a semente é colocada dentro da
janela estável do período 2048 (`a_1024 + 0,6*(a_2048-a_1024)`, janela de
~1,4e-7 de largura) e um burn-in de 1 milhão de iterações a partir da
órbita p1024 converge para a órbita estável de período 2048. O corretor
usa 32 segmentos de 64 passos; a reconstrução independente usa 16
segmentos. A auditoria é a segmentada da v4.2 (`audit_segmented_mp.py`).

Neste nível a auditoria segmentada deixa de ser opcional: o resíduo de
flip single shooting degrada para 2,8e-8 (`eta=-0,30`) e 1,3e-7
(`eta=+0,30`), perto do limite de aceitação de 3e-7, enquanto o
segmentado fica em ~2,4e-11 nos dois sinais.

## Resultados

Critérios de aceitação (os mesmos da v4.1/v4.2): fechamento, shooting e
flip abaixo de `3e-7`; menor retorno por divisor próprio acima de `1e-6`;
spread entre reconstruções de 16 e 32 segmentos abaixo de `2e-7` em `a`.

| eta | a2048 | flip segmentado | fechamento | menor retorno | spread 16/32 | delta(512,1024,2048) | desvio de Feigenbaum |
|---:|---:|---:|---:|---:|---:|---:|---:|
| -0.30 | 0.9461669688419959 | 2.35e-11 | 3.50e-14 | 1.57e-05 | 8.88e-16 | 4.669200400310 | -0.000026% |
| +0.30 | 1.0865011431208418 | 2.38e-11 | 1.12e-13 | 1.11e-05 | 2.22e-15 | 4.669200720176 | -0.000019% |

A sequência de convergência do desvio em relação à constante de
Feigenbaum `4.6692016091` ficou: ~-0,0005% no nível 512 (v4.0),
~-0,0001% no 1024 (v4.2) e ~-0,00002% no 2048 — fator ~5 por nível,
consistente nos dois sinais de `eta`, como a universalidade prevê mesmo
com memória transversal forte.

Arquivos: `fce_v43.py`, `transitions_v43_p2048.csv`,
`audits_v43_p2048.csv`, `summary_v43_p2048.csv`,
`failures_v43_p2048.csv` (vazio: 2/2 validados). Tempo total da rodada:
~4 s para os dois sinais.
