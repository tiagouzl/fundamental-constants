# FCE v4.4 — grade de eta intermediários nos períodos 1024 e 2048

## Objetivo

As v4.2/v4.3 validaram os períodos 1024 e 2048 apenas nos extremos
`eta = ±0,30`. Dois pontos não garantem que o comportamento seja válido
entre eles. Esta versão preenche a grade intermediária
`eta = ±0,02, ±0,05, ±0,10, ±0,20` nos dois níveis, a partir da base
p512 já validada nas v3.6–v3.9, com o mesmo método: semeadura direta na
janela estável, corretor multiple-shooting (16 segmentos no p1024, 32 no
p2048) e auditoria segmentada em mpmath. Para cada `eta`, o p2048 é
semeado a partir do p1024 recém-validado.

O mapa permanece

\[
x_{n+1}=1-a x_n^2+c x_n^3+y_n,\qquad
y_{n+1}=b x_n+\eta y_n,
\]

com `b=0.30` e `c=0`. Critérios de aceitação os mesmos das v4.1–v4.3:
fechamento, shooting e flip abaixo de `3e-7`; menor retorno por divisor
próprio acima de `1e-6`; spread entre reconstruções abaixo de `2e-7` em
`a`. Resultado: **16/16 auditorias validadas, zero falhas**, em ~13 s.

## Resultados

Desvio da razão de Feigenbaum medida em relação à constante
`4.6692016091`, por nível e por `eta` (extremos ±0,30 das v4.2/v4.3
incluídos para fechar a faixa):

| eta | delta(256,512,1024) | desvio p1024 | delta(512,1024,2048) | desvio p2048 |
|---:|---:|---:|---:|---:|
| -0.30 | 4.669195836810 | -0.000124% | 4.669200400310 | -0.000026% |
| -0.20 | 4.669197266264 | -0.000093% | 4.669200881081 | -0.000016% |
| -0.10 | 4.669197549487 | -0.000087% | 4.669200571541 | -0.000022% |
| -0.05 | 4.669197516861 | -0.000088% | 4.669200411286 | -0.000026% |
| -0.02 | 4.669197459437 | -0.000089% | 4.669200653612 | -0.000020% |
| +0.02 | 4.669197325381 | -0.000092% | 4.669200735420 | -0.000019% |
| +0.05 | 4.669197266951 | -0.000093% | 4.669200622397 | -0.000021% |
| +0.10 | 4.669197172542 | -0.000095% | 4.669201033664 | -0.000012% |
| +0.20 | 4.669197315601 | -0.000092% | 4.669200801170 | -0.000017% |
| +0.30 | 4.669197647378 | -0.000085% | 4.669200720176 | -0.000019% |

O desvio é uniforme em toda a faixa testada: ~-0,00009% no nível 1024 e
~-0,00002% no nível 2048, sem tendência sistemática com `eta` — a
amplitude entre o maior e o menor desvio no p2048 é de apenas
1,4e-5 pontos percentuais. A regularidade não é uma coincidência dos
extremos: ela se mantém contínua entre -0,30 e +0,30, e o desvio restante
encolhe com o período como a universalidade prevê.

Arquivos: `fce_v44.py`, `transitions_v44_eta_grid.csv`,
`audits_v44_eta_grid.csv`, `summary_v44_eta_grid.csv`,
`failures_v44_eta_grid.csv` (vazio: 8/8 eta validados).
