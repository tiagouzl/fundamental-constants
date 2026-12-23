# FCE v4.6 — variação de c (não-linearidade) com b = 0,30, eta = +0,30

## Objetivo

As v4.2–v4.4 variaram `eta` (acoplamento transversal) e a v4.5 variou
`b` (dissipação). Esta versão varia `c`, o coeficiente do termo cúbico,
que deforma a forma da não-linearidade do mapa:

\[
x_{n+1}=1-a x_n^2+c x_n^3+y_n,\qquad
y_{n+1}=b x_n+\eta y_n,
\]

com `b=0.30` e `eta=+0.30` fixos, `c ∈ {-0.04, -0.02, -0.01, +0.01,
+0.02, +0.04}`, períodos 512, 1024 e 2048. A pergunta: a universalidade
sobrevive à mudança da forma da regra, ou depende da parábola exata?

## Faixa admissível

O máximo quadrático em `x=0` é preservado para qualquer `c`
(`f''(0)=-2a`). O termo cúbico cria um segundo ponto crítico em
`x=2a/(3c)`; para `|c|<=0.04` ele fica em `|x|>=18`, muito fora do
atrator (`|x|≲1.3`), de modo que a deformação é suave: em `|x|=1` o
termo cúbico vale no máximo ~4% do termo quadrático. A inclinação
`da_flip/dc ≈ 0,83` foi lida da grade v3.0 (`c=±0.002`, `eta=0`).

Método idêntico ao da v4.5: cascata em cada `c`, varredura em `a` no
nível 256 para selecionar o ramo correto, correção multiple shooting e
auditoria segmentada em mpmath, critérios de aceitação os mesmos das
v4.1–v4.5. Resultado: **18/18 auditorias validadas, zero falhas**
(`c=0` é a referência já validada nas v4.0/v4.2/v4.3).

## Resultados

| c | a512 | a1024 | a2048 | delta(512,1024,2048) | desvio de Feigenbaum |
|---:|---:|---:|---:|---:|---:|
| -0.04 | 1.0555348369749715 | 1.0555353275399162 | 1.0555354326039184 | 4.669201006604 | -0.000013% |
| -0.02 | 1.0706521018493980 | 1.0706525880469551 | 1.0706526921756063 | 4.669200563284 | -0.000022% |
| -0.01 | 1.0784881579470043 | 1.0784886418482298 | 1.0784887454850758 | 4.669200619659 | -0.000021% |
| 0.00 | 1.0865005584536571 | 1.0865010399903983 | 1.0865011431208418 | 4.669200720176 | -0.000019% |
| +0.01 | 1.0946831008310165 | 1.0946835799400825 | 1.0946836825505906 | 4.669200795247 | -0.000017% |
| +0.02 | 1.1030297787976016 | 1.1030302554205467 | 1.1030303574985976 | 4.669201076088 | -0.000011% |
| +0.04 | 1.1201924728850889 | 1.1201929443783711 | 1.1201930453578173 | 4.669200517792 | -0.000023% |

O desvio fica entre -0,000011% e -0,000023% em toda a faixa de `c`, sem
tendência sistemática com o sinal ou a magnitude da deformação cúbica.
Deformar a forma da não-linearidade desloca onde a cascata acontece
(`a_inf` de ~1,056 a ~1,120), mas não a razão de convergência — como a
teoria de Feigenbaum prevê para mapas com máximo quadrático: a classe
de universalidade depende do tipo do máximo, não dos detalhes da curva.

Com esta versão, a universalidade foi testada em três direções
independentes do espaço de parâmetros: `eta` (-0,30..+0,30), `b`
(0,25..0,35) e `c` (-0,04..+0,04), sempre com `delta` convergindo para
a constante de Feigenbaum nos períodos 512–2048.

Arquivos: `fce_v46.py`, `transitions_v46_c_grid.csv`,
`audits_v46_c_grid.csv`, `summary_v46_c_grid.csv`,
`failures_v46_c_grid.csv` (vazio). Tempo total da rodada: ~90 s.
