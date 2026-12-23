# FCE v4.5 — variação de b (dissipação) com eta = +0,30

## Objetivo

As v4.2–v4.4 variaram `eta` com `b=0.30` fixo. Esta versão varia o outro
parâmetro estrutural do mapa, `b` — que controla a dissipação (o
determinante jacobiano médio) — na faixa `0.25..0.35`, com `eta=+0.30`
fixo, nos períodos 512, 1024 e 2048. A pergunta: a universalidade
sobrevive a uma mudança na estrutura do mapa, ou só à variação do
acoplamento transversal?

O mapa permanece

\[
x_{n+1}=1-a x_n^2+c x_n^3+y_n,\qquad
y_{n+1}=b x_n+\eta y_n,
\]

com `c=0` e `eta=+0.30`. Critérios de aceitação os mesmos das
v4.1–v4.4. Resultado: **30/30 auditorias validadas, zero falhas**
(b=0.30 é a referência já validada nas v4.0/v4.2/v4.3).

## Método (e um tropeço instrutivo)

Continuação direta no parâmetro não funciona aqui: o erro da
extrapolação linear de `a_flip(b)` (~1e-4, porque a inclinação
`da/db ≈ -0,77` muda rápido com `b`) é muito maior que a janela estável
dos níveis longos (~1e-7), e o resíduo da monodromia ao longo da órbita
antiga explode. Pior: com a inclinação errada, o corretor chegou a
convergir para uma órbita instável de outro ramo satisfazendo a condição
de flip — solução numericamente válida, cientificamente errada.

O método que funcionou é a cascata em cada `b`: o nível 256 é semeado
por varredura em `a` até o burn-in mostrar período exatamente 256
(janela estável, ramo certo), e os níveis 512/1024/2048 são semeados do
nível anterior no mesmo `b`, como nas v4.2/v4.3, com correção multiple
shooting e auditoria segmentada em mpmath. A primitividade é medida como
o máximo do retorno por divisor sobre todos os estados de segmento —
num único ponto da órbita as metades podem quase coincidir por fase.

## Resultados

| b | a512 | a1024 | a2048 | delta(512,1024,2048) | desvio de Feigenbaum |
|---:|---:|---:|---:|---:|---:|
| 0.25 | 1.1268183399236607 | 1.1268188335060614 | 1.1268189392163144 | 4.669200827188 | -0.000017% |
| 0.26 | 1.1183597798475320 | 1.1183602711018095 | 1.1183603763134475 | 4.669200922048 | -0.000015% |
| 0.27 | 1.1100983447459136 | 1.1100988336319839 | 1.1100989383364219 | 4.669201034753 | -0.000012% |
| 0.28 | 1.1020344136460223 | 1.1020349001233964 | 1.1020350043119747 | 4.669200621822 | -0.000021% |
| 0.29 | 1.0941683613376942 | 1.0941688453654423 | 1.0941689490293800 | 4.669200872052 | -0.000016% |
| 0.30 | 1.0865005584536571 | 1.0865010399903983 | 1.0865011431208418 | 4.669200720176 | -0.000019% |
| 0.31 | 1.0790313715666735 | 1.0790318505705858 | 1.0790319531585875 | 4.669200146335 | -0.000031% |
| 0.32 | 1.0717611633027857 | 1.0717616397315819 | 1.0717617417680654 | 4.669200465572 | -0.000024% |
| 0.33 | 1.0646902924695947 | 1.0646907662805061 | 1.0646908677563072 | 4.669200994524 | -0.000013% |
| 0.34 | 1.0578191141986377 | 1.0578195853483878 | 1.0578196862542715 | 4.669199981868 | -0.000035% |
| 0.35 | 1.0511479801007342 | 1.0511484485455940 | 1.0511485488721712 | 4.669200051942 | -0.000033% |

O desvio fica entre -0,000012% e -0,000035% em toda a faixa de `b` —
mesma ordem do desvio em `b=0.30` e sem tendência sistemática com a
dissipação. Mudar `b` desloca fortemente onde a cascata acontece
(`a_inf` vai de ~1,127 a ~1,051), mas não a razão com que ela converge:
é o comportamento que a universalidade de Feigenbaum prevê para mapas
dissipativos com máximo quadrático.

Arquivos: `fce_v45.py`, `transitions_v45_b_grid.csv`,
`audits_v45_b_grid.csv`, `summary_v45_b_grid.csv`,
`failures_v45_b_grid.csv` (vazio). Tempo total da rodada: ~85 s.
