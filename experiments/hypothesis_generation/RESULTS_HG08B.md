# HG-08b — resultados (2026-12-24)

Protocolo `PROTOCOL_HG08B.md` (`5d5a889`, fix `11d26a4`
antes de qualquer caso). 48 tarefas novas + 30 nulos,
centro inferido, u e u^2 disponiveis, analise versionada
em `hg08b.analyze`.

| mecanismo | OOD mediano | recuperacao | falsos pos. nulo |
|---|---|---|---|
| A feixe condicionado | 0.041 | 17/48 | 0/30 |
| B busca aleatoria | **0.027** | **20/48** | 0/30 |
| C kernel | 0.077 | 2/48 | 1/30 |

Decisao pela regra dura: **encerrada** (A perde para B).
Confirma a errata: com sinal preservado, A/B superam o
kernel em mediana; a motivacao de extrair estrutura do
kernel perde a base empirica original.
