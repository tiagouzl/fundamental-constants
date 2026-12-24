# HG-08 — resultados e decisao (2026-12-24)

Protocolo em `PROTOCOL_HG08.md` (`33e4d6a`). 48 tarefas
(12 familias novas x 4) + 30 nulos.

| mecanismo | OOD mediano | recuperacao | falsos positivos nulo |
|---|---|---|---|
| A gramatica condicionada | 0.116 | 13/48 | 0/30 |
| B busca aleatoria | 0.107 | 13/48 | 0/30 |
| C kernel | **0.058** | 3/48 | 3/30 |

## Decisao pela regra dura pre-registrada

A nao venceu B (ganho 0, exigido >=10 pontos), e a mediana
de A e pior que a do kernel. Nulo passou. **Arquitetura
encerrada.** O ganho do HG-06 vinha do espaco de busca
condicionado, nao do metodo de feixe; em familias novas a
mediana degrada para 0.116. Critica externa estava certa nos
tres testes. Proxima arquitetura so como hipotese nova, sem
herdar credito do HG.
