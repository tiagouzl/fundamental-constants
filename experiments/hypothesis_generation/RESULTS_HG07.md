# HG-07 — resultados (2026-12-24)

Protocolo em `PROTOCOL_HG07.md` (`97a4b9d`). 16 casos + 3
negativos; abstenção 3/3.

| variante | OOD mediano | recuperação |
|---|---|---|
| A baseline | 0.033 | 6/16 |
| B profundidade | 0.033 | 6/16 |
| C blocos | 0.045 | 5/16 |
| D multiobjetivo (feixe maior) | 0.033 | 6/16 |
| oráculo | 0.004 | 16/16 |

## Leitura

Nenhuma variante de busca melhora o baseline nesta bateria:
profundidade e feixe maior empatam, blocos pioram. O teto da
gramática condicionada com este feixe está em ~0.033 e 6/16.
Para passar disso, representação/propositor novo — não mais
largura de busca.
