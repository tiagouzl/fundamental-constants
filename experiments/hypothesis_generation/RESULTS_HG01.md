# HG-01 — resultados (2026-12-24)

Protocolo em `PROTOCOL_HG01.md` (`55e25e2`). 16 casos + 3
negativos; abstenção 3/3.

| mecanismo | OOD mediano | recuperação |
|---|---|---|
| A composição em feixe | 0.126 | 1/16 |
| B kernel | 0.076 | 0/16 |
| C oráculo (família verdadeira) | **0.002** | **15/16** |

## Leitura

Os dados identificam a estrutura (oráculo quase perfeito), mas
a composição algébrica em feixe não a encontra: expressões
geradas são aproximações opacas, piores que o kernel. O gargalo
é busca/geração, não identificabilidade. Fechar a distância
para o oráculo exige prior estrutural melhor — propositor
treinado (LLM-SR), motor maduro (PySR) ou invariantes
aprendidos — não mais feixe cego.
