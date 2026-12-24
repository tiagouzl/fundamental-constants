# HG-06 — resultados (2026-12-24)

Protocolo em `PROTOCOL_HG06.md` (`40674b9`). 16 casos + 3
negativos; abstenção 3/3.

| mecanismo | OOD mediano | recuperação |
|---|---|---|
| A composição cega | 0.108 | 0/16 |
| B gramática condicionada | 0.042 | 5/16 |
| C relações | 0.067 | **6/16** |
| D hierárquica | 0.042 | 5/16 |
| oráculo | 0.003 | 14/16 |

## Leitura

Sob estrutura controlada, condicionar a gramática à simetria
mais que dobra a qualidade sobre a composição cega e recupera
5/16; relações recuperam 6/16 com mediana pior. A estrutura
ajuda quando restringe a gramática inteira, não só as
sementes (HG-05). Ainda longe do oráculo: composição da lei
segue sendo o gargalo, agora com direção mensurável.
