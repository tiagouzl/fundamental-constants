# HG-02 — resultados (2026-12-24)

Protocolo em `PROTOCOL_HG02.md` (`e6570d2`). 16 casos + 3
negativos; abstenção 3/3.

| prior | OOD mediano | recuperação |
|---|---|---|
| A simetria | **0.086** | **3/16** |
| B dimensional | 0.215 | 0/16 |
| C invariantes (filtro) | 0.122 | 1/16 |
| D gramática aprendida | 0.179 | 1/16 |
| oráculo (teto) | 0.004 | 15/16 |

## Leitura

Simetria é o prior que ajuda: mediana 0.086 contra 0.126 do
feixe cego (HG-01) e recuperação 3/16 contra 1/16. Dimensional
restringe demais, gramática ponderada e filtro de invariantes
quase não mudam. Ainda longe do oráculo: prior de simetria é
direção, não solução. Próximo: combinar simetria com busca
simbólica madura ou propositor, e centros de simetria
aprendidos em vez de grade fixa.
