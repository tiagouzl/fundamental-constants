# HG-03 — resultados (2026-12-24)

Protocolo em `PROTOCOL_HG03.md` (`6149238`). 16 casos + 3
negativos; abstenção 3/3.

| grupo | OOD mediano | recuperação |
|---|---|---|
| A simetria fornecida (grade fina) | **0.065** | **4/16** |
| B simetria inferida | 0.098 | 2/16 |
| C inferida com ruído | 0.120 | 1/16 |
| oráculo | 0.004 | 16/16 |

## Leitura

Grade fina fornecida melhora sobre o HG-02 (0.086, 3/16).
Inferir o centro dos dados preserva parte do ganho (0.098,
2/16, melhor que o feixe cego 0.126) mas não alcança o
fornecido; ruído degrada. Centros inferidos ficam perto de
0.5, plausíveis. Temos prior útil e inferência parcial —
ainda não descoberta de simetria. Adversariais não colapsam.
