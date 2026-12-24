# HG-05 — resultados (2026-12-24)

Protocolo em `PROTOCOL_HG05.md` (`c53d1d1`). 16 casos + 3
negativos; abstenção 3/3. Erro mediano do centro inferido:
0.043.

| grupo | OOD mediano | recuperação |
|---|---|---|
| A verdadeiro/verdadeira | 0.048 | 2/16 |
| B inferido/verdadeira | 0.047 | 2/16 |
| C verdadeiro/inferida | 0.046 | 2/16 |
| D inferido/inferida | 0.046 | 3/16 |
| oráculo | 0.003 | 14/16 |

## Leitura

Com a referência corrigida, os quatro grupos empatam: nem
centro nem transformação são o gargalo — o centro inferido já
é preciso (0.043) e fornecer a estrutura verdadeira não
melhora a recuperação (2/16). O gargalo migrou para a
composição da lei a partir da estrutura: mesmo sabendo onde
está a simetria e qual é, o feixe não monta a expressão certa.
O D do HG-04 não era artefato de mediana (0.047 se repete),
mas também não é superioridade da inferência conjunta.
