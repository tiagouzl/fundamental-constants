# HG-04 — resultados (2026-12-24)

Protocolo em `PROTOCOL_HG04.md` (`c5a4f24`). 16 casos + 3
negativos; abstenção 3/3.

| grupo | OOD mediano | recuperação |
|---|---|---|
| A centro conhecido + transf. conhecida | 0.105 | 2/16 |
| B centro inferido + transf. conhecida | 0.120 | 4/16 |
| C centro conhecido + transf. inferida | 0.073 | 2/16 |
| D centro inferido + transf. inferida | **0.047** | **5/16** |
| oráculo | 0.002 | 16/16 |

## Leitura e ressalva

D, inferência conjunta, foi o melhor grupo — melhor mediana
da linha HG até aqui. Ressalva: "centro conhecido" foi definido
pelo extremo da verdade, que frequentemente cai na borda e não
é o centro de simetria (erro mediano 0.85 contra o inferido);
A/C estão penalizados por essa definição. O fatorial não
isola limpo, mas mostra que restringir a uma única
transformação conhecida atrapalha: deixar o sistema escolher
entre quadrática/módulo/identidade ajuda mais que fixar.
