# AD-01 — resultados (2026-12-24)

> **Ressalva (2026-12-24):** C e E repetem consultas (mediana de
> pontos distintos abaixo de 20). Ablacao post-hoc sem repeticao:
> mediana C 0.044 e E 0.039, ainda melhor que A/B; recuperacao de C
> cai de 9 para 7/18 e o pior caso vai de 0.408 para 0.652.

Protocolo em `PROTOCOL_AD01.md` (`8e3eadc`). 18 casos + 6
negativos por estratégia, 20 consultas cada. Dados em
`results_ad01.json`.

## Placar

| estratégia | OOD mediano | recuperação OOD<0.02 | explosões | pior caso | abstenção |
|---|---|---|---|---|---|
| A aleatória | 0.071 | 7/18 | 1 | 1.104 | 6/6 |
| B uniforme | 0.051 | 8/18 | 0 | 0.593 | 6/6 |
| C divergência | **0.043** | 9/18 | 0 | 0.408 | 6/6 |
| D incerteza | 0.054 | 8/18 | 0 | 0.579 | 6/6 |
| E ganho de informação | 0.045 | 9/18 | 0 | 0.579 | 6/6 |

## Leitura

Escolher onde observar funciona: divergência entre hipóteses (C)
e ganho esperado de informação (E) superam aleatória e uniforme
no mesmo orçamento, com mediana ~40% menor que a aleatória e a
melhor cauda. D (incerteza + distância) ficou atrás de C/E — o
termo de distância dilui o sinal discriminante.

Ressalvas: (1) a biblioteca de hipóteses contém famílias próximas
de algumas geradoras (racional, gaussiana, potência), o que
explica recuperações altas — o teste mede aquisição, não
descoberta de família nova; (2) em log+seno, nenhuma estratégia
recuperou a estrutura (modelo escolhido: gaussiana/log/seno
isolados), embora C/E tenham reduzido o erro no caso mais fácil
(0.36→0.17); (3) OOD aqui é extrapolação além da região
consultável, não comparável ao OOD do SR.

Próximo passo natural (AD-02): hipóteses geradas pela busca
simbólica em vez de biblioteca fixa, com aquisição C/E — testar
se observações escolhidas fazem emergir a estrutura que a busca
passiva não encontrou.
