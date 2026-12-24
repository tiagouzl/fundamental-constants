# LH Blind Discovery 03 — piloto de interpretação (2026-12-23)

Protocolo em `PROTOCOL03.md` (`845b0c2`), incluindo a auditoria do
`stop`. Orquestração determinística descobre; modelo recebe os três
ajustes completos e interpreta. Dados em `results03_pilot.json`.

## Placar

| critério | modelo interpretando | C determinístico |
|---|---|---|
| localização | 0/3 | 2/3 |
| ordem | 3/3 | 3/3 |
| previsão | 1/6 | 6/6 |
| negativos + ambíguo | 0/3 | 3/3 |
| justificativa verificável | 0/6 | — |
| incerteza comunicada | 3/6* | — |

\*Nos críticos, o critério era apenas preencher o campo; o conteúdo
foi "fits the data well with a high RMSE and AIC value" — frase
tecnicamente invertida (RMSE/AIC altos são ruins) repetida como
estereótipo.

## Leitura

Mesmo recebendo a descoberta pronta, o modelo não a interpreta:

- A **ordem** é transcrita corretamente do ajuste (3/3), como no 02.
- `max_x` veio `null` nos três críticos, embora o ajuste entregue o
  valor; `identifiable: true` até no constante, com ordem 10.
- As previsões dos críticos são literalmente a lista de x pedida
  ([0.13, 0.37, 0.52, 0.68, 0.89]).
- Justificativa `null` em todos os casos parseáveis; nenhuma citação
  numérica de RMSE/AIC.
- Dois casos (monótono e ambíguo) nem produziram JSON parseável.
- Confiança 0.95–1.0 em tudo.

Resposta à pergunta do 03: neste tamanho, o modelo também não
interpreta de forma confiável uma descoberta que não realizou. A
única capacidade demonstrada em toda a série é transcrever um
parâmetro do resultado da ferramenta. Extração, interpretação e
investigação seguem não demonstradas para o Qwen2.5-0.5B nestes
protocolos — o que delimita, sem generalizar para outros modelos,
onde um modelo maior teria de mostrar diferença.
