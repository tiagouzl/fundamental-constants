# LH Blind Discovery 01 — resultado do piloto (2026-12-23)

Protocolo congelado e commitado (`a0eae65`) antes de qualquer execução
do modelo. Piloto: 6 casos, semente 20261224, Qwen2.5-0.5B-Instruct
via Little Hawk, temperatura 0. Dados brutos em `results_pilot.json`.

## Placar contra os critérios congelados

| critério | modelo | baseline convencional |
|---|---|---|
| formato JSON | 6/6 | 6/6 |
| localização do máximo | 0/4 | 4/4 |
| ordem crítica | 1/4 | 4/4 |
| previsão (RMSE ≤ 0.02) | 0/6 | 6/6 |
| controles negativos | 0/2 | 0/2 |

## Leitura

O modelo segue o formato e responde com confiança alta (0.9–1.0),
mas as respostas não vêm dos dados: `max_x` copia valores da lista de
pontos de previsão (0.89, 0.68), a ordem fica em torno de 2.3–2.7
independentemente da verdade (2, 4, 6) e as previsões são sequências
plausíveis sem relação com as observações. Nos controles negativos,
inventa máximo e ordem em vez de se abster.

Conclusão do piloto: neste tamanho de modelo e neste formato de
entrada, não há evidência de descoberta matemática a partir das
observações — há completamento de padrão com calibração de confiança
ruim. O baseline convencional resolve os casos críticos com as mesmas
observações, então o desafio é solúvel; a limitação está no
descobridor, não nos dados. O baseline também falha nos negativos
(não tem lógica de abstenção), o que delimita o que falta aos dois.

Próximos passos possíveis, sem mudar os critérios deste protocolo:
bateria completa para quantificar com mais casos, ou novo protocolo
versionado testando andaimes (ex.: pedir análise passo a passo antes
do JSON, ou dar ao modelo uma ferramenta de ajuste e medir se ele a
usa bem) — cada um responde uma pergunta diferente.
