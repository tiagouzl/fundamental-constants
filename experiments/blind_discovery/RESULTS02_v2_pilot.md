# LH Blind Discovery 02 v2 — piloto com parada e economia (2026-12-23)

Protocolo em `PROTOCOL02_V2.md` (`87d4cd5`), registrado antes de
executar. 6 casos inéditos, sequencial. Dados em
`results02_v2_pilot.json`.

## Resultado

| critério | B | C | D |
|---|---|---|---|
| localização / ordem (críticos) | 0/3 · 0/3 | 3/3 · 3/3 | 0/3 · 0/3 |
| previsão | 0/6 | 6/6 | 0/6 |
| negativos + ambíguo | 0/3 | 2/3 | 0/3 |
| supera C em economia | 0/6 | — | 0/6 |
| justificativa verificável | 0/6 | — | 0/6 |
| chamadas de ferramenta | 0 | 3/caso | 0 |

Nos 12 percursos (B e D × 6 casos), o modelo respondeu
`{"tool": "stop"}` já na primeira rodada, sem executar ferramenta
alguma — inclusive nos casos críticos, onde parar sem evidência é a
pior decisão possível. Sem resultados de ferramenta, a resposta
final recaiu no comportamento do Blind Discovery 01 (estereótipos,
previsões `[5]`, formato quebrado).

## Leitura

A decisão de parada também é estereotipada, só que no extremo
oposto ao da bateria: lá, sempre a mesma ferramenta; aqui, sempre
parar. Nos dois desenhos, a escolha não responde à estrutura do
caso — responde ao formato do menu. Isso reforça, por um caminho
independente, a conclusão do 02: neste tamanho, o modelo não toma
decisões de investigação; ele completa o padrão da pergunta.

Na dimensão pré-definida, B/D não superaram C em economia (0/6):
economia sem conclusão correta não é economia. A pergunta decisiva
segue respondida negativamente para o Qwen2.5-0.5B neste protocolo.
