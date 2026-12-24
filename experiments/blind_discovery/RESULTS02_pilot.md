# LH Blind Discovery 02 — piloto (2026-12-23)

Protocolo em `PROTOCOL02.md`, commitado (`0758637`) antes de rodar.
6 casos sequenciais, grupos B (modelo+ferramentas), C (ferramentas
sem LLM) e D (B + validação iterativa). Dados em
`results02_pilot.json`.

## Placar do piloto

| critério | B | C | D |
|---|---|---|---|
| localização (3 críticos) | 1/3 | 2/3 | 1/3 |
| ordem crítica | 3/3 | 3/3 | 3/3 |
| previsão | 0/6 | 6/6 | 0/6 |
| negativos + ambíguo | 0/3 | 2/3 | 0/3 |
| justificativa citando RMSE/AIC | 0/6 | — | 0/6 |

## Leitura

Progresso parcial e localizado: com a ferramenta, a **ordem** passou a
vir dos dados (2.09, 3.81, 6.09 contra verdades 2, 4, 6) — o modelo
copia o número do ajuste. Mas ele não conduz a investigação:

- Escolhe sempre o mesmo par de ferramentas (`fit_power_law`,
  `fit_linear`) em todos os casos, inclusive negativos; no grupo D,
  sempre pede `holdout_validation`. Escolha estereotipada, não
  adaptativa.
- `max_x` ainda é estereótipo (0.68) em parte dos casos, mesmo com o
  valor correto no resultado da ferramenta.
- Previsões quebradas: frequentemente `[5]` literal — em parte falha
  do prompt, que escreveu `"predictions": [5 numbers]` (ver ressalvas).
- Nunca se abstém: inventa máximo e ordem no monótono, no constante
  e no ambíguo, com confiança 0.92–1.0.
- Justificativas não citam RMSE/AIC; são frases plausíveis sobre a
  ferramenta.

O grupo C (regra de menor AIC, sem LLM) resolve quase tudo: ordem e
previsão perfeitas, abstenção correta nos dois negativos clássicos.
**C ≥ B/D em todos os critérios: neste piloto, a ferramenta resolve e
o modelo não acrescenta condução — ele até degrada o resultado da
ferramenta ao transcrevê-lo.**

## Ressalvas de desenho (registradas, não corrigidas retroativamente)

1. O caso ambíguo tem déficit ~0.001 com ruído sigma=1e-4: para as
   ferramentas, que veem precisão total, ele é estatisticamente
   detectável (AIC prefere lei de potência). O critério de abstenção
   era injusto com quem usa a ferramenta; um ambíguo de verdade exige
   déficit comparável ao ruído, não ao arredondamento do prompt.
2. `"predictions": [5 numbers]` no prompt induz a resposta literal
   `[5]`. A falha de previsão de B/D é, em parte, artefato do prompt.
3. Localização do grupo C falhou num caso (0.505 vs 0.452) por
   assimetria da deformação — a ferramenta também tem limite.

Correções para uma bateria do 02: prompt com exemplo de lista,
ambíguo calibrado pelo ruído, e critério de condução que exija
escolha de ferramenta adaptativa (ex.: casos onde a ferramenta certa
varia e o par estereotipado não basta).
