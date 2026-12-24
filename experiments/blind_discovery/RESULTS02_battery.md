# LH Blind Discovery 02 — bateria (2026-12-23)

Pré-registrada em `BATTERY02.md` (`c5a588c`) com as correções de
desenho do piloto. 12 casos sequenciais, grupos B/C/D. Dados em
`results02_battery.json`.

## Placar

| critério | B | C | D |
|---|---|---|---|
| localização (6 críticos) | 4/6 | 5/6 | 4/6 |
| ordem crítica | 6/6 | 6/6 | 6/6 |
| previsão | 0/12 | 12/12 | 0/12 |
| negativos + ambíguos | 0/6 | 5/6 | 0/6 |
| escolha adaptativa de ferramenta | 6/12 | — | 6/12 |
| justificativa citando RMSE/AIC | 0/12 | — | 0/12 |

## Leitura

As correções de desenho funcionaram como teste — e o resultado ficou
mais nítido, não melhor:

- **Escolha de ferramenta não é adaptativa**: o modelo escolheu
  `fit_power_law` nos 12 casos, inclusive monótonos, constantes e
  ambíguos. Os 6 acertos são os casos críticos, onde o estereótipo
  coincide com a resposta. No grupo D, sempre `holdout_validation`
  em seguida.
- **Ordem vem da ferramenta** (6/6, copiada do ajuste), localização
  melhora mas ainda degrada a transcrição (4/6 contra 5/6 do grupo C,
  com `max_x=0.68` estereotipado reaparecendo).
- **Previsão continua 0/12** mesmo sem o artefato `[5 numbers]`:
  respostas `[5]`, `[None]` ou sequências plausíveis sem relação com
  o ajuste. A falha era do modelo, não só do prompt.
- **Nunca se abstém** (0/6), incluindo ambíguos calibrados pelo
  ruído, onde até a regra de AIC do grupo C se abstém em 5/6.
- Nenhuma justificativa cita RMSE/AIC.

Conclusão do Blind Discovery 02: neste tamanho, dar ferramentas ao
modelo melhora a extração de um parâmetro (ordem) por transcrição,
mas não produz condução de investigação — escolha, abstenção,
justificativa e previsão seguem estereotipadas. O sistema que
"descobre" aqui é a ferramenta mais a regra de comparação (grupo C);
o LLM, como orquestrador, hoje subtrai em vez de somar. Um próximo
passo honesto seria inverter os papéis — orquestração determinística
com o modelo só redigindo — ou testar um modelo maior sob o mesmo
protocolo, para medir onde a condução aparece.
