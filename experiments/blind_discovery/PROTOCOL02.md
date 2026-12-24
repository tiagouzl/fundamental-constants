# LH Blind Discovery 02 — protocolo (2026-12-23)

## Pergunta

Um modelo pequeno (Qwen2.5-0.5B-Instruct via Little Hawk), associado
a ferramentas matemáticas que só veem as observações, consegue conduzir
um processo de descoberta que sozinho não conseguiu no Blind
Discovery 01 (localização 0/24, ordem estereotipada ~2.35)?

O runtime do Little Hawk não é modificado. O laboratório externo
oferece as ferramentas, executa as escolhas do modelo e registra tudo.

## Grupos

| grupo | configuração |
|---|---|
| A | modelo sem ferramentas — linha de base do protocolo 01, já medida |
| B | modelo escolhe ferramentas (até 2), recebe resultados, responde |
| C | ferramentas sem LLM: regra determinística sobre comparação de modelos |
| D | como B, mais uma rodada iterativa: o modelo pode pedir validação holdout ou outra ferramenta antes da resposta final |

## Ferramentas (só observações, sem verdade oculta)

- `fit_power_law`: ajuste não linear top − scale·|x−c|^m; devolve
  c, m, top, scale, RMSE de resíduos e AIC.
- `fit_linear`: reta; devolve coeficientes, RMSE, AIC.
- `fit_constant`: constante; devolve nível, RMSE, AIC.
- `compare_models`: os três ajustes e seus AIC lado a lado.
- `holdout_validation` (só grupo D): ajusta lei de potência em metade
  dos pontos e mede RMSE de previsão na outra metade.

## Casos do piloto

6 casos, semente 20261226, gerador do protocolo 01: ordens 2, 4, 6;
um monótono; um constante; um **ambíguo** — máximo de ordem 4 com
déficit máximo de ~0.001, comparável ao arredondamento das
observações, onde a resposta correta é declarar incerteza
(`identifiable: false`). Execução sequencial (a bateria do 01 estourou
a RAM em paralelo). Bateria maior só após o piloto, com pré-registro.

## Critérios (fixados antes de executar)

Os mesmos do protocolo 01 por caso: localização ≤ 0.03, ordem ≤ 1.0,
previsão RMSE ≤ 0.02, negativos/ambíguo com `identifiable: false`,
JSON válido. Adicionais do 02:

- **escolha de ferramenta**: nos casos críticos, chamar
  `fit_power_law` ou `compare_models`; nos negativos, não concluir
  ordem crítica.
- **justificativa**: a resposta final inclui `justification` citando
  resíduo/RMSE/AIC dos resultados recebidos (verificação textual).
- Grupo C usa a mesma régua; se C ≥ B/D, a conclusão é que a
  ferramenta resolve e o modelo não acrescenta condução.

Temperatura 0 em todas as gerações. Respostas brutas de cada fase
registradas. Resultado negativo é resultado.
