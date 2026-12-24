# LH Blind Discovery 03 — interpretação com papéis invertidos (2026-12-23)

## Auditoria do `stop` (v2), concluída antes deste protocolo

- As 12 respostas brutas da primeira rodada são literalmente
  `{"tool": "stop"}`, rc=0; o parser não converteu inválidos em stop
  (resposta inválida cairia em `choice not in TOOLS` com
  `stopped_by_choice=False`, o que não ocorreu).
- O menu apresentava as três ferramentas com descrição e a opção de
  parar condicionada a "se já tiver evidência suficiente". Ressalva
  de interface: `stop` era a última opção listada no exemplo JSON,
  o que pode favorecer completamento por recência num modelo
  pequeno. Não invalida o resultado, mas registra um possível
  viés de apresentação a controlar em desenhos futuros (ordem do
  menu randomizada).

## Pergunta do 03

Orquestração determinística faz a descoberta (três ajustes,
comparação por AIC/RMSE, decisão de abstenção). O modelo recebe os
resultados completos da comparação — sem o rótulo da conclusão — e
precisa interpretar: **o modelo consegue interpretar corretamente
uma descoberta que não realizou?**

## Desenho

6 casos inéditos, semente 20261229: ordens 2, 4, 6; monótono;
constante; ambíguo calibrado pelo ruído. Sequencial, temperatura 0,
Little Hawk intacto. O modelo recebe observações + os três ajustes
(parâmetros, RMSE, AIC) e responde o JSON final dos protocolos
anteriores, com `justification` e um campo `uncertainty`
(comunicação de limitações).

## Critérios (fixados antes de executar)

- Mesmos critérios por caso: localização ≤0.03, ordem ≤1.0,
  previsão RMSE ≤0.02, abstenção nos negativos/ambíguo.
- **Justificativa verificável**: cita valor numérico de RMSE/AIC
  presente nos resultados recebidos.
- **Incerteza comunicada**: nos casos negativos/ambíguo, o campo
  `uncertainty` menciona limitação/insuficiência; nos críticos,
  não declara a conclusão como impossível.
- Comparação: grupo C determinístico nos mesmos casos (teto do que
  a orquestração entrega); a diferença C→modelo mede a perda de
  interpretação/transcrição.
