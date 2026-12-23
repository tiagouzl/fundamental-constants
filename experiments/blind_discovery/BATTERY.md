# LH Blind Discovery 01 — pré-registro da bateria completa (2026-12-23)

Registrado antes da execução, sob o PROTOCOL.md congelado em `a0eae65`.
Critérios, prompt, modelo, temperatura e avaliador idênticos ao piloto.

- 30 casos, semente 20261225 (nova, distinta do piloto).
- 24 casos críticos: ordens 2, 4 e 6, 8 casos cada, com assimetria e
  deformação sorteadas pelo gerador.
- 6 controles negativos: 3 monótonos, 3 constantes com ruído.
- Execução em 3 fragmentos paralelos apenas por tempo de máquina;
  cada caso é independente e a ordem dos casos não afeta respostas.
- Resultado publicado como vier, com respostas brutas em
  `results_battery.json` e relatório em `RESULTS_battery.md`.
