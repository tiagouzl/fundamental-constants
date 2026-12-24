# LH Blind Discovery 02 v2 — piloto com parada e economia (2026-12-23)

Revisão após piloto e bateria do 02 (resultados preservados intactos).
Pergunta decisiva: o modelo toma decisões de investigação que produzem
resultado melhor do que a ferramenta sozinha?

## Novidades em relação à bateria

1. **Parada**: a cada rodada o modelo escolhe uma ferramenta ou
   `stop`. Grupo B: no máximo 1 rodada. Grupo D: até 3 rodadas,
   podendo parar quando julgar suficiente.
2. **Dimensão pré-definida para superar o grupo C — economia de
   consultas**: o grupo C executa 3 ajustes (comparação completa).
   B/D superam C em economia se chegarem à conclusão correta
   (localização+ordem nos críticos; abstenção nos negativos) com
   **≤1 chamada de ferramenta**. Precisão e abstenção continuam
   medidas pelos critérios do protocolo 02.
3. **Justificativa verificável**: a justificativa precisa citar um
   valor numérico de RMSE ou AIC que apareça nos resultados das
   ferramentas recebidos (conferência numérica, tolerância de
   arredondamento), não apenas mencionar as palavras.

## Casos

6 casos inéditos, semente 20261228: ordens 2, 4, 6; monótono;
constante; ambíguo calibrado pelo ruído (déficit 0.00015, sigma
1e-4). Prompt de previsão corrigido, menu sem `compare_models`,
execução sequencial, temperatura 0, Little Hawk intacto.
Critérios por caso idênticos aos anteriores. Registrado antes de
executar; resultado publicado como vier.
