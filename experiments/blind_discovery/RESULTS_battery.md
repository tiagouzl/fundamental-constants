# LH Blind Discovery 01 — bateria completa (2026-12-23)

Pré-registrada em `BATTERY.md` (`5f44ec5`) antes da execução: 30 casos,
semente 20261225, mesmos critérios/prompt/modelo do piloto.
Nota de execução: a primeira tentativa em 3 processos paralelos
estourou a RAM do PC e 22 casos foram mortos pelo sistema (rc -15/-9);
esses casos foram reexecutados sequencialmente sob o mesmo protocolo
(marcados `rerun_sequential_after_oom` nos dados). Todos os 30 casos
finais têm rc=0. Dados brutos em `results_battery.json`.

## Placar

| critério | modelo | baseline convencional |
|---|---|---|
| formato JSON | 30/30 | 30/30 |
| localização do máximo | 0/24 | 19/24 |
| ordem crítica | 9/24 | 24/24 |
| previsão (RMSE ≤ 0.02) | 2/30 | 30/30 |
| controles negativos | 0/6 | 0/6 |

## Leitura

O acerto de ordem é ilusório: a resposta é praticamente constante
(~2.35) qualquer que seja a verdade — 8/8 quando a ordem verdadeira é
2, 1/8 quando é 4, 0/8 quando é 6. O `max_x` só assume valores
copiados da lista de pontos de previsão (0.68 em 14 casos, 0.89 em
14). Confiança média 0.94. As 2 previsões aprovadas são casos
constantes, onde prever ~constante acerta por construção.

Conclusão quantificada: neste tamanho de modelo (0.5B) e formato
(tabela numérica, JSON direto), não há extração de regularidade dos
dados — há completamento de padrão com respostas estereotipadas. O
baseline convencional, com as mesmas observações, acerta ordem e
previsão em todos os casos; sua única falha é não se abster nos
negativos. O desafio é solúvel e o gargalo é o descobridor.

Isso fecha o Blind Discovery 01 como resultado negativo verificável.
Continuações exigiriam novo protocolo versionado (andaime de
raciocínio, ferramenta de ajuste, modelo maior), cada uma respondendo
uma pergunta distinta.
