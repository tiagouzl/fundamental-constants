# SR-02 — resultados (2026-12-23)

Protocolo em `PROTOCOL_SR02.md` (`5f044dd`). Mesmos casos/sementes
do SR-01, comparação pareada. Dados em `results_sr02.json`.

## Placar

| métrica | SR-01 | SR-02 | AIC |
|---|---|---|---|
| RMSE OOD mediano | 0.251 | 0.290 | 0.233 |
| vitórias vs AIC | 5/18 | 4/18 | — |
| recuperação OOD<0.02 | 0/18 | 0/18 | 2/18 |
| tamanho mediano | 24 nós | 10.5 nós | — |
| abstenção | 6/6 | 6/6 | 6/6 |

## Leitura

A hipótese falhou pela metade: as expressões encolheram como
previsto (24 → 10.5 nós, simplificação e Pareto funcionam), mas o
OOD mediano **piorou**. A parcimônia tipo BIC, neste orçamento de
busca, subajusta: expressões curtas demais vencem a seleção antes
de a busca encontrar a forma certa, e forma curta errada extrapola
tão mal quanto forma longa errada. Um caso exp_dupla explodiu para
OOD 2.46.

Lição: parcimônia é um botão com ótimo interior, não um bem
monotônico — e o gargalo é a busca (população/gerações/operadores),
não só a seleção. Motores maduros (PySR) atacam os dois lados com
muito mais avaliações por segundo e otimização de constantes
integrada. Próximos passos honestos: varredura do coeficiente de
parcimônia com orçamento maior, ou instalar PySR e repetir o
protocolo selado. Não ajustar o botão olhando o OOD destes casos —
isso vazaria o teste; varredura exige casos novos ou validação
interna separada.
