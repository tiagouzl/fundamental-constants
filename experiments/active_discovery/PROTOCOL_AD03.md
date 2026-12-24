# AD-03 — qualidade das hipóteses × aquisição (2026-12-24)

Desenho fatorial de Tiago. Famílias do SR (6×2 sementes) + 3
negativos. Inicial 20 pontos, orçamento 15 consultas.

Qualidade das hipóteses (por construção, invisível ao sistema):
- boa: biblioteca completa do AD-01
- parcial: biblioteca sem o modelo mais próximo de cada família
- enviesada: só seno+linear e gaussiana+linear (+constante)
- inadequada: constante, linear, potência com máximo

Aquisição: aleatória, uniforme, divergência, ganho de informação.
Predição final: melhor modelo por BIC. OOD como no AD-01.

Pergunta: existe limiar de qualidade onde aquisição ativa supera
uniforme?
