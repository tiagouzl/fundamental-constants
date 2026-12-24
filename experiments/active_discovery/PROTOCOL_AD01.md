# AD-01 — estratégias de aquisição (2026-12-24)

Desenho de Tiago. O sistema escolhe onde observar.

- Casos: as 6 famílias do SR (3 sementes cada) + 6 negativos
  (ruído, embaralhado, constante ×2). Gerador oculto.
- Dados iniciais: 20 pontos em [0,1], ruído sigma=0.01.
- Orçamento: 20 consultas ao oráculo, x candidato em grade
  [-0.3, 1.3] passo 0.02. Oráculo devolve y com ruído.
- Hipóteses concorrentes (biblioteca genérica, sem a combinação
  exata de nenhuma família geradora): constante, linear,
  potência com máximo, exponencial+constante, gaussiana+linear,
  racional, log+linear, seno+linear. Ajuste por mínimos
  quadrados, pesos por BIC.
- Estratégias: A aleatória, B uniforme (grade espaçada),
  C maior divergência entre hipóteses (variância ponderada das
  previsões), D maior incerteza (variância ponderada + distância
  aos pontos já observados), E ganho esperado de informação
  (redução esperada da entropia sobre hipóteses, simulando y).
- Avaliação: RMSE em teste separado x em [-0.5,-0.3]∪[1.3,1.6]
  (nunca consultável), modelo escolhido vs família, abstenção
  nos negativos (BIC vs constante < 10), cauda de erros.

Hipótese: C/D/E superam A/B em RMSE mediano com o mesmo orçamento.
