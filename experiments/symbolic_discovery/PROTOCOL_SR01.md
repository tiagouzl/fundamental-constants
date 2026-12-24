# SR-01 — regressão simbólica vs AIC (2026-12-23)

Primeiro experimento da matriz da Etapa A
(`docs/mapa-possibilidades-descoberta.md`).

## Pergunta

Busca simbólica aberta acrescenta algo ao ajuste paramétrico com
comparação por AIC quando a lei verdadeira **não** está na lista de
candidatos do AIC?

## Desenho (congelado antes de executar)

- 6 famílias de leis fora da lista do AIC (candidatos do AIC:
  lei de potência com máximo, linear, constante):
  saturação+oscilação, gaussiana+linear, racional, log+seno,
  potência fracionária com máximo, exponencial dupla.
  3 sementes por família = 18 casos. Parâmetros sorteados.
- 6 controles negativos: ruído puro, dados embaralhados, constante
  (2 cada). Resposta certa: abster-se.
- Treino: 60 pontos em [0,1], ruído sigma=0.01. Teste OOD:
  x em [-0.3,0] e [1,1.3], verdade sem ruído.
- Regressão simbólica: programação genética própria em NumPy
  (população 800, 60 gerações, operadores +,-,*,div protegida,
  sin, cos, exp, log|.|, sqrt|.|, quadrado, inverso; penalidade de
  parcimônia; otimização numérica das constantes das melhores
  expressões). Sem dependências novas — PySR/gplearn não estão no
  PC e a rede é lenta; fica registrado que este é um motor simples,
  não o estado da arte.
- Abstenção (ambos): não afirmar lei se a melhoria de BIC sobre o
  modelo constante for < 10.

## Métricas primárias

1. RMSE OOD mediano nos 18 casos (SR vs AIC) e razão entre eles.
2. Recuperação aproximada: RMSE OOD < 0.02.
3. Abstenção correta nos 6 negativos.

Resultado publicado como vier, com expressões encontradas.
