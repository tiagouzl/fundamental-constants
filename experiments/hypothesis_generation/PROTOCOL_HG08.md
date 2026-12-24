# HG-08 — validacao contra busca aleatoria e nulo (2026-12-24)

Critica externa incorporada. 12 familias novas x 4 tarefas =
48, geradores nao usados no desenvolvimento HG.
Mecanismos: A gramatica condicionada (HG-06 B), B busca
aleatoria mesma gramatica/orcamento (expressoes sorteadas),
C kernel. Controle nulo: 30 tarefas embaralhadas/ruido,
limite aceito <=3 falsos positivos (abstencao BIC).
Regra dura: continuar so se A vencer B em recuperacao
pareada com ganho >=10 pontos percentuais E mediana OOD de
A <= kernel E nulo dentro do limite. Qualquer outro
resultado, inclusive inconclusivo: encerrar a arquitetura.
