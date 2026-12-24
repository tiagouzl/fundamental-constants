# HG-08b — HG-08 corrigido (2026-12-24)

Mesmas 12 familias, sementes novas 20261701+, 48 tarefas +
30 nulos. Centro inferido dos dados (assimetria), nao
verdadeiro. A e B recebem u=x-centro E u2=(x-centro)^2.
Kernel sem centro. Limiar de recuperacao OOD<0.02 registrado
aqui. Regra dura identica: continuar so se A vencer B em
recuperacao com ganho >=10pp E mediana A <= kernel E nulo
<=3 falsos positivos. Caso contrario arquitetura encerrada.
