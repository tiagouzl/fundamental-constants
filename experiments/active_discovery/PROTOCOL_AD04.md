# AD-04 — seleção adaptativa da estratégia (2026-12-24)

Desenho de Tiago. Mesmas condições do AD-03 (qualidades boa/
parcial/enviesada/inadequada invisíveis ao sistema, famílias SR
6×2 + 3 negativos, orçamento 15), sementes novas.

Grupos: A sempre aleatória, B sempre uniforme, C sempre
divergência, D adaptativa por indicadores, E oráculo (conhece a
qualidade: boa→uniforme, demais→divergência; teto experimental).

Regra do D, congelada antes da execução, só com indicadores
observáveis nos dados iniciais: se o melhor modelo já explica os
dados (RMSE de treino < 0.02) e domina os pesos BIC (peso > 0.9),
as hipóteses parecem boas → uniforme; senão → divergência.
Registra a escolha por caso para verificar se escolhe uniforme
quando ativa não ajuda e divergência quando ajuda.
