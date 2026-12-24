# HD-01 — geração independente de hipóteses (2026-12-24)

Desenho de Tiago. Famílias inéditas do AD-02 (6×2 sementes) + 3
negativos. Treino: 40 pontos uniformes em [-0.3,1.3], σ=0.01.
Teste OOD em [-0.5,-0.3]∪[1.3,1.6].

- A numérico flexível: regressão kernel RBF (ridge) com
  hiperparâmetros por validação cruzada interna.
- B busca simbólica SR-03 E.
- C invariantes: detecta periodicidade (FFT dos resíduos),
  simetria e saturação; escolhe modelo restrito compatível
  (seno+linear, gaussiana, tanh) por BIC entre os compatíveis.
- D híbrido: média das previsões A+B+C.

Métricas: OOD mediano, recuperação, explosões, abstenção
(negativos: A/C por BIC vs constante; B idem SR; D maioria).
