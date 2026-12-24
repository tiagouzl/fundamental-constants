# HD-04 — geração por experimentos discriminantes (2026-12-24)

Desenho de Tiago. Famílias do HD-02 (fora do repertório) +
negativos. Inicial 20 pontos em [0,1], orçamento 20 consultas
em [-0.3,1.3] (região de teste [-0.5,-0.3]∪[1.3,1.6] nunca
consultável). Hipóteses concorrentes: kernel, invariantes e
estrutural (HD-03), reajustadas a cada lote de 5.
Grupos: A aleatória, B uniforme, C divergência entre os três
mecanismos. Predição final: mecanismo de menor erro nas bordas
do treino ampliado. Métricas: OOD, recuperação, abstenção.
