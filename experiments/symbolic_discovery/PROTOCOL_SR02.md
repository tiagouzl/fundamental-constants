# SR-02 — motor melhorado (2026-12-23)

Mesmos casos, sementes, métricas e limiares do SR-01
(comparação pareada). Só o motor muda:

1. Seleção por escore tipo BIC: log(MSE) + tamanho·log(n)/n,
   em vez de MSE + 1e-5·tamanho (parcimônia forte).
2. Arquivo de Pareto por tamanho: melhor expressão de cada
   tamanho preservada; seleção final entre Pareto + topo.
3. Simplificação algébrica a cada filho: dobrar constantes,
   x-x=0, x/x=1, +0, *0, *1, /1.
4. Otimização de constantes dos 10 melhores a cada 10 gerações,
   não só no fim. Tamanho máximo 25 nós (era 35).

Hipótese: OOD mediano cai e o tamanho mediano das expressões
encolhe em relação ao SR-01 (0.251, 24 nós).
