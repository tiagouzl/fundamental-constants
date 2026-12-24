# SR-03 — evolução da busca, ablação (2026-12-23)

Desenho de Tiago. Mesmos casos, sementes, métricas e orçamento
(população 800, 60 gerações) do SR-01/02. OOD intocado até o fim.
Grupo A = SR-02 já medido (referência, não reexecutado).

Nota de precisão: o SR-02 já tinha otimização de constantes a
cada 10 gerações e simplificação básica. Os mecanismos abaixo são
intensificações, não introduções:

| grupo | alteração |
|---|---|
| A | SR-02 (referência) |
| B | otimização de constantes dos 10 melhores a cada geração |
| C | diversidade estrutural: fitness sharing por assinatura de operadores |
| D | B + C |
| E | D + simplificação forte (canonização comutativa, juntar constantes) |

Além do melhor candidato, registrar por caso: escore mediano e
melhor da população final, nº de estruturas únicas. Família
funcional correta: assinatura de operadores da expressão final
comparada à família verdadeira na análise (ex.: log+seno exige
logabs e sin presentes).

Hipótese: D/E reduzem OOD mediano vs A (0.290) sem aumentar o
tamanho mediano; abstenção mantém 6/6 por grupo.
