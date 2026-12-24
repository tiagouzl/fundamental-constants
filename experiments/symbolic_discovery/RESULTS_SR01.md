# SR-01 — resultados (2026-12-23)

Protocolo em `PROTOCOL_SR01.md` (`caaf4ae`), registrado antes de
executar. 18 casos de leis fora da lista do AIC + 6 negativos.
Dados e expressões em `results_sr01.json`.

## Placar

| métrica | regressão simbólica (GP próprio) | AIC paramétrico |
|---|---|---|
| RMSE OOD mediano | 0.251 | 0.233 |
| vitórias por caso | 5/18 | 13/18 |
| recuperação aproximada (OOD<0.02) | 0/18 | 2/18 |
| abstenção nos negativos | 6/6 | 6/6 |

Por família (OOD SR vs AIC): a busca simbólica venceu em log+seno
(0.115/0.556/0.183 contra 0.432/0.516/1.595) e perdeu nas demais,
sobretudo potência fracionária — onde o candidato do AIC, mesmo com
ordem livre, quase contém a verdade.

## Leitura

O motor genético simples **não** bateu o AIC. O modo de falha é o
clássico da literatura: *bloat* — expressões medianas de 24 nós,
ajuste razoável dentro do domínio, desastre fora dele. A penalidade
de parcimônia (1e-5/nó) foi fraca demais e a otimização de
constantes só no fim chega tarde. A abstenção funcionou nos dois
métodos (6/6), inclusive nos embaralhados, onde a expressão era
gigantesca mas o BIC não passou o limiar.

Isto não condena a regressão simbólica — condena este motor simples
nestes parâmetros, como o protocolo registrou. O que a literatura
usa e falta aqui: frente de Pareto complexidade/erro em vez de
penalidade única, otimização de constantes durante a evolução,
simplificação algébrica, e motores maduros (PySR/Operon). Próxima
iteração honesta, nesta ordem: (1) Pareto + parcimônia forte +
simplificação no motor próprio; (2) instalar PySR quando a rede
permitir e repetir o mesmo protocolo selado.
