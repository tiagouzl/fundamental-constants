# AD-02 — resultados (2026-12-24)

> **Errata (2026-12-24):** os grupos C e D sao **invalidos**: dentro
> de cada lote, os ajustes usavam o ultimo y no lugar do y real. A
> comparacao deles com A/B nao se sustenta. Todos os grupos rodaram
> com um `simplify_strong` defeituoso, que podia alterar expressoes.
> Correcao: `PROTOCOL_AD02B.md`; resultados em `RESULTS_AD02B.md`.

Protocolo em `PROTOCOL_AD02.md` (`90b08db`). 12 casos de famílias
inéditas + 3 negativos por grupo. Dados em `results_ad02.json`.

## Placar

| grupo | OOD mediano | recuperação | explosões | pior caso | abstenção |
|---|---|---|---|---|---|
| A aleatória | 0.107 | 1/12 | 0 | 0.760 | 3/3 |
| B uniforme | **0.068** | 2/12 | 1 | 1.002 | 3/3 |
| C divergência (biblioteca) | 0.078 | 2/12 | 0 | 0.668 | 3/3 |
| D informação (biblioteca) | 0.167 | 0/12 | 0 | 0.728 | 3/3 |
| E divergência (simbólica) | 0.242 | 0/12 | 0 | 0.721 | 2/2* |

\* O último caso negativo do E abortou com IndexError no motor
simbólico (árvore malformada da simplificação forte); registrado
como falha, não reexecutado.

## Leitura

Sob ignorância estrutural, a vantagem da aquisição ativa do
AD-01 **não se repetiu**: uniforme venceu, divergência ficou em
segundo, informação e divergência simbólica foram piores que
aleatória. Interpretação: no AD-01, as hipóteses eram boas o
suficiente para a divergência apontar pontos discriminantes;
aqui, com hipóteses erradas (biblioteca distante ou expressões
simbólicas medíocres), a divergência aponta onde os erros
discordam, não onde a verdade se revela — e concentra consultas
em regiões extremas que prejudicam o ajuste final.

Isso delimita o AD-01 sem anulá-lo: aquisição ativa ajuda quando
o conjunto de hipóteses contém explicações próximas da verdade.
Sob ignorância, cobertura uniforme é o baseline forte a bater.
A pergunta seguinte é como gerar hipóteses boas o bastante —
invariantes (AD-03) ou motor simbólico maduro — para a aquisição
voltar a pagar.
