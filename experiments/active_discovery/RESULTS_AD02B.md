# AD-02b — resultados (2026-12-24)

Protocolo em `PROTOCOL_AD02B.md` (`1920b3e`). Mesmo desenho do
AD-02: 12 casos de famílias inéditas + 3 negativos por grupo,
20 consultas em 4 lotes de 5. Correções: C e D reajustam dentro do
lote com o `y` real do oráculo; `simplify_strong` corrigido; sementes
novas `20261791+`. Dados em `results_ad02b.json` (75/75 registros).

Nota de engine: os resultados foram gerados com o código de
`1920b3e`. O endurecimento posterior de `simplify`/`simplify_strong`
(preservar `div a/a` em `x = 0` e validar aridade) pode alterar
reexecuções em casos raros; os números publicados não foram refeitos.

## Placar

| grupo | OOD mediano | recuperação | explosões | pior caso | abstenção |
|---|---|---|---|---|---|
| A aleatória | 0.302 | 0/12 | 0 | 0.848 | 3/3 |
| B uniforme | 0.189 | 0/12 | 0 | 0.922 | 3/3 |
| C divergência (biblioteca) | 0.090 | 1/12 | 0 | 0.673 | 3/3 |
| D informação (biblioteca) | **0.055** | 1/12 | 0 | 0.643 | 3/3 |
| E divergência (simbólica) | 0.117 | 0/12 | 0 | **0.641** | 3/3 |

## Leitura

Com o `y` real no lote e o simplificador corrigido, as estratégias
ativas C, D e E ficaram abaixo de A e B na mediana OOD e no pior caso.
D teve a melhor mediana (0.055); C ficou em segundo (0.090); E, sem
biblioteca próxima, ficou em 0.117, ainda melhor que uniforme e
aleatória. Não houve explosões em nenhum grupo e os 3/3 negativos
abstiveram em todos.

A recuperação, porém, continua rara: só C e D tiveram 1/12 caso com
OOD < 0.02, e E teve 0/12. A hipótese do AD-02 ("C/D/E superam A/B")
se sustenta na mediana e no pior caso, não no critério de recuperação.

A conclusão antiga de que "uniforme vence" não se reproduziu nesta
rodada, mas a comparação numérica direta com `RESULTS_AD02.md` não
isola correção e semente: os próprios A e B mudaram muito
(A 0.107 → 0.302; B 0.068 → 0.189), e o AD-02 tinha C/D inválidos e
`simplify_strong` defeituoso em todos os grupos. Ler os dois placares
lado a lado é descritivo, não um teste de efeito.

Como no AD-02, consultas repetidas continuam permitidas; o efeito
delas não foi medido nesta rodada (ver ressalva do AD-01).
