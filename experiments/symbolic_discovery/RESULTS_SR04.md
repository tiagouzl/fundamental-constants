# SR-04 — resultados (2026-12-23)

> **Ressalva (2026-12-24):** todos os grupos (B-E) rodaram com um
> `simplify_strong` defeituoso, que podia quebrar ou alterar
> expressoes durante a busca simbolica. Os numeros gravados
> descrevem as expressoes finais avaliadas, mas a busca pode ter
> sido desviada; reexecucao nao foi medida. O baseline A (E do
> SR-03) sofre a mesma ressalva. Corrigido em `sr03.py`/`sr04.py`
> (`1920b3e`).

Protocolo em `PROTOCOL_SR04.md` (`0b0849c`). A = SR-03 E.
Dados em `results_sr04.json`.

## Placar (18 casos + 6 negativos por grupo)

| grupo | OOD mediano | vitórias | recuperação | explosões OOD>1 | assinatura estrutural | tamanho | abstenção |
|---|---|---|---|---|---|---|---|
| A (SR-03 E) | 0.234 | 7/18 | 0/18 | 1 | 1/15 | 11 | 6/6 |
| B composicional | 0.293 | 4/18 | 0/18 | 3 | 3/15 | 11.5 | 6/6 |
| C semântico | 0.241 | 6/18 | 0/18 | 2 | 3/15 | 16.5 | 6/6 |
| D ilhas | 0.288 | 4/18 | 0/18 | 1 | 2/15 | 8 | 6/6 |
| E B+C+D | 0.308 | 8/18 | 1/18 | 0 | 1/15 | 15.5 | 6/6 |

(Assinatura estrutural: operadores-chave da família presentes na
expressão final, 15 casos com assinatura definida.)

## Leitura

Resultado misto, sem vencedor claro. Nenhum mecanismo isolado
melhorou a mediana do A; B e D pioraram. O E combinado teve mais
vitórias (8/18), a primeira recuperação aproximada da linha
(1/18) e zero explosões, mas a pior mediana (0.308) — distribuição
mais polarizada: acerta mais casos, erra pior nos outros.

Em log+seno, continua verdade o achado do SR-03: nenhuma
expressão final, em nenhum grupo, contém logabs+sin juntos.
A hipótese composicional, nesta implementação e orçamento, não
fez a combinação emergir. Assinaturas estruturais seguem raras
(1–3/15).

Conclusão honesta: empilhar mecanismos sobre este motor atingiu
retorno decrescente. As alavancas restantes são de outra natureza:
motor maduro (PySR), orçamento de avaliações muito maior, ou —
como Tiago propôs — a segunda linha de experimentação ativa:
dados novos escolhidos para discriminar lei verdadeira de
aproximações podem valer mais que busca melhor nos mesmos dados.
