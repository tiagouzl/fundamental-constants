# HD-03 — resultados (2026-12-24)

> **Ressalva (2026-12-24):** o mecanismo B (busca simbolica) rodou
> com um `simplify_strong` defeituoso, que podia quebrar ou alterar
> expressoes durante a busca. O numero de B descreve a expressao
> final avaliada, mas a busca pode ter sido desviada; reexecucao
> nao foi medida. Os mecanismos A/C/D e a escolha de E (A, C ou D)
> nao passam pelo motor simbolico e nao sao afetados. Corrigido em
> `sr03.py`/`sr04.py` (`1920b3e`).

Protocolo em `PROTOCOL_HD03.md` (`40897b9`). 16 casos fora do
repertório + 3 negativos, sementes novas; abstenção 3/3.

| mecanismo | OOD mediano | recuperação | pior caso |
|---|---|---|---|
| A kernel | 0.078 | 1/16 | 0.235 |
| B simbólica | 0.175 | 3/16 | 8.949 |
| C invariantes | 0.087 | 3/16 | 0.530 |
| D estrutural | 0.083 | 2/16 | 0.321 |
| E seletivo | 0.078 | 2/16 | 0.235 |

## Leitura

Nesta bateria todos os mecanismos empatam na mediana (~0.08,
exceto simbólica); o seletivo escolheu quase sempre o kernel
(16/19), porque erro nas bordas do treino favorece quem interpola.
A geração estrutural por transformações não descobriu leis novas
(2/16) nem venceu o kernel. Conclusão da linha HD: restrição
estrutural ajuda quando o repertório é próximo (HD-01), ajuda
pouco fora dele (HD-02), e geração sem repertório ainda não
produz estrutura correta de forma confiável (HD-03). O gargalo
segue sendo gerar hipóteses, não escolhê-las.
