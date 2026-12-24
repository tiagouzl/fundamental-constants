# HD-02 — resultados (2026-12-24)

> **Ressalva (2026-12-24):** o mecanismo B (busca simbolica) rodou
> com um `simplify_strong` defeituoso, que podia quebrar ou alterar
> expressoes durante a busca. O numero de B descreve a expressao
> final avaliada, mas a busca pode ter sido desviada; reexecucao
> nao foi medida. Corrigido em `sr03.py`/`sr04.py` (`1920b3e`).

Protocolo em `PROTOCOL_HD02.md` (`9b5cc0c`). 16 casos fora do
repertório (incl. 4 adversariais) + 3 negativos; abstenção 3/3.

| mecanismo | OOD mediano | recuperação | adversariais |
|---|---|---|---|
| A kernel | 0.079 | 1/16 | 0.072–0.209 |
| B simbólica | 0.214 | 2/16 | 0.027–0.296 |
| C invariantes | **0.059** | 1/16 | 0.041–0.164 |

## Leitura

C sobrevive fora do repertório, mas a vantagem encolhe muito:
de 0.030 vs 0.115 (HD-01) para 0.059 vs 0.079. Ou seja, boa parte
do HD-01 era repertório próximo das geradoras; resta um ganho
real porém modesto da restrição estrutural, inclusive nos
adversariais, onde C foi o melhor dos três. Recuperação caiu
para 1/16: sem família próxima, restringir ajuda a extrapolar,
não a descobrir a lei. Próximo passo honesto: HD-03 combinação
seletiva (escolher mecanismo por validação) e/ou repertório de
invariantes aprendido, não fixo.
