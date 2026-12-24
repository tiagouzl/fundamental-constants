# HD-01 — resultados (2026-12-24)

> **Ressalva (2026-12-24):** os mecanismos B (busca simbolica) e D
> (hibrido, media de A+B+C) rodaram com um `simplify_strong`
> defeituoso, que podia quebrar ou alterar expressoes durante a
> busca. Os numeros de B/D descrevem as expressoes finais avaliadas,
> mas a busca pode ter sido desviada; reexecucao nao foi medida.
> Corrigido em `sr03.py`/`sr04.py` (`1920b3e`).

Protocolo em `PROTOCOL_HD01.md` (`bf41d04`). 12 casos de famílias
inéditas + 3 negativos; abstenção 3/3 em todos os mecanismos.

| mecanismo | OOD mediano | recuperação | pior caso |
|---|---|---|---|
| A numérico flexível (kernel) | 0.115 | 1/12 | 0.372 |
| B busca simbólica | 0.216 | 0/12 | 0.858 |
| C invariantes | **0.030** | **5/12** | 0.702 |
| D híbrido (média) | 0.089 | 0/12 | 0.516 |

## Leitura

Restringir por invariantes observáveis (saturação, simetria,
escala, periodicidade) venceu com folga: mediana 4–7× menor que
os demais e única recuperação consistente. O kernel flexível
interpola bem mas extrapola para a média; a busca simbólica segue
fraca sob ignorância; a média híbrida dilui o mecanismo bom com os
ruins — combinação precisa ser seletiva (HD-02), não média cega.
Ressalva: os modelos restritos do C (tanh, gaussiana, potência)
são próximos de algumas famílias geradoras — como no AD-01, parte
da vantagem pode ser repertório, não detecção de invariante.
Teste seguinte: famílias onde nenhum modelo restrito é próximo.
