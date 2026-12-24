# SR-03 — resultados (2026-12-23)

> **Ressalva (2026-12-24):** o grupo E rodou com um `simplify_strong`
> defeituoso, que podia quebrar ou alterar expressoes durante a busca
> simbolica. Os numeros gravados descrevem as expressoes finais
> avaliadas, mas a busca pode ter sido desviada; reexecucao nao foi
> medida. Grupos B-D nao usaram simplificacao forte e nao sao
> afetados. Corrigido em `sr03.py`/`sr04.py` (`1920b3e`).

Protocolo em `PROTOCOL_SR03.md` (`127f51d`). A = SR-02.
Dados em `results_sr03.json` (B–E).

## Placar (18 casos + 6 negativos por grupo)

| grupo | OOD mediano | vitórias vs AIC | tamanho mediano | estruturas únicas (mediana) | abstenção |
|---|---|---|---|---|---|
| A (SR-02) | 0.290 | 4/18 | 10.5 | — | 6/6 |
| B constantes/geração | 0.315 | 5/18 | 14 | 262 | 6/6 |
| C diversidade | 0.266 | 4/18 | 10 | 392 | 6/6 |
| D = B+C | 0.265 | 8/18 | 11.5 | 391 | 6/6 |
| E = D+simplif. forte | 0.234 | 7/18 | 11 | 427 | 6/6 |
| AIC | 0.233 | — | — | — | 6/6 |

Recuperação aproximada (OOD<0.02): 0/18 em todos os grupos.

## Leitura

Os mecanismos somam, mas nenhum sozinho resolve: B isolado piora
a mediana (constantes otimizadas cedo demais fixam estruturas
medíocres), C isolado melhora pouco, D dobra as vitórias, e E
empata a mediana com o AIC (0.234 vs 0.233) — primeira vez que o
motor simbólico alcança o paramétrico nestes casos, ainda sem
superá-lo e sem recuperar nenhuma lei.

Família log+seno: a busca vence o AIC nos três casos em quase
todos os grupos, mas **nenhuma expressão final contém logabs+sin
juntos** — a vitória vem de formas alternativas que aproximam,
não da família verdadeira. Resposta parcial à pergunta de Tiago:
a busca encontra aproximações úteis fora do repertório do AIC,
mas ainda não demonstra descobrir a família funcional correta.

Riscos registrados: explosões OOD ocasionais (um caso E com
5719, casos C/D de log+seno ~3) — mediana esconde cauda; qualquer
uso real exige trava de plausibilidade na extrapolação.
