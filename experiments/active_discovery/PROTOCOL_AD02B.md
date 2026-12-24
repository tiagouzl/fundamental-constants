# AD-02b — AD-02 corrigido (congelar antes de rodar)

Mesmo desenho do `PROTOCOL_AD02.md`: familias, grupos A-E,
orcamento, avaliacao e hipotese. Mudancas:

- C e D reajustam dentro do lote com o y real do oraculo (o
  AD-02 repetia o ultimo y).
- `simplify_strong` corrigido (afeta a busca simbolica final de
  todos os grupos).
- Sementes novas 20261791+. Todos os grupos sao reexecutados.
- Pontos repetidos continuam permitidos, como no AD-02.

Saida: `results_ad02b.json`. O AD-02 original nao e alterado.

## Notas pos-execucao (2026-12-24)

- **RNG:** no AD-02b o ruido do oraculo e sorteado a cada consulta
  (`observe` dentro do lote); no AD-02 os 5 ruidos do lote eram
  sorteados depois. A sequencia do RNG difere alem do y real.
- **Congelamento:** `NEW_FAMILIES`, `SR_FLAGS` e `sample_new_params`
  foram copiados de `ad02.py` para `ad02b.py` apos a execucao
  (comportamento identico). Permanecem importados `ad01.choose`,
  `ad01.fit_models` e o motor `sr03`.
