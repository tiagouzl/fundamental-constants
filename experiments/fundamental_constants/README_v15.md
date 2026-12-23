# FCE v1.5 — p=256 em múltiplas dissipações

## Objetivo e método

Estender a localização da bifurcação flip de período 256 além de `b=0.30`. Para cada dissipação, a semente de órbita é obtida logo acima do flip p=128: `a_seed = a_128 + 0.1*(a_128-a_64)`. Após 500.000 iterações de transiente, a órbita p=256 é corrigida por multiple shooting, tratando simultaneamente os estados iniciais dos segmentos e o parâmetro `a`.

A avaliação da dinâmica e do produto de Floquet usa `mpmath` a 80 dígitos; o corretor e as incógnitas permanecem em `float64`. São usados 8 e 16 segmentos, com checagem independente de fechamento, condição flip e período mínimo contra divisores próprios.

## Faixa publicada

`b = 0.10, 0.15, 0.20, 0.25, 0.30, 0.40`.

A escolha de sementes é uma busca numérica guiada pelos pontos p=64 e p=128 da v1.2; não é uma descoberta cega. A dissipação `b=0.35` não foi incluída: a regra simples de semente acima não encontrou uma órbita p=256 estável nas tentativas exploratórias realizadas. Isso não demonstra ausência do ramo; apenas indica que a inicialização precisa ser investigada separadamente.

## Interpretação

A tabela CSV registra os dois refinamentos por dissipação e a razão finita `(a_128-a_64)/(a_256-a_128)`. A comparação entre segmentações é um teste de robustez do corretor, não uma prova formal de existência ou unicidade. Não se usa a constante de Feigenbaum como alvo nem critério de aceitação.

Os resultados continuam sendo numéricos no mapa de Hénon. Uma razão próxima de um valor conhecido, mesmo que se mantenha em vários `b`, não constitui descoberta de constante física fundamental nem prova assintótica.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v15
PYTHONPATH=. venv/bin/pytest -q tests/test_fce_v15.py
```

Saída: `transitions_v15_p256.csv`.
