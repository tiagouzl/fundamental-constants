# FCE v1.4 — extensão exploratória até p=256

## Resultado

Após validar p=128 por uma formulação independente de multiple shooting (v1.3), foi possível localizar a bifurcação flip de período 256 no mapa de Hénon para `b=0.30`.

- Parâmetro inicial de órbita estável: `a=1.058040`, obtido por exploração local acima do flip p=128.
- Burn-in: 500.000 iterações.
- Período mínimo testado: 256, contra divisores próprios `1,2,4,8,16,32,64,128`.
- Formulação: multiple shooting, com 8, 16 e 32 segmentos; todos os estados de seção e o parâmetro `a` são corrigidos conjuntamente.
- Precisão da avaliação de dinâmica/Floquet: 80 dígitos decimais; incógnitas e corretor SciPy permanecem em `float64`.

| Segmentos | a_flip | Resíduo multiple shooting | Fechamento direto | Resíduo flip |
|---:|---:|---:|---:|---:|
| 8 | 1,05804592305691 | 3,24e-9 | 1,87e-13 | 3,06e-9 |
| 16 | 1,05804592305691 | 3,54e-9 | 1,67e-13 | 3,42e-9 |
| 32 | 1,05804592305691 | 3,46e-9 | 2,00e-13 | 3,34e-9 |

A amplitude de `a_flip` entre as três segmentações é `1,78e-15`. Todos os resultados passam a verificação de período mínimo.

## Razão de escala finita

Com os pontos da v1.2 em `b=0.30` (`a_64=1.057980893180692`, `a_128=1.058034452143616`) e o ponto p=256 desta versão (`a_256=1.05804592305691`), a razão finita é:

`(a_128-a_64)/(a_256-a_128) ≈ 4,669110606`.

É uma única estimativa finita em um único valor de dissipação. Não é evidência suficiente para declarar convergência assintótica ou universalidade, e o valor de Feigenbaum não foi usado como alvo do solucionador nem como critério de aceitação.

## Limitações

- A semente de p=256 foi obtida por exploração da janela estável logo acima da bifurcação p=128; a localização não é cega.
- A validação entre segmentações verifica estabilidade da solução numérica, mas não é uma prova formal de existência/unicidade.
- Os pontos p=64 e p=128 vêm da continuação pseudo-arclength v1.2; p=256 vem de multiple shooting. Os métodos diferem, mas compartilham a dinâmica do mapa e usam incógnitas `float64`.
- Só `b=0.30` foi testado em p=256. Não extrapolar a faixa de dissipação.
- Isto continua sendo pesquisa matemática/numerical no mapa de Hénon, não uma descoberta de constante física fundamental.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v14
PYTHONPATH=. venv/bin/pytest -q tests/test_fce_v14.py
```

Saída: `transitions_v14_p256.csv`.
