# Fundamental Constants Engine v0.3

## Pergunta

É possível prever a classe de universalidade a partir da estrutura local do
mapa, antes de observar sua sequência de duplicação de período?

## Detector local

Para um máximo crítico em `x_c = 1/2`, o detector mede o déficit simétrico
`D(h) = f(x_c) - [f(x_c-h) + f(x_c+h)]/2` e ajusta
`log(D) = C + z log(h)`. A inclinação `z` estima a primeira ordem não nula
que controla a forma local do máximo. A classificação usa apenas essa
inclinação; não consulta razões de Feigenbaum nem parâmetros superestáveis.

A família de controle é `f(x) = r * (1 - y^z + epsilon*y^(z+2))`, com
`y = 2*x - 1` e `z` par. O termo de ordem superior altera a forma global/local
em escalas finitas, mas não a ordem dominante quando `h -> 0`.

## Ruído e limitações

O parâmetro `--noise` representa erro independente nas avaliações observadas
do mapa, não ruído aplicado à evolução temporal. Ruído dinâmico é outro
problema: ele destrói em geral as órbitas periódicas exatas e requer métodos
estocásticos próprios. O estimador log-log também depende da janela de escalas;
uma janela inadequada ou ruído acima do sinal pode enviesar a inclinação.

## Comparação dinâmica

A etapa opcional calcula razões de intervalos entre parâmetros superestáveis
para ordens críticas 2, 4 e 6. As razões são estimativas finitas; não se deve
atribuir convergência assintótica apenas com seis duplicações. A classificação
local e a medição dinâmica são etapas independentes, permitindo verificar se
a previsão local antecipa a classe observada.

## Execução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v03 --local-only
venv/bin/python -m experiments.fundamental_constants.fce_v03 --noise 1e-9
venv/bin/python -m experiments.fundamental_constants.fce_v03 --doublings 6
```

Este experimento investiga universalidade matemática em mapas unidimensionais.
Não estabelece relação experimental com constantes fundamentais da natureza.
