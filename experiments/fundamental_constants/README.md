# Fundamental Constants Engine v0.2

## Objetivo

Investigar quando uma razão adimensional é universal e quando muda ao alterar
a estrutura microscópica. O detector não recebe os valores de referência das
constantes: ele estima parâmetros superestáveis e calcula razões entre os
intervalos sucessivos.

## Três sistemas comparados

1. **Mapa quadrático:** `f(x) = r*x*(1-x)`. O máximo tem curvatura não nula e
   comportamento local quadrático.
2. **Mapa seno:** `f(x) = r*sin(pi*x)`. Também tem máximo quadrático, apesar da
   regra global ser diferente do mapa logístico.
3. **Mapa quartico:** `f(x) = r*(1-(2*x-1)^4)`. O máximo é mais plano: a primeira
   variação não nula perto do máximo é de quarta ordem.

Os dois primeiros devem pertencer à classe universal de máximo quadrático e
convergir para a constante de Feigenbaum usual (aprox. 4,6692). O mapa quartico
pertence a outra classe e sua razão limite é aproximadamente 7,2847.

## Método numérico

O detector procura parâmetros superestáveis: o ponto crítico `x=1/2` retorna a
si mesmo após `2^n` iterações. Esses parâmetros não são os parâmetros exatos
das bifurcações, mas as razões de intervalos sucessivos convergem para a mesma
constante universal dentro de cada classe.

`delta_n = (a_(n-1) - a_(n-2)) / (a_n - a_(n-1))`.

As raízes são localizadas por varredura de sinal e refinadas por bisseção.
Raízes cujo período real divide o período procurado são rejeitadas por teste
de retorno no meio-período.

## Executar

```bash
venv/bin/python experiments/fundamental_constants/fce_v01.py \
  --doublings 6 --csv experiments/fundamental_constants/results_universality_v02.csv
```

Testes:

```bash
venv/bin/python -m pytest tests/test_fce_v01.py -q
```

## Critério científico

O resultado esperado não é que todos os sistemas produzam a mesma constante.
É que sistemas com a mesma estrutura local crítica compartilhem a mesma
constante, enquanto uma mudança na ordem do máximo crítico produza outra.

A simulação é uma demonstração matemática de universalidade em mapas
unidimensionais. Não demonstra que essas constantes sejam fundamentais da
natureza nem fornece uma estimativa da constante de Planck. Próximos controles:
mais duplicações com precisão estendida, variação da resolução de varredura,
condições iniciais e análise explícita de erro numérico.
