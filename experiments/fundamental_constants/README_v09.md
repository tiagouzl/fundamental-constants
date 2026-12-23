# FCE v0.9 — mapa de Hénon e bifurcações flip

## Pergunta

A cascata de duplicação de período continua a exibir razões adimensionais próximas às encontradas nas versões anteriores quando saímos dos mapas unidimensionais e passamos a um sistema bidimensional invertível?

## Sistema

O mapa estudado é o Hénon dissipativo:

\[
 x_{n+1}=1-a x_n^2+y_n,\qquad y_{n+1}=b x_n.
\]

Seu Jacobiano local é

\[
 J(x,y)=\begin{pmatrix}-2ax&1\\b&0\end{pmatrix},
 \qquad \det J=-b.
\]

Para `b=0.3`, o determinante do Jacobiano de um ciclo de período `p` é exatamente `(-b)^p`.

## Método: localizar a bifurcação, não apenas reconhecer um atrator

Para cada período `p=1,2,4,...,64`, o algoritmo resolve simultaneamente três condições para as incógnitas `(x0,y0,a)`:

1. `H_a^p(x0,y0) - (x0,y0) = 0` — fechamento do ciclo;
2. `det(M + I) = 0`, onde `M=J(z[p-1])...J(z[0])` — um multiplicador de Floquet é `-1`.

A condição escalar é avaliada como `trace(M) + det(M) + 1`, usando a identidade exata `det(M)=(-b)^p`. O SciPy `root` refina a solução a partir de uma órbita estável aproximada. Em seguida, o código verifica fechamento, resíduo, multiplicador crítico e período mínimo, rejeitando soluções de períodos divisores.

Os valores iniciais de parâmetro são apenas sementes numéricas obtidas por exploração preliminar de atratores; não são apresentados como bifurcações nem entram na equação que define a solução. O cálculo da condição flip não recebe qualquer valor de Feigenbaum.

## Resultados

Para `b=0.3`, foram localizadas numericamente as transições:

| Ciclo que perde estabilidade | Parâmetro `a` |
|---:|---:|
| 1→2 | 0.367500000000 |
| 2→4 | 0.912500000000 |
| 4→8 | 1.025855405074 |
| 8→16 | 1.051125662035 |
| 16→32 | 1.056563758159 |
| 32→64 | 1.057730839594 |
| 64→128 | 1.057980893181 |

As razões sucessivas entre os intervalos de bifurcação foram `4.807887`, `4.485724`, `4.646894`, `4.659569` e `4.667325`. A última estimativa fica cerca de 0,040% abaixo da referência externa conhecida para a constante de Feigenbaum da classe quadrática (aprox. `4.6692016`). Essa referência não é usada pelo solver nem nos testes de localização das bifurcações.

O multiplicador crítico calculado é `-1` em todas as transições. Para períodos 1 a 16, o determinante do produto numérico de Jacobianos também concorda com `(-b)^p`. Em p=32 e p=64, o autovalor secundário já está abaixo da precisão relativa confiável da matriz calculada; por isso o CSV marca a checagem numérica do determinante como indisponível nesses níveis, em vez de apresentar um falso resultado de precisão. A identidade analítica `det(M)=(-b)^p` continua válida.

Os dados completos ficam em `transitions_v09.csv`, `ratios_v09.csv` e `floquet_v09.csv`. As razões são estimativas finitas: a sequência foi calculada até a transição `64→128`, e não constitui prova matemática de convergência.

## Limitações

- Um único valor de dissipação, `b=0.3`, é usado na execução de referência.
- A continuação usa sementes próximas às janelas estáveis; não é ainda um descobridor global e automático de cascatas desconhecidas.
- A solução numérica é validada localmente e por período mínimo, mas isso não exclui todas as possíveis soluções coexistentes de ciclos no espaço de parâmetros.
- Produtos de Jacobianos em períodos altos tornam o multiplicador secundário extremamente pequeno; a checagem numérica direta do determinante é desativada acima de p=16, pois autovalores pequenos perdem precisão em ponto flutuante. A identidade analítica exata permanece válida.
- O mapa de Hénon é um sistema determinístico de baixa dimensão, não um sistema físico experimental nem uma demonstração de que constantes dimensionais fundamentais emergem da natureza.
- A aproximação numérica de uma razão universal em uma cascata não demonstra por si só universalidade para toda a classe de sistemas bidimensionais.

## Execução

O SciPy é necessário apenas para este experimento numérico; ele não foi adicionado às dependências do runtime Little Hawk. Caso não esteja instalado no ambiente de pesquisa: `venv/bin/python -m pip install scipy`.

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v09
venv/bin/pytest -q tests/test_fce_v09.py
```
