# FCE v3.4 — acoplamento com memória transversal

## Pergunta

A razão de Feigenbaum observada nas cascatas anteriores sobrevive a uma memória simples no segundo componente do mapa?

O mapa testado é

\[
x_{n+1}=1-a x_n^2+c x_n^3+y_n,\qquad
y_{n+1}=b x_n+\eta y_n,
\]

com `b=0.30`, `c=0` e `eta ∈ {-0.01, 0, +0.01}`. O caso `eta=0` reproduz o mapa-base usado nas etapas anteriores. Os sinais opostos testam se a conclusão depende do sinal da memória.

## Mudança matemática necessária

Para `eta != 0`, o determinante do Jacobiano deixa de ser a constante `-b`. Portanto, a fórmula simplificada usada no mapa-base não pode ser reaproveitada. A auditoria calcula a matriz de monodromia completa `M` ao longo de toda a órbita e impõe a condição de flip

\[
\operatorname{tr}(M)+\det(M)+1=0,
\]

que equivale a um multiplicador de Floquet igual a `-1`.

A continuação em `eta` parte das órbitas já validadas e avança em pequenos passos. A solução é refinada em 16 segmentos e reconstruída independentemente em 8 segmentos. A monodromia final é recalculada com 80 dígitos; também são verificados fechamento, resíduo de shooting e retornos por todos os divisores próprios testados.

## Resultados

| `eta` | `a128` | `a256` | `a512` | `delta(128,256,512)` |
|---:|---:|---:|---:|---:|
| -0.01 | 1.05542158467765 | 1.05543312309435 | 1.05543559428046 | 4.669181579897 |
| 0 | 1.05803445214366 | 1.05804592305687 | 1.05804837978581 | 4.669181470842 |
| +0.01 | 1.06055411835570 | 1.06056552395026 | 1.06056796668993 | 4.669181361225 |

- Nove soluções de bifurcação concluídas e nove auditorias aprovadas.
- Diferença entre as reconstruções de 8 e 16 segmentos: zero na precisão registrada.
- Resíduo de flip Floquet: entre `1.5e-13` e `1.84e-10`.
- Fechamento máximo: `1.17e-13`.
- Resíduo de shooting máximo: `2.11e-12`.
- Menor retorno por divisor próprio: aproximadamente `6.86e-5`, acima do limiar `1e-6`.
- A variação de `delta` entre os três valores de `eta` é de aproximadamente `2.19e-7`.

## Interpretação e limites

Dentro desta perturbação pequena e desta seção do espaço de parâmetros, a razão permanece estável em torno de `4.6691815`, muito próxima da constante de Feigenbaum `4.6692016`. O deslocamento dos parâmetros críticos `a128`, `a256` e `a512` é perceptível, mas a razão entre os espaçamentos quase não muda.

Isso é evidência de robustez local da escala de duplicação de período à introdução de memória transversal. Não demonstra universalidade para valores grandes de `eta`, outras formas de memória, outras classes de mapas ou todo o espaço de parâmetros. O próximo teste útil é aumentar gradualmente `|eta|` e localizar onde a cascata deixa de ser continuável ou a razão começa a se afastar sistematicamente.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v34
venv/bin/pytest -q tests/test_fce_v34.py
```
