# FCE v1.0 — robustez da universalidade no mapa de Hénon

## Pergunta

As razões entre intervalos da cascata de duplicação de período permanecem próximas quando variamos a dissipação transversal `b` do mapa de Hénon?

\[
 x_{n+1}=1-a x_n^2+y_n,\qquad y_{n+1}=b x_n.
\]

O determinante do Jacobiano local é `-b`; o determinante do produto de um ciclo de período `p` é exatamente `(-b)^p`. A mudança de `b` altera a contração transversal sem alterar a forma quadrática da não linearidade em `x`.

## Protocolo

Foram testados quatro valores de dissipação: `b = 0.1, 0.2, 0.3, 0.4`. Em cada caso, o algoritmo localiza as bifurcações flip dos ciclos de períodos `1, 2, 4, 8, 16 e 32`.

Para cada transição, resolve-se o fechamento do ciclo `H_a^p(z)-z=0` e a condição de Floquet `det(M+I)=0`, com `M` o produto dos Jacobianos ao longo do ciclo. A condição é avaliada como `trace(M)+(-b)^p+1=0`, sem fornecer qualquer valor da constante universal ao solucionador. As soluções são aceitas somente após verificar o resíduo, o fechamento, o multiplicador crítico próximo de `-1` e a ausência de períodos divisores.

Uma exploração preliminar da órbita foi usada apenas para escolher sementes dentro das janelas estáveis. O parâmetro final de bifurcação é resolvido pelo sistema não linear, e não lido da varredura. O protocolo é repetido independentemente para cada `b`, com sementes específicas documentadas no código.

## Resultados

| Transições usadas na razão | Média entre os quatro b | Dispersão relativa entre extremos |
|---|---:|---:|
| 1, 2, 4 | 4.705452 | 20.6% |
| 2, 4, 8 | 4.513195 | 1.44% |
| 4, 8, 16 | 4.646077 | 0.117% |
| 8, 16, 32 | 4.660353 | 0.132% |

As médias e dispersões exatas por nível estão em `summary_v10.csv`; os dados completos de bifurcação e razões estão em `transitions_v10.csv` e `ratios_v10.csv`.

No nível mais tardio, as quatro estimativas individuais são aproximadamente `4.663175` (`b=0.1`), `4.661669` (`b=0.2`), `4.659569` (`b=0.3`) e `4.657000` (`b=0.4`). A dispersão relativa entre os extremos é aproximadamente `0.132%`. A referência externa conhecida para a constante de Feigenbaum é aproximadamente `4.6692016`; ela não é usada no detector nem no ajuste. As estimativas tardias ainda são finitas e estão cerca de 0.2% abaixo dessa referência.

A sequência mostra uma redução expressiva da dependência de `b` conforme aumenta o período, embora a dispersão não diminua monotonicamente em todos os níveis. Isso é evidência numérica de robustez/universalidade para os quatro parâmetros testados, não prova de um limite comum.

## Limitações

- Apenas quatro valores de `b` foram testados; não é uma varredura contínua nem cobre todo o espaço de parâmetros.
- A sequência chega ao ciclo de período 32 (razão formada pelas transições 8, 16 e 32); não há extrapolação assintótica nem estimativa de erro rigorosa do limite.
- As sementes são escolhidas por exploração preliminar; o procedimento ainda não descobre automaticamente cascatas em um mapa arbitrário.
- Multistabilidade, janelas periódicas coexistentes e bacias de atração podem influenciar a órbita usada como semente.
- Em períodos altos, o multiplicador secundário é extremamente pequeno; a checagem direta do determinante numérico é usada somente até período 8. A identidade analítica `det(M)=(-b)^p` permanece exata.
- Trata-se de uma investigação matemática e numérica de um mapa determinístico, não de evidência experimental sobre constantes dimensionais fundamentais da natureza.

## Execução

O SciPy é necessário para o solucionador numérico e não faz parte do runtime de inferência do Little Hawk.

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v10
PYTHONPATH=. venv/bin/pytest -q tests/test_fce_v10.py
```
