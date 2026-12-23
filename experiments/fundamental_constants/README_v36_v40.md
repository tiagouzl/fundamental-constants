# FCE v3.6–v4.0 — memória transversal até |eta| = 0,30

## Objetivo

Ampliar o teste v3.4, que havia coberto `eta = ±0.01`, para perturbações de memória muito maiores, mantendo a mesma cascata de duplicação de período e os períodos 128, 256 e 512.

O mapa permanece

\[
x_{n+1}=1-a x_n^2+c x_n^3+y_n,\qquad
y_{n+1}=b x_n+\eta y_n,
\]

com `b=0.30` e `c=0`. Foram validados os valores `eta = ±0.02, ±0.05, ±0.10, ±0.20, ±0.30`.

## Otimização numérica

A continuação direta mostrou-se cara com o corretor anterior. Foi adicionada uma implementação compilada por Numba para avaliar o resíduo e a condição de flip em precisão dupla durante a otimização. A versão de referência em `longdouble` continua sendo usada na auditoria posterior; a monodromia também é recalculada independentemente com 80 dígitos.

A diferença máxima observada entre o resíduo compilado e o de referência no teste de comparação foi `8.31e-13`. A continuação usa passos menores onde necessário: em particular, `0.00025` para os períodos longos em regiões mais sensíveis.

## Resultados

| eta | a128 | a256 | a512 | razão delta(128,256,512) |
|---:|---:|---:|---:|---:|
| -0.01 | 1.05542158467765 | 1.05543312309435 | 1.05543559428046 | 4.669181579897 |
| +0.01 | 1.06055411835570 | 1.06056552395026 | 1.06056796668993 | 4.669181361225 |
| -0.02 | 1.05271705841732 | 1.05272866649791 | 1.05273115260391 | 4.669181682280 |
| +0.02 | 1.06297904841013 | 1.06299039089521 | 1.06299282011877 | 4.669181246305 |
| -0.05 | 1.04406903647926 | 1.04408086627828 | 1.04408339986962 | 4.669181974859 |
| +0.05 | 1.06967021231828 | 1.06968137896493 | 1.06968377052927 | 4.669180944388 |
| -0.10 | 1.02796766868035 | 1.02797990926084 | 1.02798253082919 | 4.669182281355 |
| +0.10 | 1.07878720193413 | 1.07879812168573 | 1.07880046037267 | 4.669180574461 |
| -0.20 | 0.99013587040175 | 0.99014908794186 | 0.99015191874636 | 4.669181540220 |
| +0.20 | 1.08874487156070 | 1.08875547377553 | 1.08875774445542 | 4.669180752980 |
| -0.30 | 0.94614858402409 | 0.94616306181991 | 0.94616616253700 | 4.669176648105 |
| +0.30 | 1.08648781192259 | 1.08649831006344 | 1.08650055845366 | 4.669180979634 |

A razão permaneceu na faixa `4.66917665–4.66918228` em toda a faixa testada. A amplitude total entre as medições é aproximadamente `5.63e-6`. Todas continuam muito próximas da constante de Feigenbaum `4.6692016091`, embora haja um pequeno deslocamento sistemático/finito-período que merece ser separado de efeitos numéricos com uma rodada em períodos maiores.

## Auditoria

- 30 órbitas auditadas (12 valores de eta × 3 períodos), todas com status `validated` nos CSVs v3.6–v4.0.
- Fechamento máximo: `1.35e-13`.
- Resíduo de shooting máximo: `5.14e-12`.
- Resíduo de flip Floquet, monodromia de 80 dígitos: `3.80e-9`.
- Diferença entre soluções de 8 e 16 segmentos: `4.00e-15` no pior caso.
- Todos os retornos por divisores próprios permaneceram acima do limiar de primitividade `1e-6`.

A condição auditada é `tr(M) + det(M) + 1 = 0`; não foi usada a fórmula simplificada do mapa sem memória.

## Limites e próxima pergunta

A evidência agora cobre memória de até 30% do termo de acoplamento principal, em ambos os sinais. Isso é uma robustez local ampla, mas não é uma prova de universalidade para todo `eta` nem para outras classes de mapas.

O passo seguinte mais informativo é elevar a ordem dos períodos em `eta = ±0.30` para comparar `delta(256,512,1024)` com `delta(128,256,512)`. A primeira tentativa de continuação p1024 a partir de `eta=0` foi interrompida após vários minutos sem resultado auditável; portanto, nenhum dado p1024 foi incluído nesta conclusão.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v36
venv/bin/python -m experiments.fundamental_constants.fce_v37
venv/bin/python -m experiments.fundamental_constants.fce_v38
venv/bin/python -m experiments.fundamental_constants.fce_v39
venv/bin/python -m experiments.fundamental_constants.fce_v40
venv/bin/pytest -q tests/test_fce_v36_v40.py
```
