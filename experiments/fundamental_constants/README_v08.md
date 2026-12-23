# FCE v0.8 — universalidade sem diagonal invariante

## Pergunta

A razão de escala da cascata de duplicação sobrevive em um sistema de duas
variáveis quando os subsistemas são diferentes e o acoplamento é assimétrico,
sem uma redução unidimensional embutida?

## Sistema

\[
\begin{aligned}
f_r(x)&=r x(1-x),\\
g_s(y)&=s y(1-y),\\
x'&=(1-\epsilon)f_r(x)+\epsilon g_s(y),\\
y'&=\kappa f_r(x)+(1-\kappa)g_s(y).
\end{aligned}
\]

O parâmetro \(r\) é variado; \(s\) permanece fixo. Os coeficientes
\(\epsilon\ne\kappa\) tornam o acoplamento direcionado assimétrico. Como
\(r\ne s\), a diagonal \(x=y\) não é uma variedade invariante em geral.
Ambas as coordenadas permanecem em [0,1] para os parâmetros usados.

## Método

1. Varredura do parâmetro com integração vetorizada de várias condições iniciais.
2. Classificação de atratores estáveis de períodos 2, 4, 8, 16 e 32 pela
   recorrência do estado após p iterações.
3. Localização das transições p→2p na varredura.
4. Refinamento por bisseção, classificando os atratores dos dois lados.
5. Estimativa da razão entre intervalos sucessivos de parâmetros de bifurcação.
6. Produto dos Jacobianos ao longo dos ciclos para estimar os dois multiplicadores
   de Floquet, pouco antes de cada transição.

O detector não recebe constante de referência. A estimativa é extraída apenas
 das transições calculadas no mapa acoplado. O protocolo mede bifurcações de
atratores estáveis, não órbitas superestáveis; portanto, não é a mesma
construção numérica usada nas versões 0.1–0.7.

## Diagnóstico de estabilidade

O multiplicador crítico do ciclo aproxima -1 junto à perda de estabilidade
por duplicação; o segundo multiplicador permanece contraído nos casos medidos.
Isso é compatível com uma direção crítica e outra dissipativa, sem impor uma
diagonal invariante. Não prova a existência de uma variedade unidimensional
global, mas oferece um mecanismo plausível para a robustez observada.

## Interpretação

A persistência de uma razão próxima à classe quadrática em três sistemas
heterogêneos e assimétricos seria evidência numérica mais forte de robustez da
universalidade: aqui não existe uma diagonal invariante que force a redução ao
mapa logístico unidimensional. A conclusão permanece limitada às famílias,
parâmetros e atratores testados; não estabelece universalidade para sistemas
bidimensionais genéricos.

## Limitações

- A identificação de período é numérica e depende do tempo de transiente e da tolerância.
- A bisseção localiza transições entre atratores estáveis; bifurcações muito próximas,
  multistabilidade ou janelas periódicas estreitas podem escapar da varredura.
- Apenas três escolhas de heterogeneidade e acoplamento foram testadas.
- Não há ruído dinâmico nem validação experimental.
- A razão calculada é uma estimativa finita, não uma prova de limite assintótico.

## Execução

    venv/bin/python -m experiments.fundamental_constants.fce_v08
    venv/bin/python -m pytest tests/test_fce_v08.py -q
