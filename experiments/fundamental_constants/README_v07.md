# FCE v0.7 — universalidade em um sistema acoplado

## Pergunta e hipótese

A universalidade observada em mapas escalares sobrevive quando a dinâmica é
embutida em um sistema de duas variáveis com acoplamento? O teste usa dois
mapas logísticos idênticos com acoplamento difusivo simétrico:

\[
x_{n+1}=(1-\epsilon)f_r(x_n)+\epsilon f_r(y_n),\quad
y_{n+1}=\epsilon f_r(x_n)+(1-\epsilon)f_r(y_n),
\]

com \(f_r(u)=ru(1-u)\). A diagonal \(x=y\) é uma variedade invariante e,
nessa variedade, a dinâmica reduz exatamente ao mapa logístico. A direção
transversal, porém, tem multiplicador local \((1-2\epsilon)f'_r(x_n)\).

## Protocolo

- Três acoplamentos: 0,05; 0,20; 0,45.
- Parâmetros superestáveis para períodos 1 até 64, calculados com a busca
  corrigida que refina a raiz antes de rejeitar raízes de períodos divisores.
- Verificação numérica de que a diagonal reproduz a dinâmica escalar.
- Estimativa do multiplicador longitudinal e transversal em pontos médios
  entre a órbita superestável de período p e a seguinte, de período 2p.
- Teste de sincronização a partir de condições iniciais fora da diagonal.

## Resultado e interpretação

O sistema acoplado preserva exatamente a cascata escalar na diagonal; portanto,
as razões de Feigenbaum são as mesmas para todos os acoplamentos. Isso não é
uma descoberta de uma nova classe universal: é uma demonstração controlada de
que uma dinâmica 1D conhecida pode estar contida em um sistema 2D e permanecer
observável quando a direção transversal é contrativa.

A estabilidade transversal é avaliada pelo multiplicador do ciclo, não apenas
pela distância instantânea entre as variáveis. Os resultados numéricos são
válidos para os parâmetros e acoplamentos amostrados. A diagonal invariante foi
construída deliberadamente; assim, o teste não prova que sistemas 2D genéricos
reduzem a uma dimensão nem que a universalidade de Feigenbaum vale para
acoplamentos arbitrários.

## Limitações

- Os dois subsistemas são idênticos e o acoplamento preserva a diagonal.
- Não há ruído, heterogeneidade entre subsistemas ou atraso temporal.
- O cálculo é numérico e usa precisão de ponto flutuante.
- A estabilidade transversal fora da diagonal não equivale à estabilidade de
  todos os sistemas bidimensionais.

## Execução

    venv/bin/python -m experiments.fundamental_constants.fce_v07
    venv/bin/python -m pytest tests/test_fce_v07.py -q
