# FCE v0.6 — universalidade sob deformações globais

## Pergunta

Se dois mapas têm a mesma ordem crítica local, mas formas globais diferentes,
as razões adimensionais obtidas na cascata de duplicação de período convergem
para valores próximos?

Esta etapa testa uma noção mais forte de universalidade do que apenas
classificar funções construídas com fórmulas diferentes: variamos aleatoriamente
a forma global de cada mapa, preservando apenas suavidade, unimodalidade e a
ordem crítica local.

## Construção do ensemble

Definimos, para y=2x-1,

\[
q(y)=1-\cos(\pi y/2), \qquad
g_m(x)=1-q(y)^{m/2}h(y),
\]

com

\[
h(y)=\exp[-(1-y^2)u(y)],
\]

onde u(y) é uma combinação suave de seno, cosseno, tangente hiperbólica e
gaussiana. Seus coeficientes são sorteados por semente. Assim, h é positiva,
h(±1)=1, e a forma global muda de mapa para mapa. O mapa dinâmico é
F(x;r)=r g_m(x), com r entre 0,5 e 1.

O detector recebe somente a função escalar e o domínio. Não recebe a ordem
m, os coeficientes aleatórios nem o nome do mapa. A ordem crítica é conhecida
apenas pelo gerador do experimento para avaliar a previsão.

## Protocolo

- 20 sementes independentes para cada ordem m=2, 4 e 6: 60 mapas.
- Verificação amostral de unimodalidade em cada perfil.
- Classificação local por discover_order, sem metadados.
- Cálculo separado dos parâmetros superestáveis para períodos 2, 4, 8, 16,
  32, 64 e 128.
- As razões são calculadas a partir dos intervalos entre parâmetros
  superestáveis. Nenhum valor de referência de Feigenbaum é fornecido ao
  detector.
- A busca de raízes nesta versão refina primeiro cada raiz e só depois testa
  se ela pertence a um período divisor. Isso evita aceitar uma raiz de período
  menor por avaliar o divisor no ponto médio de um intervalo de varredura.

## Resultado principal

**60/60 classificações corretas** nos três grupos de ordem crítica.

| Ordem local | Mapas | Média da última razão (período 128) | Desvio-padrão | Dispersão relativa entre extremos |
|---:|---:|---:|---:|---:|
| 2 | 20 | 4,66937854 | 0,00017949 | 0,016% |
| 4 | 20 | 7,28732975 | 0,00257024 | 0,114% |
| 6 | 20 | 9,30619574 | 0,00485216 | 0,251% |

## Convergência da dispersão entre formas globais

O coeficiente de variação (CV) mede a dispersão entre mapas diferentes da
mesma ordem crítica, em cada nível da cascata.

| Ordem | Período 4 | Período 8 | Período 16 | Período 32 | Período 64 | Período 128 |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 8,338% | 4,475% | 0,548% | 0,096% | 0,019% | 0,004% |
| 4 | 3,807% | 3,597% | 2,755% | 0,178% | 0,183% | 0,035% |
| 6 | 2,404% | 3,047% | 2,815% | 0,315% | 0,507% | 0,052% |

A queda da dispersão é o resultado mais importante desta etapa: mapas com
formas globais sorteadas, mas mesma ordem crítica, aproximam razões semelhantes
à medida que a cascata avança. O efeito aparece nas três classes testadas.

## Interpretação e limites

- O experimento fornece evidência numérica de universalidade dentro das
  famílias suaves e unimodais amostradas: detalhes globais diferentes perdem
  influência nas razões de alta ordem.
- As razões de período 128 ainda são estimativas finitas, não limites
  matemáticos demonstrados.
- O perfil ainda é construído para preservar explicitamente a ordem crítica.
  Portanto, o detector não descobriu a ordem de um sistema físico desconhecido;
  ele identificou corretamente a ordem em funções cuja classe foi definida
  pelo gerador e ocultada do detector.
- Os resultados não demonstram universalidade para sistemas acoplados,
  não suaves, com ruído dinâmico, não unimodais ou experimentais.
- A classificação usa um conjunto discreto de ordens candidatas e pode falhar
  fora dele.
- A ordem 6 é numericamente mais sensível à planura do máximo e à precisão
  finita.

## Arquivos de resultado

- results_ensemble_v06.csv: resultados por mapa, incluindo razões por nível.
- summary_ensemble_v06.csv: estatísticas finais por classe.
- convergence_ensemble_v06.csv: média, dispersão e CV por ordem e período.

## Execução

    venv/bin/python -m experiments.fundamental_constants.fce_v06 --seeds 20 --first-seed 1000 --doublings 7 --scan-points 50000
    venv/bin/python -m pytest tests/test_fce_v06.py -q

