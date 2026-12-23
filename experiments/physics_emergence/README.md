# Experimento 001 — emergência de comportamento coletivo

## Pergunta

Regras locais simples podem produzir uma propriedade macroscópica estável que
não é atribuída individualmente a cada componente?

## Modelo e referência analítica

O modelo de Ising bidimensional usa spins locais `s_i ∈ {-1, +1}` em uma rede
quadrada com condições periódicas e interação entre vizinhos mais próximos:

`H = -J Σ_<i,j> s_i s_j`

A simulação usa a variável adimensional `K = J/(k_B T)` e atualizações
Metropolis em dois sub-reticulados. A solução analítica para a transição no
limite de rede infinita é `K_c = 0.5 ln(1 + sqrt(2)) ≈ 0.4406867935`.

## Observáveis

- `|m|`: magnetização absoluta média por spin.
- `chi_abs = N (<m²> - <|m|>²)`: suscetibilidade centrada na magnetização
  absoluta, útil em simulações finitas que não alternam entre as duas fases.
- `chi_connected = N (<m²> - <m>²)`: suscetibilidade conectada calculada
  dentro de cada réplica; pode ser afetada por aprisionamento em uma fase.
- `U4 = 1 - <m⁴>/(3 <m²>²)`: cumulante de Binder, usado para estudar cruzamentos
  entre tamanhos diferentes.
- `C/kB = K² N (<e²> - <e>²)`: calor específico por constante de Boltzmann,
  com `e` sendo a energia por spin.

Cada ponto usa réplicas com sementes independentes. O erro `*_se` é o erro-padrão
entre as réplicas, não um intervalo de confiança completo. `sample_every`
separa medições por várias varreduras e reduz autocorrelação, mas não a elimina.
Para resultados publicáveis seriam necessários testes de convergência,
estimativas de autocorrelação, análise de tamanho finito e mais estatística.

## Executar

Na raiz do projeto:

```bash
venv/bin/python experiments/physics_emergence/ising.py \
  --sizes 12 16 24 32 --burn-in 800 --samples 500 --replicas 4 \
  --sample-every 4 --csv experiments/physics_emergence/results/ising.csv
```

Para um teste rápido:

```bash
venv/bin/python experiments/physics_emergence/ising.py \
  --sizes 8 12 --k-min 0.42 --k-max 0.46 --k-steps 3 \
  --burn-in 30 --samples 60 --replicas 3 --sample-every 2
```

## Interpretação e limites

Este experimento demonstra emergência de comportamento coletivo em um modelo
estatístico conhecido. **Não deriva a constante de Boltzmann, a constante de
Planck, a carga do elétron ou qualquer constante fundamental.** `J` e `k_B T`
entram no modelo como parâmetros; apenas a razão adimensional é explorada.

O passo seguinte é estudar cruzamentos do cumulante de Binder e escalonamento
com tamanho da rede, verificando convergência e sensibilidade às condições
iniciais e ao algoritmo. Qualquer hipótese nova deve ser separada dos resultados
conhecidos e comparada com soluções analíticas ou dados independentes.

## Resultados iniciais (2026-12-20)

Foram preservados dois conjuntos de dados:

- `results/ising_replicas.csv`: varredura exploratória com quatro tamanhos e
  quatro réplicas por ponto.
- `results/ising_critical_refinement.csv`: refinamento próximo da transição,
  com `L = 16, 24, 32`, seis réplicas por ponto e maior espaçamento entre
  medições.

No refinamento, os cruzamentos lineares estimados de `U4` foram
aproximadamente `0.43984` para `L=16/24` e `0.44173` para `L=16/32`.
O par `L=24/32` apresentou dois cruzamentos no intervalo amostrado, sinal de
que a resolução/estatística ainda não permite uma estimativa estável. O valor
analítico `0.4406867935` está entre as estimativas dos dois primeiros pares,
mas isso **não é uma medição precisa nem uma validação independente**: o valor
analítico já era conhecido e orientou a escolha da janela de simulação.

Conclusão permitida até aqui: a simulação reproduz qualitativamente a mudança
de comportamento coletivo na região esperada. A estimativa numérica do ponto
crítico ainda é inconclusiva. O próximo avanço deve melhorar estimativas de
autocorrelação, aumentar o número de réplicas/amostras e estudar correções de
tamanho finito, não procurar constantes fundamentais neste modelo.
