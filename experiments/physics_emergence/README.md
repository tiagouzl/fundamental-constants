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

## Finite-size scaling com Wolff (2026-12-23)

O Metropolis sofre *critical slowing down* perto de `Kc`, o que tornava
os cruzamentos de Binder instáveis. `ising_fss.py` implementa o
algoritmo de Wolff (clusters de spins alinhados virados com
probabilidade `1-exp(-2K)` por ligação, núcleo Numba com RNG xorshift
próprio), grade `L = 16, 32, 64, 128`, 11 valores de `K` em torno de
`Kc`, 8 réplicas, 2000 amostras por réplica, erros jackknife entre
réplicas. Dados em `results/ising_fss.csv`.

Cruzamentos do cumulante de Binder (interpolação linear):

| par | Kc estimado | desvio do exato |
|---|---:|---:|
| 16/32 | 0.441557 | +0.000870 |
| 16/64 | 0.441178 | +0.000492 |
| 16/128 | 0.441017 | +0.000330 |
| 32/64 | 0.441058 | +0.000371 |
| 32/128 | 0.440929 | +0.000243 |
| 64/128 | 0.440798 | +0.000111 |

Os cruzamentos convergem monotonicamente para o valor exato de Onsager
(`0.4406867935`) conforme os tamanhos crescem — a assinatura clássica
do finite-size scaling. Em `Kc`, `U4` vai de 0.615 (L=16) a 0.608
(L=128), em torno do valor universal ≈0.6107.

Expoentes por pares consecutivos de tamanhos:

| par | gamma/nu (chi_max) | beta/nu (|m| em Kc) |
|---|---:|---:|
| 16/32 | 1.961 | 0.136 |
| 32/64 | 1.812 | 0.134 |
| 64/128 | 1.701 | 0.130 |

Teoria (Ising 2D): `gamma/nu = 7/4 = 1.75`, `beta/nu = 1/8 = 0.125`.
Os pares maiores se aproximam dos valores teóricos; o `chi_max` é
sensível à grade grossa de `K`, então `gamma/nu` é a estimativa menos
precisa das três. É uma segunda manifestação de universalidade no
projeto — expoentes críticos de transição de fase, sem relação
presumida com a constante de Feigenbaum da frente FCE.

## Data collapse e grade fina (2026-12-23)

Grade fina de `K` (passo 0.0005, `results/ising_fss_fine.csv`, mesmos
tamanhos/réplicas) e análise em `ising_collapse.py`. A hipótese de
escala prevê curvas universais na variável `x=(K-Kc)*L^(1/nu)`:
`U4=f_U(x)`, `|m|=L^(-beta/nu) f_m(x)`, `chi=L^(gamma/nu) f_chi(x)`.
Qualidade medida pelo espalhamento RMS entre tamanhos após a reescala,
em unidades do erro estatístico médio:

| observável | sem escala | teoria (nu=1) | melhor ajuste |
|---|---:|---:|---|
| Binder U4 | 5.33 sigma | 0.45 sigma | nu=0.975, 0.45 sigma |
| magnetização | — | 0.40 sigma | nu=0.980, beta/nu=0.130, 0.23 sigma |
| suscetibilidade | — | 0.39 sigma | nu=1.100, gamma/nu=1.775, 0.28 sigma |

Com os expoentes teóricos do Ising 2D (`nu=1`, `beta/nu=1/8`,
`gamma/nu=7/4`), as quatro curvas de cada observável colapsam numa
única curva universal dentro de meio sigma — validação abrangente da
hipótese de escala, não só de um número. Os melhores ajustes ficam
perto da teoria; `nu` da suscetibilidade é o menos constrangido.

Ressalva: o pico de `chi` dos tamanhos menores cai na borda inferior
da grade fina, então `gamma/nu` por `chi_max` em pares (1.90, 1.97,
1.81) segue ruidoso; o colapso da curva inteira é a estimativa melhor.

## Robustez estatística do colapso (2026-12-23)

Nova rodada independente: 16 réplicas com sementes novas, momentos por
réplica salvos (`results/ising_fss_replicas.csv`,
`results/ising_fss_robust.csv`), análise em `ising_robustness.py`.

Com o dobro de réplicas os erros encolhem e o espalhamento do colapso
com expoentes teóricos sobe para ~1 sigma (Binder 0.98, magnetização
1.27, suscetibilidade 0.79) — ainda consistente, sem o otimismo da
rodada de 8 réplicas. Liberar os expoentes quase não melhora:
Binder nu=1.010, magnetização nu=0.980 e beta/nu=0.125, suscetibilidade
nu=1.070 e gamma/nu=1.760. Com penalidade tipo AIC, o modelo de
expoentes fixos vence no Binder e na magnetização; o livre vence por
margem pequena na suscetibilidade.

Leave-one-size-out (expoentes teóricos): retirar qualquer um dos
quatro tamanhos mantém o espalhamento entre 0.63 e 1.37 sigma — o
colapso não depende de uma rede específica.

Bootstrap sobre réplicas (200 reamostragens, mediana e intervalo 68%):

| observável | nu | expoente vertical |
|---|---|---|
| Binder | 0.990 [0.950, 1.040] | — |
| magnetização | 0.970 [0.940, 1.010] | beta/nu=0.125 |
| suscetibilidade | 1.055 [0.970, 1.120] | gamma/nu=1.760 [1.750, 1.760] |

Todos os intervalos contêm os valores teóricos. O colapso é robusto:
não é artefato de uma combinação específica de tamanhos nem de
expoentes ajustados em excesso. L=256 passa a ser expansão justificada
quando houver orçamento computacional.

## Expansão para L=256 (2026-12-23)

Mesmo protocolo (grade fina, 16 réplicas, sementes independentes),
com uma correção de método descoberta na primeira tentativa: o
burn-in de 2000 clusters, suficiente até L=128, **não equilibra**
L=256 a partir de configuração aleatória — a primeira rodada deu
`|m|(Kc)=0.238`, `U4=0.119` e energia -0.72 em vez de -sqrt(2),
artefato de equilibração, descartado. Com burn-in de 20000 clusters
(estável contra 5000/10000/60000 no ponto crítico; L=128 confirmado
equilibrado já com 2000), os resultados são:

| L | \|m\|(Kc) | U4(Kc) | chi(Kc) |
|---:|---:|---:|---:|
| 16 | 0.7153 | 0.6129 | 9.0 |
| 32 | 0.6518 | 0.6102 | 31.4 |
| 64 | 0.6027 | 0.6117 | 104.9 |
| 128 | 0.5512 | 0.6110 | 354.6 |
| 256 | 0.5051 | 0.6102 | 1223.2 |

Cruzamentos de Binder consecutivos: 16/32 desvio +0.000820, 32/64
-0.000187, 64/128 +0.000102, **128/256 +0.000033** de Kc exato.
U4(Kc) fica em 0.610-0.613 nos cinco tamanhos, em torno do universal
0.6107. Colapso com os cinco tamanhos e expoentes teóricos:
Binder 0.99 sigma, magnetização 1.11 sigma, suscetibilidade
0.81 sigma; ajustes livres quase idênticos. Bootstrap (100
reamostragens sobre réplicas): nu=0.98 [0.96, 1.00] (Binder),
0.98 [0.96, 0.99] (magnetização), 1.02 [0.97, 1.05]
(suscetibilidade), beta/nu=0.125, gamma/nu=1.760 [1.750, 1.760] —
este último intervalo reflete também a resolução da grade de
varredura do expoente (passo 0.005). Dados em
`results/ising_fss_L256.csv` e `results/ising_fss_L256_replicas.csv`.
