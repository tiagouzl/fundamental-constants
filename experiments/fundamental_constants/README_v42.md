# FCE v4.2 — período 1024 com memória transversal eta = ±0,30

## Objetivo

Fechar o nível de período 1024 da cascata sob memória transversal, que a
v4.1 tentou por continuação em `eta` e não validou: a órbita semeada
diretamente em `eta = -0,30` fechava em ~8e-11, mas o resíduo de Floquet
recalculado com 80 dígitos ficou em ~1,5e-4, muito acima do limite de
aceitação de 3e-7.

O mapa permanece

\[
x_{n+1}=1-a x_n^2+c x_n^3+y_n,\qquad
y_{n+1}=b x_n+\eta y_n,
\]

com `b=0.30` e `c=0`. A condição de flip é `tr(M)+det(M)+1=0`, com `M` a
monodromia da órbita periódica.

## O que mudou em relação à v4.1

1. **Semeadura direta em vez de continuação em eta.** A continuação exigia
   passos de `0,00025` (passo de `0,0005` não convergia) — cerca de 1200
   correções por sinal. Na v4.2, `a_1024` é extrapolado da cascata validada
   da v4.0, `a_1024 ≈ a_512 + (a_512-a_256)/delta`, a semente é colocada
   dentro da janela estável do período 1024 (`a_512 + 0,6*(a_1024-a_512)`)
   e um burn-in de 200 mil iterações a partir da órbita p512 converge para a
   órbita estável de período 1024. O corretor multiple-shooting da v4.1
   (16 segmentos, `a` livre, condição de flip como equação) fecha a solução.
2. **Auditoria segmentada em mpmath** (`audit_segmented_mp.py`). A auditoria
   da v4.1 iterava os 1024 passos em single shooting a partir da condição
   inicial float64: o erro inicial é amplificado pela direção instável e a
   monodromia medida é a de uma órbita divergida da órbita corrigida. A
   auditoria nova recalcula a monodromia segmento a segmento a partir dos
   estados corrigidos, como o corretor, e multiplica os segmentos em 80
   dígitos. Nos casos já validados, ela reduz o resíduo de flip de
   1,6e-10/3,8e-9 (single shooting) para ~4e-12 no p512 `eta=∓0,30` e de
   1,1e-9 para 1,0e-10 na âncora p1024 `eta=0`.
3. **Determinante pelo produto por passo.** O determinante verdadeiro da
   monodromia é ~1e-461 (`eta=-0,30`) e ~1e-400 (`eta=+0,30`): o segundo
   multiplicador de Floquet é essencialmente zero, e o `det(M)` calculado
   das entradas da matriz é ruído de arredondamento mesmo com 80 dígitos.
   A auditoria usa `prod(d_k*eta-b)`, `d_k=-2*a*x_k`, e grava
   `monodromy_det_log10` nos CSVs.

Não há amplificação catastrófica a corrigir: as entradas das monodromias
locais de 64 passos ficam em ~5–6 e as da monodromia completa em ~2–4. O
gargalo da v4.1 era a inconsistência entre corretor segmentado e auditoria
single shooting, combinada com uma órbita menos convergida — não uma quebra
da universalidade.

## Resultados

Critérios de aceitação (os mesmos da v4.1): fechamento, shooting e flip
abaixo de `3e-7`; menor retorno por divisor próprio acima de `1e-6`; spread
entre reconstruções de 8 e 16 segmentos abaixo de `2e-7` em `a`.

| eta | a1024 | flip segmentado | fechamento | menor retorno | spread 8/16 | delta(256,512,1024) | desvio de Feigenbaum |
|---:|---:|---:|---:|---:|---:|---:|---:|
| -0.30 | 0.9461668266164730 | 4.90e-12 | 4.58e-13 | 9.40e-05 | 5.66e-15 | 4.669195836810 | -0.000124% |
| +0.30 | 1.0865010399903983 | 1.37e-12 | 4.84e-13 | 6.66e-05 | 3.11e-15 | 4.669197647378 | -0.000085% |

A razão do nível 1024 está mais perto da constante de Feigenbaum
`4.6692016091` que a do nível 512 (desvio de ~-0,0005% na v4.0), como a
universalidade prevê. Tempo total da rodada: ~8 s para os dois sinais.

Arquivos: `fce_v42.py`, `audit_segmented_mp.py`,
`transitions_v42_p1024.csv`, `audits_v42_p1024.csv`,
`summary_v42_p1024.csv`, `failures_v42_p1024.csv` (vazio: 2/2 validados).
O código e os dados da v4.1 foram preservados sem alteração.
