# HG-01 — geração por composição de princípios (2026-12-24)

Desenho de Tiago. Famílias do HD-02 + negativos, treino 40
pontos uniformes [-0.3,1.3], teste OOD como antes.
- A composição algébrica: busca em feixe bottom-up sobre
  expressões (operações elementares, constantes otimizadas por
  escala/deslocamento afim final), deduplicação semântica por
  vetor de valores, tamanho até 7 nós.
- B kernel (baseline HD-03).
- C oráculo: ajusta a família geradora verdadeira (teto de
  identificabilidade; não é solução).
Recuperação OOD<0.02 fora do repertório = descoberta candidata.
