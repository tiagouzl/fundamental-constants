# FCE v2.7 — malha bidimensional independente (b,c)

## Pergunta

A estabilidade observada nas trajetórias diagonais (v2.4) e axiais (v2.5/v2.6) permanece quando dissipação `b` e deformação cúbica `c` são escolhidas independentemente?

O mapa é

\[
x_{n+1}=1-a x_n^2+c x_n^3+y_n,\qquad y_{n+1}=b x_n.
\]

A malha usa `b ∈ {0.28, 0.30, 0.32}` e `c ∈ {-0.002, 0, +0.002}`: nove combinações, sem impor relação funcional entre os parâmetros.

## Inicialização e correção

Para cada célula e período, o chute inicial é um preditor aditivo construído com soluções axiais já validadas:

`q(b,c) ≈ q(b,0) + q(0.30,c) - q(0.30,0)`.

Esse preditor não é tratado como resultado. Cada célula é corrigida independentemente em parâmetros fixos com 16 segmentos de multiple shooting. A solução é auditada novamente com 8 segmentos independentes, órbita fechada, período primitivo e multiplicador de Floquet em 80 dígitos.

## Resultado

- 9/9 células concluídas.
- 27/27 auditorias (3 períodos × 9 células) validadas.
- Zero falhas de correção ou auditoria.
- Razão `(a256-a128)/(a512-a256)` média: `4.669181569941`.
- Desvio padrão populacional: `1.456e-6`.
- Mínimo: `4.669179832753`; máximo: `4.669183944589`.
- Amplitude relativa sobre a malha: `0.00008806%`.
- Maior diferença entre soluções de 8 e 16 segmentos: `3.08e-13`.
- Maior erro de fechamento: `6.86e-12` (16 segmentos).
- Maior resíduo Floquet: `1.32e-7` (16 segmentos).
- Períodos 128, 256 e 512 mantiveram a ordem das bifurcações e passaram na verificação de período mínimo.

## Interpretação e limites

A razão finita observada é notavelmente estável em toda esta malha 3×3, mesmo variando `b` e `c` independentemente. A primeira tentativa de correção por continuação direta falhou em alguns pontos positivos de `c`; a auditoria posterior com preditor aditivo e correção fixa resolveu as nove células. Portanto, aquelas falhas eram limitações do método de inicialização/corretor, não evidência de ausência da órbita.

Isto é evidência numérica robusta para esta família, faixa e períodos testados. Não demonstra convergência assintótica, universalidade em toda a superfície de parâmetros, nem identificação com uma constante física. Próximos testes necessários: refinar a malha, aumentar os períodos e variar a arquitetura do mapa.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v27
venv/bin/pytest -q tests/test_fce_v27.py
```
