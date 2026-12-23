# FCE v2.1 — extensão da cascata até período 512

## Objetivo

Testar se a estabilidade numérica observada em p64/p128/p256 persiste na próxima duplicação, p512, em três deformações cúbicas representativas: `c=-0.010`, `c=0` e `c=+0.010`, com `b=0.30`.

O mapa é

\[
 x_{n+1}=1-a x_n^2+c x_n^3+y_n,\qquad y_{n+1}=0.30x_n.
\]

A razão finita avaliada é

\[
 \delta_{128,256,512}=\frac{a_{256}-a_{128}}{a_{512}-a_{256}}.
\]

## Procedimento

1. As âncoras p128 e p256 vêm dos ramos já acompanhados e validados na v2.0, no mesmo valor de `c`.
2. A órbita-semente p512 é selecionada por dinâmica direta, com burn-in de 1.000.000 iterações, no parâmetro `a_seed = a256 + 0.30*(a256-a128)`. Essa fração serve apenas para localizar uma órbita de período 512; não é usada para impor o valor da razão.
3. A fase encontrada é distribuída em 8 e 16 segmentos. Cada segmentação é corrigida separadamente por fechamento de órbita e condição flip (`tr(M)+det(M)+1=0`).
4. O corretor usa resíduo `long double`. As soluções são auditadas pelo validador MP de 80 dígitos.
5. A condição de período mínimo inclui os divisores próprios até 256, inclusive o retorno p256, que precisa ser diferente de zero.

## Resultados

- 3 deformações investigadas.
- 6 soluções p512 corrigidas (3 deformações × 2 segmentações).
- 3/3 deformações completas; nenhuma falha registrada.
- As segmentações 8 e 16 concordam em cada deformação.
- A razão finita `delta128/256/512` é aproximadamente 4.66918 nos três pontos.

Os valores exatos, resíduos e distâncias de retorno estão em `summary_v21_p512.csv` e `transitions_v21_p512.csv`.

## Limitações

- São apenas três pontos de deformação, não uma continuação contínua do ramo p512.
- A órbita-semente é selecionada por burn-in em uma janela parametrizada a partir de p128/p256; portanto, não é uma descoberta cega do ramo.
- A validação é numérica, para uma família específica de mapas suaves e invertíveis com `b=0.30`. Não prova universalidade matemática geral nem uma constante física fundamental.
- A razão é finita, construída com três bifurcações; não é uma estimativa assintótica certificada.
- O uso de 80 dígitos no cálculo de Floquet não remove o condicionamento intrínseco da órbita de período alto.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v21
venv/bin/pytest -q tests/test_fce_v21.py
```
