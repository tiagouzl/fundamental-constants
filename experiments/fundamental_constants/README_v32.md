# FCE v3.2 — período 2048 em malha bidimensional 3×3

## Pergunta

A razão p512/p1024/p2048 observada no ponto central persiste em outras combinações independentes de dissipação `b` e deformação `c`?

Malha: `b ∈ {0.28, 0.30, 0.32}` e `c ∈ {-0.002, 0, +0.002}`. As soluções p1024 e p512 vêm da malha auditada v3.0.

## Método

- Semente p2048 em `a_seed = a1024 + 0.025*(a1024-a512)`.
- Um milhão de iterações de aquecimento por célula.
- Correção com 16 segmentos e auditoria independente com 8 segmentos.
- Verificação de todos os divisores próprios até 1024, inclusive retorno p1024.
- Floquet recalculado com 80 dígitos.

## Resultados

- 9/9 células concluídas.
- 9/9 auditorias aprovadas.
- Zero falhas.
- Média da razão `(a1024-a512)/(a2048-a1024)`: `4.669201243672`.
- Desvio padrão populacional: `8.960e-7`.
- Mínimo: `4.669200817292`; máximo: `4.669203751153`.
- Amplitude relativa: `0.00006283%`.
- Diferença entre soluções de 8 e 16 segmentos: entre `4.89e-15` e `6.88e-15`.
- Fechamento p2048: entre `3.22e-13` e `1.07e-12`.
- Resíduo Floquet: entre `2.15e-8` e `2.71e-8`.
- Retorno p1024 mínimo: entre `1.34e-5` e `1.37e-5`; período primitivo p2048 confirmado em todas as células.

## Interpretação e limites

A razão das três bifurcações mais recentes permanece próxima de 4.6692 em toda a malha p2048 3×3. Com a malha p512 5×5 e a malha p1024 3×3, a evidência de robustez local agora abrange três escalas sucessivas e parâmetros independentes.

Ainda não é prova de universalidade global nem limite matemático. O mapa pertence a uma família específica, as faixas de parâmetros são limitadas e p2048 continua finito. O próximo passo deve testar p4096 em pontos selecionados e, em paralelo, perturbar a estrutura do mapa para descobrir quais características são realmente necessárias.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v32
venv/bin/pytest -q tests/test_fce_v32.py
```
