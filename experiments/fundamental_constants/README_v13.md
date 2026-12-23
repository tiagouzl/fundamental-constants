# FCE v1.3 — validação independente de p=128 por multiple shooting

## Pergunta

Os pontos de bifurcação flip de período 128 obtidos pela continuação pseudo-arclength da v1.2 persistem quando o mesmo problema é formulado como multiple shooting, com vários estados de seção e equações de fechamento por segmento?

## Formulação independente

Para `m` segmentos de comprimento `128/m`, o solucionador trata os `2m` componentes dos estados iniciais dos segmentos e o parâmetro `a` como incógnitas. Cada par de equações exige que a evolução de um segmento termine no estado inicial do segmento seguinte (o último fecha no primeiro). A condição de flip é aplicada ao traço da monodromia completa, usando `det(M)=(-b)^128` analiticamente. A dinâmica segmentada e os produtos de matrizes são avaliados com `mpmath` a 70 dígitos; o corretor não usa pseudo-arclength nem a função residual de shooting simples da v1.2.

Foram usados 4, 8 e 16 segmentos, em `b=0.10, 0.20, 0.30, 0.40`. As sementes iniciais vêm dos pontos v1.2 publicados; isso não é uma descoberta independente da órbita. A validação é independente no método de correção: todos os estados segmentares e `a` são novamente resolvidos em um sistema de equações de multiple shooting.

## Critérios

- Resíduo do sistema segmentado inferior a `2e-8`.
- Fechamento direto do ciclo completo inferior a `2e-7`.
- Resíduo flip recalculado por uma órbita completa em precisão estendida inferior a `2e-8`.
- Distância de fechamento para cada divisor próprio de 128 superior a `1e-6`.
- Concordância do parâmetro `a` entre 4, 8 e 16 segmentos inferior a `2e-7`.

Os critérios não usam a constante de Feigenbaum como alvo.

## Interpretação

A concordância entre formulações sustenta a robustez numérica dos pontos p=128 testados, mas não é prova formal: ambos os métodos partem de sementes v1.2, compartilham a mesma dinâmica matemática e usam aritmética de ponto flutuante nas incógnitas do corretor. O multiple shooting muda a formulação do problema e reduz a dependência de uma única órbita longa, mas não elimina condicionamento nem substitui análise de erro rigorosa.

Este resultado é uma validação numérica no mapa de Hénon, não uma descoberta de constante física fundamental nem prova de universalidade assintótica.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v13
PYTHONPATH=. venv/bin/pytest -q tests/test_fce_v13.py
```

Saída: `validation_multiple_shooting_v13.csv`.
