# FCE v2.2 — varredura densa do ramo p512

## Método

- 41 valores de \(c\) em [-0.010,+0.010], passo 0.0005.
- Em cada ponto, recuperação independente de uma órbita estável p512 por burn-in de 1.000.000 iterações, seguida de correção multiple shooting.
- Correção independente com 8 e 16 segmentos.
- Validação em todos os pontos: fechamento p512, resíduo, período mínimo (divisores até 256), retorno p256 não nulo e concordância entre segmentações.
- Auditoria Floquet de 80 dígitos nos cinco pontos de controle.
- Razões finitas calculadas com âncoras p128/p256 da v2.0.

## Por que não é continuação contínua

A tentativa de transportar diretamente o vetor p512 do ponto anterior falhou já no primeiro passo de deformação em ambas as parametrizações de segmentação, mesmo com subdivisão adaptativa do passo. Para não mascarar esse condicionamento nem forçar um ramo por interpolação, esta versão usa recuperação dinâmica independente em cada ponto. Isso é um teste de consistência mais exigente contra dependência da fase/semente, mas não substitui uma continuação por pseudo-arclength.

## Limitações

O resultado continua numérico, finito e restrito à família de mapas estudada. Não prova universalidade matemática geral nem identifica uma constante física fundamental.

## Reprodução

    venv/bin/python -m experiments.fundamental_constants.fce_v22
    venv/bin/pytest -q tests/test_fce_v22.py


## Resultados

- 41/41 valores de `c` concluídos, sem falhas.
- 82 soluções p512 validadas: 41 com 8 segmentos e 41 com 16 segmentos.
- Maior diferença de `a512` entre segmentações: `1.57e-13`.
- Razão média `delta128/256/512`: `4.6691810796`; desvio padrão entre os 41 pontos: `1.84e-6`.
- Intervalo observado da razão: `4.6691750558` a `4.6691840130` (amplitude relativa de `0.000192%`).
- Maior resíduo rápido de multiple shooting: `9.99e-8`; maior erro de fechamento direto: `1.42e-12`.
- Maior resíduo flip nas cinco auditorias MP: `2.88e-9`; precisão de 80 dígitos.
- Menor distância de retorno p256: `6.89e-5`, confirmando que as órbitas p512 não colapsaram em período divisor.

A estabilidade da razão na grade é forte evidência numérica de robustez desta família específica. Não deve ser interpretada como prova assintótica: os pontos foram recuperados dinamicamente de forma independente, e a tentativa de continuação direta falhou por condicionamento numérico no primeiro passo.
