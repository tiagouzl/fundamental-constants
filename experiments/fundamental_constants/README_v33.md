# FCE v3.3 — extensão até período 4096

## Pergunta

A razão entre as bifurcações p1024, p2048 e p4096 continua próxima de 4.6692?

Teste no ponto central `b=0.30`, `c=0`, usando p1024 e p2048 da v3.2 como âncoras.

## Método

- Semente p4096 em `a_seed = a2048 + f*(a2048-a1024)`.
- Um milhão de iterações de aquecimento.
- Correção por multiple shooting com 16 segmentos e auditoria independente com 8 segmentos.
- Verificação dos divisores próprios até 2048, inclusive retorno p2048.
- Floquet recalculado com 80 dígitos.
- Repetição com duas frações de semente: 10% e 7,5%.

## Resultados

| Grandeza | Semente 10% | Semente 7,5% |
|---|---:|---:|
| `a4096` | 1.05804904276307 | 1.05804904276307 |
| `delta(1024,2048,4096)` | 4.669200005248 | 4.669200005248 |
| Diferença 8/16 segmentos | `0` | `0` |

- Diferença entre os valores de `a4096`: zero na precisão registrada.
- Retorno p2048 das sementes: `1.227e-6` e `1.068e-6`.
- Fechamento final: `8.26e-14` e `8.45e-14`.
- Resíduo de shooting: `3.35e-11` e `1.44e-9`.
- Resíduo Floquet: `1.33e-8` e `3.30e-8`.
- Período primitivo p4096 confirmado nas duas soluções.

## Interpretação e limites

A cascata foi estendida até p4096 no ponto central. Duas posições de semente recuperaram o mesmo parâmetro crítico até a precisão registrada, e a razão p1024/p2048/p4096 permanece próxima de 4.6692.

O retorno p2048 das sementes está relativamente próximo do limiar numérico de confirmação de período primitivo; por isso, esta solução deve ser tratada como evidência numérica forte, mas ainda requer repetição em maior precisão e em pontos adicionais do plano `(b,c)`. Não é prova de limite assintótico ou universalidade física.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v33
venv/bin/python -m experiments.fundamental_constants.fce_v33_alt
```
