# FCE v3.1 — extensão até período 2048

## Pergunta

A razão entre bifurcações consecutivas continua próxima do mesmo valor ao avançar de p1024 para p2048?

Teste no ponto central `b=0.30`, `c=0`, usando p512 e p1024 da v3.0 como âncoras.

## Método

- Semente p2048 em `a_seed = a1024 + f*(a1024-a512)`.
- Um milhão de iterações de aquecimento.
- Correção por multiple shooting com 16 segmentos e auditoria independente com 8 segmentos.
- Verificação dos divisores próprios até 1024, inclusive retorno p1024.
- Floquet recalculado com 80 dígitos.
- Repetição independente com `f=0.05` e `f=0.025`.

## Resultados

| Grandeza | Semente 5% | Semente 2,5% |
|---|---:|---:|
| `a2048` | 1.05804901862904 | 1.05804901862903 |
| `delta(512,1024,2048)` | 4.669200491058 | 4.669200941882 |
| Diferença 8/16 segmentos | `4.89e-15` | `6.00e-15` |

- Diferença entre os valores de `a2048`: `1.088e-14`.
- Diferença entre as razões: `4.508e-7`.
- Retorno p1024 das sementes: `6.62e-6` e `4.68e-6`.
- Fechamento final: `6.62e-15` e `3.28e-13`.
- Resíduo Floquet: `4.46e-8` e `2.43e-8`.
- As duas soluções passaram pela verificação de período primitivo e pelas auditorias independentes.

## Interpretação e limites

A razão entre as bifurcações mais recentes permanece próxima de 4.6692 em p2048. Duas frações de semente distintas recuperaram o mesmo parâmetro crítico até cerca de 14 casas decimais, reduzindo a possibilidade de convergência acidental do corretor.

É evidência numérica forte de convergência na cascata testada, mas ainda não é prova matemática de limite assintótico ou universalidade. O teste p2048 foi realizado no ponto central, não em toda a malha bidimensional. A extensão seguinte deve levar p2048 a alguns pontos fora do centro e, depois, investigar mudanças estruturais do mapa.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v31
venv/bin/python -m experiments.fundamental_constants.fce_v31_alt
```
