# FCE v2.9 — extensão até período 1024

## Pergunta

A razão observada entre as bifurcações p128, p256 e p512 continua próxima do mesmo valor quando a cascata é estendida até p1024?

Teste inicial no ponto central `b=0.30`, `c=0`, usando como base as soluções p256 e p512 já auditadas na malha v2.8.

## Método

A órbita p1024 foi semeada em um parâmetro situado acima de `a512`, dentro da janela esperada de estabilidade p1024. Após 1.000.000 iterações de aquecimento, a órbita foi corrigida por multiple shooting com 16 segmentos. Uma segunda correção independente usou 8 segmentos. O período primitivo foi verificado contra os divisores próprios até 512; o multiplicador de Floquet foi recalculado com 80 dígitos.

Para verificar dependência da inicialização, o experimento foi repetido com duas frações diferentes do intervalo p256→p512: 10% e 5%.

## Resultado

| Grandeza | Semente 10% | Semente 5% |
|---|---:|---:|
| `a1024` | 1.05804890594234 | 1.05804890594239 |
| `delta(256,512,1024)` | 4.669197782226 | 4.669197376311 |
| Diferença 8/16 segmentos | `4.57e-14` | `0` |

- Diferença entre os valores de `a1024`: `4.574e-14`.
- Diferença entre as razões: `4.059e-7`.
- Retorno mínimo p512 das órbitas-semente: `1.91e-5` e `1.36e-5`.
- Fechamento final: `3.61e-13` e `1.02e-14`.
- Resíduo Floquet: `2.92e-7` e `6.21e-10`.
- As duas soluções passaram pelas auditorias de 8 e 16 segmentos e pela verificação de período primitivo.

## Interpretação e limites

A concordância de `a1024` sob duas inicializações distintas é um controle importante contra convergência acidental do corretor. A razão p256/p512/p1024 continua próxima de 4.6692. Isso amplia a evidência além de p512, mas ainda é um único ponto do plano `(b,c)` e apenas uma extensão finita da cascata. Não demonstra limite assintótico nem universalidade física.

Próximo passo: repetir p1024 em uma pequena malha bidimensional para verificar se a robustez observada no plano 5×5 até p512 persiste no período seguinte.

## Reprodução

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v29
venv/bin/python -m experiments.fundamental_constants.fce_v29_alt
```
