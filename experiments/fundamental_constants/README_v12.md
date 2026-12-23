# FCE v1.2 — pseudo-arclength e Floquet em precisão estendida

## Objetivo

A v1.1 falhava ao continuar o ramo de período 64 em `b=0.29`. A v1.2 trata duas fontes diferentes de dificuldade:

1. **Parametrização ruim / ramo:** acompanha a curva de soluções no espaço `(x0, y0, a, b)` por pseudo-arclength (preditor tangente + corretor Newton), sem exigir que `b` seja uma coordenada global válida do ramo.
2. **Cancelamento no multiplicador secundário:** acumula o produto de Floquet e avalia `tr(M)+(-b)^p+1` com `mpmath` a 70 dígitos decimais. Em períodos altos, a dupla precisão perdia o pequeno determinante `(-b)^p`.

O sistema resolvido combina fechamento do ciclo com a condição de flip `lambda=-1`. O determinante analítico da monodromia é `(-b)^p`. O corretor e as coordenadas da curva permanecem em `float64`; a precisão estendida é aplicada à avaliação da dinâmica e do produto de Floquet.

## Resultado

Foram continuados quatro ramos (`p=16,32,64,128`) em sete valores de dissipação (`b=0.10, 0.15, ..., 0.40`): **28 pontos validados**. A falha de v1.1 em `p=64, b=0.29` foi superada; também foi possível acompanhar o ramo de período 128 por toda a faixa publicada.

| b | delta(16,32,64) | delta(32,64,128) |
|---:|---:|---:|
| 0,10 | 4,668035151 | 4,668935938 |
| 0,15 | 4,667957531 | 4,668909909 |
| 0,20 | 4,667828795 | 4,668872837 |
| 0,25 | 4,667626273 | 4,668821882 |
| 0,30 | 4,667325315 | 4,668753333 |
| 0,35 | 4,666903891 | 4,668661839 |
| 0,40 | 4,666350195 | 4,668539469 |

Para a razão mais tardia `delta(32,64,128)`, a média foi **4,668785030**, com desvio-padrão entre os sete valores de `b` de **0,000133051** e amplitude relativa de **0,00849%**. A diferença da média para a referência matemática externa 4,669201609 é de aproximadamente **0,00892%**. A referência não entra no solucionador nem no critério de aceitação.

A razão `delta(16,32,64)` tem média 4,667432450 e amplitude relativa de 0,0361%. A melhora da estimativa com o aumento dos períodos é consistente com convergência, mas sete valores de dissipação e uma faixa finita não constituem prova assintótica.

## Âncora de período 128

A âncora em `b=0.30` foi obtida a partir de uma órbita exploratória com parâmetro inicial `a=1.058005`, burn-in de 250.000 iterações e correção do sistema de fechamento + flip. A âncora e todos os pontos continuados passam pela verificação de período mínimo. Portanto, a continuação do ramo é automatizada, mas a localização inicial de p=128 ainda usa uma semente exploratória: não é descoberta cega.

## Validação numérica

Cada ponto publicado registra resíduos de fechamento e flip, verifica período mínimo contra todos os divisores próprios e identifica o método de continuação. A correção em `b` tenta Newton híbrido e, se necessário, Levenberg–Marquardt. Não são usados autovalores ou determinantes calculados em dupla precisão para inferir o multiplicador secundário.

## Reprodutibilidade

O experimento requer `numpy`, `scipy` e `mpmath` no ambiente de pesquisa; essas bibliotecas não são dependências do runtime de inferência Little Hawk.

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v12
PYTHONPATH=. venv/bin/pytest -q tests/test_fce_v12.py
```

Saídas: `transitions_v12.csv` e `ratios_v12.csv`.

## Interpretação e limites

- O resultado é uma experiência numérica no mapa de Hénon, não uma descoberta de constante física fundamental.
- O sucesso em p=64 mostra que a falha de v1.1 era metodológica/numericamente contornável, não evidência de inexistência do ramo.
- p=128 foi validado; p=256 ainda não foi localizado.
- As razões são estimativas em períodos finitos. A proximidade de Feigenbaum é evidência numérica, não prova de universalidade geral.
- A faixa coberta é `b∈[0.10,0.40]`; não extrapolar para qualquer dissipação ou sistema dinâmico.
