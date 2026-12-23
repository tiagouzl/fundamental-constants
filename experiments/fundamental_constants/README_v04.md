# FCE v0.4 — descoberta por caixa-preta

O detector recebe somente uma função escalar amostrável e um domínio. Não recebe
ordem crítica, posição do máximo nem família matemática. Primeiro localiza o
máximo global em uma grade, refina sua posição por busca áurea e estima a ordem
pela inclinação log-log do déficit simétrico em escalas próximas ao máximo.

A simetrização reduz contribuições ímpares locais. O ajuste inclui R² como
indicador de qualidade, mas R² alto não prova universalidade. O detector rejeita
máximos globais equivalentes múltiplos, pois não há uma única região crítica
identificada. O ruído é erro nas observações, não ruído dinâmico.

A ordem estimada é classificada entre ordens pares candidatas (2, 4, 6, 8, 10).
Casos fora desse conjunto podem ser rotulados incorretamente; isso é limitação
explícita do classificador discreto. Os resultados devem ser tratados como
exploratórios, não como prova de uma classe física.

Execução:

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v04
venv/bin/python -m experiments.fundamental_constants.fce_v04 --noise 1e-9
```
