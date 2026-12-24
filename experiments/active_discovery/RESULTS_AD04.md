# AD-04 — resultados (2026-12-24)

> **Ressalva (2026-12-24):** as estrategias de aquisicao dos grupos
> A/C/D/E permitem reobservar pontos ja consultados (como no AD-01;
> so o B uniforme nao repete). A repeticao nao e erro em si, mas o
> efeito dela nas conclusoes/estrategias nao foi medido; a ablacao
> post-hoc do AD-01 mostra que parte da vantagem da C pode depender
> das repeticoes.

Protocolo em `PROTOCOL_AD04.md` (`70d3d01`). 48 casos positivos
(4 qualidades × 12) + negativos por grupo; abstenção 60/60.

| grupo | OOD mediano | pior caso |
|---|---|---|
| A aleatória | 0.170 | 1.278 |
| B uniforme | 0.167 | 0.612 |
| C divergência | 0.144 | 1.808 |
| D adaptativa | 0.144 | 1.808 |
| E oráculo | 0.155 | 1.808 |

Escolhas do D por qualidade (uniforme em X/12): boa 7, parcial 2,
enviesada 5, inadequada 4. OOD mediano do D por qualidade: boa
0.025, parcial 0.163, enviesada 0.099, inadequada 0.280.

## Leitura

A regra adaptativa simples empata com sempre-divergência na
mediana e não supera o oráculo de forma limpa — nesta bateria o
próprio oráculo (boa→uniforme) ficou atrás de C/D, ou seja, a
vantagem do uniforme com hipóteses boas do AD-03 não se repetiu
com sementes novas. Os indicadores observáveis distinguem
parcialmente a qualidade (uniforme escolhido mais em boa, menos
em parcial), mas enviesada/inadequada também disparam uniforme
quando um modelo errado ajusta bem os dados iniciais — o
indicador de resíduo é enganável por sobreajuste local.

Conclusão: seleção adaptativa por resíduo+peso é insuficiente;
o planejador precisa de indicadores de estabilidade/validação
cruzada, não só ajuste inicial. E a interação qualidade×aquisição
é instável entre baterias — mais sementes antes de regra geral.
