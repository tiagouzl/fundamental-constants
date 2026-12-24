# AD-03 — resultados (2026-12-24)

> **Ressalva (2026-12-24):** as estrategias de aquisicao que escolhem
> pontos (aleatoria, divergencia, informacao) permitem reobservar
> pontos ja consultados (como no AD-01). A repeticao nao e erro em si,
> mas o efeito dela nas conclusoes/estrategias nao foi medido; a
> ablacao post-hoc do AD-01 mostra que parte da vantagem da C pode
> depender das repeticoes.

> **Ressalva AD-02b (2026-12-24):** a mencao ao "AD-02 E" na
> Leitura abaixo vem do AD-02 original (C/D invalidos e
> `simplify_strong` defeituoso). No AD-02b corrigido, E teve
> mediana 0.117 — melhor que uniforme (0.189) e aleatoria (0.302),
> pior que C (0.090) e D (0.055) — e recuperacao 0/12; ver
> `RESULTS_AD02B.md`.

Protocolo em `PROTOCOL_AD03.md` (`110fb47`). OOD mediano por
célula (12 casos), abstenção 48/48 nos negativos.

| qualidade | aleatória | uniforme | divergência | informação |
|---|---|---|---|---|
| boa | 0.052 | **0.046** | 0.076 | 0.071 |
| parcial | 0.185 | 0.158 | **0.157** | 0.161 |
| enviesada | 0.260 | 0.141 | **0.102** | 0.109 |
| inadequada | 0.454 | 0.273 | **0.250** | 0.298 |

## Leitura

Dois fatos e uma surpresa:

1. **Qualidade das hipóteses domina tudo**: mediana vai de 0.046
   (boa) a 0.25+ (inadequada) — fator ~5, maior que qualquer
   efeito de aquisição dentro de uma linha.
2. **Divergência é a estratégia ativa mais robusta**: vence ou
   empata em parcial/enviesada/inadequada; informação fica atrás.
3. **Surpresa**: com hipóteses boas, aquisição ativa *piorou*
   (0.076 vs 0.046 uniforme) — o contrário do AD-01. Diferenças
   de desenho: orçamento 15 (vs 20), 2 sementes/família (vs 3),
   predição pelo melhor modelo (vs ponderada também registrada).
   Com biblioteca boa, o modelo certo já é identificado cedo e
   consultas concentradas nas bordas prejudicam o ajuste final;
   no AD-01 o ganho apareceu com mais orçamento/casos. Não
   declarar limiar: o padrão é interação, não limiar simples —
   aquisição ativa ajuda mais quando as hipóteses são medíocres
   mas discrimináveis, e atrapalha quando já são boas ou quando
   são simbólicas ruins (AD-02 E; ver ressalva AD-02b no topo).

Implicação para o planejador (AD-04): a decisão ativa/passiva
deve depender de diagnóstico interno de qualidade/estabilidade
das hipóteses, não de regra fixa.
