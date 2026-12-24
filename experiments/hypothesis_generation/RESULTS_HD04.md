# HD-04 — resultados (2026-12-24)

> **Ressalva (2026-12-24):** as estrategias de aquisicao que escolhem
> pontos (A aleatoria e C divergencia) permitem reobservar pontos ja
> consultados (como no AD-01; na C, a exclusao so vale dentro de
> cada lote de 5). A repeticao nao e erro em si, mas o efeito dela
> nas conclusoes/estrategias nao foi medido; a ablacao post-hoc do
> AD-01 mostra que parte da vantagem da C pode depender das
> repeticoes.

> **Ressalva AD-02b (2026-12-24):** a comparacao com o AD-02 na
> Leitura abaixo herda a errata: C/D eram invalidos e o
> `simplify_strong` era defeituoso. No AD-02b corrigido, C/D/E
> tiveram medianas 0.090/0.055/0.117, abaixo de uniforme (0.189)
> e aleatoria (0.302), embora a recuperacao tenha ficado em 1/12
> (C/D) e 0/12 (E). O resultado do HD-04 (B melhor) fica de pe;
> a generalizacao "uniforme vence sob ignorancia" nao se sustenta
> no AD-02b; ver `RESULTS_AD02B.md`.

Protocolo em `PROTOCOL_HD04.md` (`b82cc83`). 16 casos + 3
negativos por grupo; abstenção 3/3 em todos.

| grupo | OOD mediano | recuperação | pior caso |
|---|---|---|---|
| A aleatória | 0.103 | 2/16 | 0.381 |
| B uniforme | **0.053** | **5/16** | 0.225 |
| C divergência | 0.109 | 2/16 | 0.422 |

## Leitura

Experimentos discriminantes entre mecanismos fracos não
transformaram hipóteses ruins em boas: divergência foi a pior
estratégia, uniforme a melhor — mesmo padrão do AD-02 sob
ignorância estrutural. O seletor final escolheu o kernel em
quase tudo. Conclusão da noite: aquisição inteligente amplifica
hipóteses boas (AD-01, AD-05) mas não compensa geração
inadequada (AD-02, HD-04). O gargalo científico é gerar
hipóteses estruturalmente corretas; candidatos restantes da
matriz: propositor LLM maior/especializado (mini LLM-SR),
motor simbólico maduro (PySR), e invariantes aprendidos.
