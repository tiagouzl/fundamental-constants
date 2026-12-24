# AD-05 — resultados da auditoria (2026-12-24)

> **Ressalva (2026-12-24):** a auditoria e pareada entre divergencia
> (que, como no AD-01, reobserva pontos ja consultados) e uniforme
> (grade fixa, sem repeticao). A repeticao nao e erro em si, mas o
> efeito dela nas conclusoes nao foi medido; a ablacao post-hoc do
> AD-01 mostra que parte da vantagem da C pode depender das
> repeticoes — a conclusao "divergencia vence uniforme" abaixo deve
> ser lida com essa ressalva.

Protocolo em `PROTOCOL_AD05.md` (`d08f468`). Diferenças pareadas
(divergência − uniforme; negativo = divergência melhor), bootstrap
sobre casos.

AD-03: boa −0.005 (IC68 −0.007..+0.001, vitória 58%), parcial
−0.014 (67%), enviesada −0.030 (92%), inadequada −0.019 (58%);
todas −0.011 (IC68 −0.016..−0.006, 69%).
AD-04: C−B −0.012 (IC68 −0.018..−0.007, 69%); por qualidade, boa
−0.003 (67%), parcial −0.017 (75%), enviesada −0.024 (67%),
inadequada −0.011 (67%). D−C mediana 0 (D vence 12,5% dos casos,
empata no resto por escolher divergência); E−C mediana 0
(oráculo vence 8,3%).

## Leitura

A auditoria pareada muda a conclusão do AD-03: **divergência vence
uniforme caso a caso em todos os níveis de qualidade, inclusive
boa** — a mediana agregada do AD-03 (0.076 vs 0.046) era efeito de
distribuição/cauda, não de casos típicos. A comparação é entre
aquisição que repete pontos (divergência) e grade fixa (uniforme);
como a ablação do AD-01 atribui parte da vantagem da C às
repetições, esta conclusão deve ser lida com essa ressalva. O
oráculo perdeu porque
sua regra (boa→uniforme) estava errada para estes casos: qualidade
por construção não é utilidade preditiva da estratégia. Seleção
adaptativa só tem espaço se identificar os casos minoritários em
que uniforme vence (~31%), o que exige indicadores melhores que
resíduo inicial. Até lá, divergência fixa é o baseline forte.
