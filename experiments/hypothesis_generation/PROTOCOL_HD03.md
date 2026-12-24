# HD-03 — descoberta sem repertório estrutural (2026-12-24)

Desenho de Tiago. Famílias do HD-02 (fora do repertório, incl.
adversariais) + negativos, sementes novas.
- A kernel, B simbólica, C invariantes (como HD-01/02)
- D geração estrutural: procura transformações (x, log|x-c|,
  sqrt|x-c|, 1/(x-c), (x-c)^2, exp) e de y que linearizam a
  relação, escolhidas por validação interna; sem biblioteca de
  invariantes/famílias.
- E híbrido seletivo: escolhe entre A/C/D por erro em faixa de
  validação nas bordas do treino (extrapolação simulada), sem
  média automática.
Descoberta exige recuperação OOD<0.02 fora do repertório.
