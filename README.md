# Fundamental Constants

Experimentos numéricos sobre universalidade e emergência, separados do
[Little Hawk](https://github.com/tiagouzl/little-hawk) em 2026-12-23 — eles
nasceram dentro daquele repositório, mas não fazem parte do motor de
inferência e têm dependências próprias (SciPy, mpmath, Numba).

## Frentes

- `experiments/fundamental_constants/` — Fundamental Constants Engine:
  quando uma razão adimensional é universal e quando muda ao alterar a
  estrutura microscópica. Detector de parâmetros superestáveis e razões de
  Feigenbaum em mapas unidimensionais (v01–v46), com auditorias, falhas e
  sumários em CSV ao lado do código. Comece por
  `experiments/fundamental_constants/README.md` e siga os `README_vNN.md`
  na ordem das versões.
- `experiments/physics_emergence/` — emergência de comportamento físico em
  sistemas simples, começando pelo modelo de Ising
  (`experiments/physics_emergence/README.md`).
- `experiments/blind_discovery/` — descoberta cega com um modelo pequeno
  (Qwen2.5-0.5B): extrair, conduzir e interpretar.
- `experiments/symbolic_discovery/` — busca simbólica própria (SR-01 a
  SR-04).
- `experiments/active_discovery/` — escolha ativa de experimentos (AD-01 a
  AD-05).
- `experiments/hypothesis_generation/` — geração de hipóteses (HD-01 a HD-04)
  e composição de leis (HG-01 a HG-08b). A linha HG está **encerrada**: ver
  `docs/relatorio-negativo-hg.md`.

Nas quatro últimas, comece pelos arquivos `PROTOCOL*.md` e `RESULTS*.md`.

## Como rodar

Requer Python 3.10+.

```bash
python3 -m venv venv
source venv/bin/activate
pip install -e ".[dev]"

# um experimento
python -m experiments.fundamental_constants.fce_v01 --doublings 6

# testes
python -m pytest tests/ -q
```

Os comandos nos `README_vNN.md` históricos usam `venv/bin/python` a partir
da raiz do projeto — continuam válidos com o venv criado acima.

## Critério científico

O resultado esperado não é que todos os sistemas produzam a mesma constante.
É que sistemas com a mesma estrutura local crítica compartilhem a mesma
constante, enquanto uma mudança na ordem do máximo crítico produza outra.
As simulações são demonstrações matemáticas de universalidade; não
demonstram que essas constantes sejam fundamentais da natureza.
