# FCE v1.6 — resgate do ramo p=256 em b=0.35

A tentativa anterior inicializava a órbita a partir do estado padrão `(0.1, 0.1)`. Em `b=0.35`, esse estado não cai na bacia de atração da órbita p=256 dentro da janela estreita estudada. A v1.6 usa a fase `(x0,y0)` da órbita p=128 publicada na v1.2 e um parâmetro de semente situado logo acima da estimativa da bifurcação p=256. A semente é apenas inicialização: o parâmetro final é corrigido pelo sistema de multiple shooting, com fechamento segmentado e condição flip.

Foram usadas 8 e 16 segmentações, avaliação de dinâmica e Floquet a 80 dígitos e verificações diretas de fechamento, período mínimo e condição `lambda=-1`. A razão reportada é a estimativa finita `(a128-a64)/(a256-a128)`.

A seleção da fase e da janela é guiada pelos ciclos p=64 e p=128 conhecidos; portanto, o procedimento não é uma descoberta cega. A concordância entre segmentações testa a robustez numérica, não prova unicidade ou universalidade assintótica.

```bash
venv/bin/python -m experiments.fundamental_constants.fce_v16
PYTHONPATH=. venv/bin/pytest -q tests/test_fce_v16.py
```
