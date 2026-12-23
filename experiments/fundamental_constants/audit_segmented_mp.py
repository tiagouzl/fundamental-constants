"""Auditoria segmentada em mpmath da condicao de flip (FCE).

Motivacao (v4.1, periodo 1024): o corretor e multiple shooting (16 segmentos,
cada um propagado por period/16 passos a partir do estado corrigido q_i),
mas a auditoria mp_flip de fce_v41.py itera os `period` passos em single
shooting a partir da condicao inicial float64. Em orbita longa instavel, o
erro inicial (~1e-16) e amplificado pela direcao instavel e a orbita que o
mpmath percorre deixa de ser a orbita periodica corrigida; a monodromia
medida ao longo dela nao audita a solucao.

Esta auditoria segmenta do mesmo jeito que o corretor: para cada segmento,
parte do q_i gravado, propaga period/segments passos em mpmath calculando a
monodromia local L_i, e so entao multiplica os L_i em alta precisao.
Diagnosticos acompanham:
  - continuidade entre segmentos (fim do segmento i vs q_{i+1} gravado);
  - det(M) contra o produto direto dos determinantes por passo,
    prod(d_k*eta - b), d_k = -2*a*x_k + 3*c*x_k^2;
  - magnitude das entradas de L_i e de M (amplificacao / cancelamento);
  - comparacao com a auditoria single-shooting original, nos mesmos dados.

Uso (raiz do repo):  python experiments/fundamental_constants/audit_segmented_mp.py
Somente leitura: nao altera CSVs, codigo nem Git.
"""

from __future__ import annotations

import csv
from pathlib import Path

import mpmath as mp

BASE = Path(__file__).resolve().parent
DPS = 80


def _matmul(A, B):
    return (
        A[0] * B[0] + A[1] * B[2],
        A[0] * B[1] + A[1] * B[3],
        A[2] * B[0] + A[3] * B[2],
        A[2] * B[1] + A[3] * B[3],
    )


def _propagate(x, y, a, b, c, eta, steps):
    """Propaga `steps` iteracoes; devolve (x, y, L, det_produto)."""
    l00, l01, l10, l11 = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1)
    det_prod = mp.mpf(1)
    for _ in range(steps):
        d = -2 * a * x + 3 * c * x * x
        det_prod *= d * eta - b
        l00, l01, l10, l11 = (
            d * l00 + l10,
            d * l01 + l11,
            b * l00 + eta * l10,
            b * l01 + eta * l11,
        )
        x, y = 1 - a * x * x + c * x * x * x + y, b * x + eta * y
    return x, y, (l00, l01, l10, l11), det_prod


def audit_segmented(q, a, b, c, eta, period, segments=16):
    """q: lista de strings (estados gravados); a/b/c/eta: strings ou numeros."""
    with mp.workdps(DPS):
        a, b, c, eta = (mp.mpf(str(v)) for v in (a, b, c, eta))
        states = [(mp.mpf(q[2 * i]), mp.mpf(q[2 * i + 1])) for i in range(segments)]
        length = period // segments
        M = (mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1))
        det_prod = mp.mpf(1)
        continuity = mp.mpf(0)
        max_local = mp.mpf(0)
        for i, (x0, y0) in enumerate(states):
            x, y, L, dp = _propagate(x0, y0, a, b, c, eta, length)
            nx, ny = states[(i + 1) % segments]
            continuity = max(continuity, abs(x - nx), abs(y - ny))
            max_local = max(max_local, *(abs(v) for v in L))
            det_prod *= dp
            M = _matmul(L, M)
        trace = M[0] + M[3]
        # det(M) pelas entradas e ruido quando |det| << 10^-DPS (aqui o
        # determinante verdadeiro e ~1e-200 ou menor): o produto por passo
        # e o valor confiavel, e e ele que entra na condicao de flip.
        det = M[0] * M[3] - M[1] * M[2]
        return {
            "flip_residual": abs(trace + det_prod + 1),
            "trace": trace,
            "det": det,
            "det_product": det_prod,
            "det_rel_diff": abs(det - det_prod) / max(abs(det_prod), mp.mpf("1e-300")),
            "continuity": continuity,
            "max_local_entry": max_local,
            "max_M_entry": max(abs(v) for v in M),
        }


def audit_single_shooting(q, a, b, c, eta, period):
    """Replica o mp_flip de fce_v41.py: period passos a partir de q_0."""
    with mp.workdps(DPS):
        a, b, c, eta = (mp.mpf(str(v)) for v in (a, b, c, eta))
        x, y = mp.mpf(q[0]), mp.mpf(q[1])
        x_end, y_end, M, det_prod = _propagate(x, y, a, b, c, eta, period)
        trace = M[0] + M[3]
        # det(M) pelas entradas e ruido quando |det| << 10^-DPS (aqui o
        # determinante verdadeiro e ~1e-200 ou menor): o produto por passo
        # e o valor confiavel, e e ele que entra na condicao de flip.
        det = M[0] * M[3] - M[1] * M[2]
        return {
            "flip_residual": abs(trace + det_prod + 1),
            "closure": max(abs(x_end - x), abs(y_end - y)),
            "det": det,
            "det_product": det_prod,
        }


def _fmt(v):
    return mp.nstr(v, 4, strip_zeros=False)


def run_case(label, row, eta):
    period = int(row["period"])
    q = [row[f"q_{i:02d}"] for i in range(32)]
    seg = audit_segmented(q, row["a_flip_16seg"], row["b"], row["c"], eta, period)
    single = audit_single_shooting(
        q, row["a_flip_16seg"], row["b"], row["c"], eta, period
    )
    print(f"\n{label}: periodo={period} eta={eta} a={row['a_flip_16seg']}")
    print(
        f"  flip gravado no CSV (single-shooting) : {row.get('flip_residual_mp', '-')}"
    )
    print(
        f"  flip single-shooting reproduzido      : {_fmt(single['flip_residual'])}"
        f"  (fechamento {_fmt(single['closure'])})"
    )
    print(f"  flip segmentado (16 seg, mp {DPS} dps)   : {_fmt(seg['flip_residual'])}")
    print(f"  continuidade entre segmentos          : {_fmt(seg['continuity'])}")
    print(
        f"  tr(M)={_fmt(seg['trace'])}  det(M)={_fmt(seg['det'])}"
        f"  det produto={_fmt(seg['det_product'])}  dif. rel.={_fmt(seg['det_rel_diff'])}"
    )
    print(
        f"  max|L_i|={_fmt(seg['max_local_entry'])}  max|M|={_fmt(seg['max_M_entry'])}"
    )
    return seg, single


def main():
    with (BASE / "audits_v40_memory.csv").open(newline="", encoding="utf-8") as h:
        rows = list(csv.DictReader(h))
    for eta in ("-0.3", "0.3"):
        row = next(r for r in rows if r["eta"] == eta and r["period"] == "512")
        run_case(f"v4.0 validado, eta={eta}", row, eta)

    with (BASE / "transitions_v30_p1024_grid.csv").open(
        newline="", encoding="utf-8"
    ) as h:
        rows = list(csv.DictReader(h))
    anchor = next(r for r in rows if r["b"] == "0.3" and r["c"] == "0.0")
    run_case("ancora v3.0/v4.1, eta=0", anchor, "0.0")


if __name__ == "__main__":
    main()
