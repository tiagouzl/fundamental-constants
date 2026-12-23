"""FCE v0.4: descobre máximo e ordem crítica por amostragem de caixa-preta."""
from __future__ import annotations
import argparse, csv, math
from dataclasses import dataclass
from pathlib import Path
from typing import Callable
import numpy as np

ScalarFunction = Callable[[float], float]

@dataclass(frozen=True)
class Discovery:
    critical_point: float
    maximum_value: float
    estimated_order: float
    classified_order: int
    candidate_maxima: int
    fit_r_squared: float


def _refine_stationary_point(function: ScalarFunction, left: float, right: float, scale: float) -> tuple[float, float]:
    """Refina máximo via derivada central; mais robusto que valor direto
    quando o topo é tão plano que várias amostras arredondam ao mesmo float.
    """
    step = scale * 2e-4
    def derivative(x: float) -> float:
        return (function(x + step) - function(x - step)) / (2.0 * step)
    dl, dr = derivative(left), derivative(right)
    if dl < 0 or dr > 0:
        raise ValueError('não foi possível isolar um máximo suave')
    for _ in range(80):
        middle = (left + right) / 2.0
        dm = derivative(middle)
        if dm > 0:
            left = middle
        else:
            right = middle
    x = (left + right) / 2.0
    return x, float(function(x))


def discover_critical_point(function: ScalarFunction, domain: tuple[float,float]=(0.0,1.0), grid_size: int=4001) -> tuple[float,float,int]:
    if grid_size < 101 or domain[0] >= domain[1]:
        raise ValueError('domínio ou resolução inválidos')
    xs = np.linspace(domain[0], domain[1], grid_size)
    ys = np.asarray([function(float(x)) for x in xs], dtype=float)
    if not np.all(np.isfinite(ys)):
        raise ValueError('a função retornou valores não finitos')
    global_peak = float(np.max(ys))
    amplitude = max(float(np.ptp(ys)), 1.0)
    # Agrupa amostras contíguas indistinguíveis do pico global. Isso evita
    # interpretar um topo plano quantizado em float como dois máximos.
    near = np.flatnonzero(ys >= global_peak - 1e-7*amplitude)
    groups = np.split(near, np.where(np.diff(near) > 1)[0] + 1)
    groups = [g for g in groups if len(g) and 0 < g[0] < len(xs)-1]
    if not groups:
        raise ValueError('nenhum máximo interior detectado')
    if len(groups) != 1:
        raise ValueError(f'máximo global ambíguo: {len(groups)} candidatos equivalentes')
    i = int(groups[0][len(groups[0])//2])
    xstar, ymax = _refine_stationary_point(function, float(xs[i-1]), float(xs[i+1]), domain[1]-domain[0])
    # Conta picos locais resolvidos, não pequenas oscilações numéricas no topo.
    peaks = np.flatnonzero((ys[1:-1] > ys[:-2]) & (ys[1:-1] >= ys[2:])) + 1
    return xstar, ymax, len(peaks)


def discover_order(function: ScalarFunction, domain: tuple[float,float]=(0.0,1.0),
                   relative_noise: float=0.0, seed: int=1729, grid_size: int=4001) -> Discovery:
    if relative_noise < 0:
        raise ValueError('ruído deve ser não negativo')
    xstar, ymax, peak_count = discover_critical_point(function, domain, grid_size)
    rng = np.random.default_rng(seed)
    span = domain[1]-domain[0]
    radii = np.geomspace(span*0.0015, span*0.035, 34)
    logs_h, logs_d = [], []
    for h in radii:
        if xstar-h <= domain[0] or xstar+h >= domain[1]:
            continue
        left, right = function(xstar-float(h)), function(xstar+float(h))
        if relative_noise:
            sigma = relative_noise * max(abs(ymax), 1.0)
            left += float(rng.normal(0,sigma)); right += float(rng.normal(0,sigma))
        deficit = ymax-(left+right)/2
        if deficit > max(relative_noise*abs(ymax)*3, np.finfo(float).eps*abs(ymax)*8):
            logs_h.append(math.log(float(h))); logs_d.append(math.log(deficit))
    if len(logs_h) < 8:
        raise ValueError('sinal local insuficiente para estimar a ordem crítica')
    slope, intercept = np.polyfit(logs_h, logs_d, 1)
    predicted = slope*np.asarray(logs_h)+intercept
    residual = np.sum((np.asarray(logs_d)-predicted)**2)
    total = np.sum((np.asarray(logs_d)-np.mean(logs_d))**2)
    r2 = 1.0-residual/total if total else 1.0
    candidates=(2,4,6,8,10)
    classification=min(candidates,key=lambda z:abs(z-float(slope)))
    return Discovery(xstar,ymax,float(slope),classification,peak_count,float(r2))


def families() -> list[tuple[str,ScalarFunction]]:
    result=[]
    for order in (2,4,6):
        for shift, asym, higher in ((0.5,0.0,0.0),(0.37,0.18,0.12)):
            def fn(x, m=order, c=shift, a=asym, b=higher):
                y=x-c
                return 1.7-(y**m)+a*y**(m+1)+b*y**(m+2)
            result.append((f'order{order}_shift{shift:g}_asym{asym:g}',fn))
    # Controle: duas cúspides máximas equivalentes; detector deve rejeitar.
    result.append(('two_equal_peaks', lambda x: 1.0-min((x-.3)**2,(x-.7)**2)))
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--noise',type=float,default=0.0)
    parser.add_argument('--grid-size',type=int,default=4001)
    parser.add_argument('--output',type=Path,default=Path('experiments/fundamental_constants/results_discovery_v04.csv'))
    args=parser.parse_args(); rows=[]
    for name,fn in families():
        try:
            d=discover_order(fn,relative_noise=args.noise,grid_size=args.grid_size)
            row={'case':name,'critical_point':d.critical_point,'estimated_order':d.estimated_order,
                 'classified_order':d.classified_order,'candidate_maxima':d.candidate_maxima,
                 'fit_r_squared':d.fit_r_squared,'status':'classified'}
            print(f"{name}: x*={d.critical_point:.6f}, ordem={d.estimated_order:.4f}, classe={d.classified_order}, R²={d.fit_r_squared:.6f}")
        except ValueError as exc:
            row={'case':name,'critical_point':'','estimated_order':'','classified_order':'',
                 'candidate_maxima':'','fit_r_squared':'','status':f'rejected: {exc}'}
            print(f'{name}: REJEITADO — {exc}')
        rows.append(row)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    print(f'\nResultados: {args.output}')

if __name__=='__main__': main()
