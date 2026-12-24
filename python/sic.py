"""NLTL with a real part: Wolfspeed C3D02065E, 650 V 2 A SiC Schottky (TO-252-2).

The model is fitted here to typical values in the public datasheet (Rev. 7).
It is not the manufacturer's SPICE model.  Package inductance is not in the
datasheet, so LPK is an assumption and is swept below.
"""
import numpy as np
from scipy.optimize import least_squares

from nltl import P, ROOT, design, rise, simulate, src

VR_MAX, DVDT_MAX = 650.0, 200.0                       # V, V/ns
DATA = {'C(0 V) pF': 175, 'C(200 V) pF': 10.5, 'C(400 V) pF': 8.5,
        'QC(400 V) nC': 5.8, 'EC(400 V) uJ': 0.8}

def predict(x):
    c = lambda v: x[0]/(1+v/x[1])**x[2] + x[3]
    v = np.linspace(0, 20, 200001)**2
    return np.array([c(0), c(200), c(400), np.trapezoid(c(v), v)/1e3, np.trapezoid(c(v)*v, v)/1e6])

def fit():
    target = np.array(list(DATA.values()))
    w = np.array([.05, .05, .05, .05, .1])
    return least_squares(lambda x: np.log(predict(x)/target)/w, [170, 1, .45, 2],
                         bounds=([50, .3, .3, 0], [250, 3, .8, 8])).x

# Rounded fit result; RS and IS follow the datasheet forward equation at 25 C.
DIODE = dict(CJ0=169.3e-12, VJ=2.187, M=0.7912, CP=5.754e-12, RS=0.225, IS=1e-16, LPK=5e-9)

def line(N, parallel=1, series=1, damp=0.0, L=None, **kw):
    """Line parameters with stacked diodes and a damping resistor per section.

    Identical diodes in series share the voltage equally, so a stack behaves
    like one diode with 1/series of the capacitance at series times the voltage.
    """
    m, k, d = series, parallel/series, {**DIODE, **kw}
    return {**P, 'N': N, 'TSTOP': 160e-9, 'CJ0': d['CJ0']*k, 'CP': d['CP']*k, 'IS': d['IS']*parallel,
            'VJ': d['VJ']*m, 'M': d['M'], 'RS': d['RS']/k+damp, 'LPK': d['LPK']/k, 'SERIES': m}

DIRECT = dict(N=24, parallel=1, damp=0.0)
RATED = dict(N=6, parallel=2, damp=6.2)
FAST = dict(N=22, series=2, damp=15.0, L=24e-9)

def study(**kw):
    p = line(**kw)
    L = kw.get('L') or design(p)['L']
    t, _, v, vj = simulate(p, L=L, npts=32001, full=True)
    vj = vj/p['SERIES']                                # per diode
    dv = np.abs(np.gradient(vj, t, axis=1)).max(1)/1e9
    return dict(p=p, t=t, v=v, vj=vj, L=L, rise=rise(t, v[-1], p['V'])*1e9, peak=v[-1].max(),
                fall=rise(t, v[-1][::-1], p['V'])*1e9, vjmax=vj.max(1), dvdt=dv)

def report(tag, r):
    print(f"{tag:26s} L {r['L']*1e9:5.1f} nH  rise {r['rise']:5.2f} ns  peak {r['peak']:4.0f} V  "
          f"diode {r['vjmax'].max():4.0f} V (section {r['vjmax'].argmax()+1})  "
          f"dV/dt {r['dvdt'].max():4.0f} V/ns (section {r['dvdt'].argmax()+1})  fall {r['fall']:.1f} ns")

def main():
    import matplotlib.pyplot as plt
    x = fit()
    print('fit: CJ0 %.1f pF  VJ %.3f V  M %.4f  CP %.3f pF' % tuple(x))
    for (k, want), got in zip(DATA.items(), predict(x)): print(f'  {k:14s} datasheet {want:6.1f}  model {got:6.2f}')
    a, b, c = study(**DIRECT), study(**RATED), study(**FAST)
    report('direct swap', a); report('6 sections', b); report('22 sections, 2 in series', c)
    print('6 sections, assumed package inductance:')
    for lp in (2, 5, 10): report(f'  {lp} nH', study(**RATED, LPK=lp*1e-9))

    INK, MUT, C1, C2, C3, C4 = '#191919', '#666666', '#257de0', '#f47230', '#00b894', '#f2a600'
    plt.rcParams.update({'font.size': 10, 'text.color': INK, 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': MUT,
                         'xtick.color': MUT, 'ytick.color': MUT, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.6), constrained_layout=True)
    t = a['t']; ns = t*1e9; w = ax[0]
    w.plot(ns, src(t, a['p'])/2, color=C1, lw=2, label='Input (into matched 50 Ω)')
    w.plot(ns, a['v'][-1], color=C2, lw=2, label='Direct swap, 24 sections')
    w.plot(ns, b['v'][-1], color=C3, lw=2, label='Redesigned, 6 sections')
    w.plot(ns, c['v'][-1], color=C4, lw=2, label='Fast, 22 sections, 2 in series')
    csv = ROOT/'results'/'ltspice_sic.csv'
    if csv.exists():
        q = np.genfromtxt(csv, delimiter=',', skip_header=1)
        for j in (1, 2, 3): w.plot(q[:, 0], q[:, j], 'o', ms=4.5, mfc='white', mec=INK, label='LTspice' if j == 1 else None)
    w.set(xlim=(4, 50), ylim=(-15, 480), xlabel='Time (ns)', ylabel='Voltage (V)'); w.set_title('Rising edge at the output', loc='left')
    w = ax[1]
    w.plot(range(1, 25), a['dvdt'], '-o', color=C2, lw=2, ms=6); w.plot(range(1, 7), b['dvdt'], '-o', color=C3, lw=2, ms=6)
    w.plot(range(1, 23), c['dvdt'], '-o', color=C4, lw=2, ms=6)
    w.axhline(DVDT_MAX, color=INK, lw=1.2, ls=(0, (4, 3))); w.text(24, DVDT_MAX+12, 'Datasheet limit, 200 V/ns', ha='right')
    w.set(ylim=(0, 880), xlabel='Section', ylabel='Peak dV/dt across each diode (V/ns)'); w.set_title('Diode stress along the line', loc='left')
    for q in ax: q.grid(axis='y', color='#e7e7e7', lw=.8); q.set_axisbelow(True)
    fig.legend(*ax[0].get_legend_handles_labels(), loc='outside lower center', ncol=5, frameon=False)
    fig.savefig(ROOT/'results'/'nltl_sic.png', dpi=160)

if __name__ == '__main__':
    main()
