"""How fast can the C3D02065E line go inside its ratings?

python python/limits.py            check, tolerance test and plot (a few minutes)
python python/limits.py --search   also redo the design search (much longer)

Uses nltl_fast.c, compiled on first use, so a C compiler (cc) is needed.
"""
import ctypes, subprocess, sys
from multiprocessing import Pool
import numpy as np
from scipy.optimize import differential_evolution

from nltl import P, ROOT
from sic import DIODE as D, DVDT_MAX, FAST, RATED, VR_MAX

HERE = ROOT/'python'
V, Z0 = P['V'], P['Z0']
dp = ctypes.POINTER(ctypes.c_double)
_lib = None

def lib():
    global _lib
    if _lib is None:
        so, c = HERE/'nltl_fast.so', HERE/'nltl_fast.c'
        if not so.exists() or so.stat().st_mtime < c.stat().st_mtime:
            subprocess.run(['cc', '-O3', '-shared', '-fPIC', str(c), '-o', str(so), '-lm'], check=True)
        _lib = ctypes.CDLL(str(so))
    return _lib

def ceff(m, k):
    u, a = V/m, 1-D['M']
    return k/m*(D['CJ0']*D['VJ']/a*((1+u/D['VJ'])**a-1)/u + D['CP'])

def sim(N, m, k, L, R, lpk=D['LPK'], tol=None, load=Z0, dt=8e-12):
    """N sections, m diodes in series, k in parallel.  Returns summary numbers."""
    one = np.ones
    fc, fl, fr, fp = tol or (one((N, m)), one(N), one(N), one(N))
    La = np.broadcast_to(L, N)*fl
    T = 40e-9 + N*1.6*np.sqrt(La.mean()*ceff(m, k)); nt = int(T/dt)
    args = [La, np.broadcast_to(R, N)*fr+D['RS']*m/k, lpk*m/k*fp, (D['CJ0']*k*fc).ravel(), (D['CP']*k*fc).ravel(),
            np.array([D['VJ'], D['M'], P['RL'], Z0, load, V, P['TR'], P['TD']])]
    args = [np.ascontiguousarray(x, float) for x in args]
    o, vm, dm = np.empty(nt), np.empty(N*m), np.empty(N*m)
    bad = lib().run(N, m, *[x.ctypes.data_as(dp) for x in args], ctypes.c_double(dt), nt,
                    *[x.ctypes.data_as(dp) for x in (o, vm, dm)])
    if bad or o.max() < .9*V: return dict(rise=99, peak=9, dip=0, v=9e9, dvdt=9e9)
    t = np.arange(nt)*dt
    def x(l): j = np.argmax(o >= l); return np.interp(l, o[j-1:j+1], t[j-1:j+1])
    t9 = x(.9*V)
    return dict(rise=(t9-x(.1*V))*1e9, peak=o.max()/V, dip=o[(t > t9) & (t < t9+15e-9)].min()/V, v=vm.max(), dvdt=dm.max())

# --- tolerance -------------------------------------------------------------
# Assumed, uniform: diode C +/-10% lot and +/-10% part, L and R +/-5%,
# package inductance +/-30%, load +/-2%.
DESIGNS = {'6 sections, 2 parallel': (RATED['N'], 1, 2, Z0**2*ceff(1, 2), RATED['damp']),
           '22 sections, 2 series': (FAST['N'], 2, 1, FAST['L'], FAST['damp']),
           '22 sections, 2 series, pushed': (22, 2, 1, 22e-9, 12.0)}

def sample(a):
    name, seed = a
    N, m, k, L, R = DESIGNS[name]; g = np.random.default_rng(seed)
    u = lambda s, n=None: 1+g.uniform(-s, s, n)
    q = sim(N, m, k, L, R, tol=(u(.1)*u(.1, (N, m, k)).mean(2), u(.05, N), u(.05, N), u(.3)*np.ones(N)), load=Z0*u(.02))
    return q['rise'], q['v'], q['dvdt']

# --- search ----------------------------------------------------------------
# Keep 165 V/ns and 520 V per diode, 10% overshoot, and no dip below 90%.
def build(x, m, k):
    N = round(x[0]); u = np.linspace(-.5, .5, N)
    return N, m, k, Z0**2*ceff(m, k)*x[1]*x[3]**u, x[2]*x[4]**u

def cost(x, m, k, lpk):
    q = sim(*build(x, m, k), lpk=lpk)
    return q['rise'] + 10*(max(0, q['dvdt']/165-1)+max(0, q['v']/520-1)+3*max(0, q['peak']-1.1)+3*max(0, .9-q['dip']))

def search(a):
    m, k, lpk = a
    r = differential_evolution(cost, [(3, 45), (.6, 1.6), (0, 50/np.sqrt(k)), (.4, 2.5), (.3, 3)],
                               args=(m, k, lpk*1e-9), popsize=8, maxiter=30, seed=1, polish=False)
    return m, k, lpk, round(r.x[0]), r.fun

def main():
    csv = ROOT/'results'/'limits.csv'
    for n, d in DESIGNS.items():
        q = sim(*d); print(f"{n:31s} rise {q['rise']:.2f} ns  peak {q['peak']*V:.0f} V  diode {q['v']:.0f} V  {q['dvdt']:.0f} V/ns")
    with Pool() as pool:
        for n in DESIGNS:
            r, v, dv = np.array(pool.map(sample, [(n, s) for s in range(3000)], chunksize=50)).T
            print(f"{n:31s} 3000 cases: rise {np.percentile(r, 1):.2f}-{np.percentile(r, 99):.2f} ns (1-99%)  worst {v.max():.0f} V, "
                  f"{dv.max():.0f} V/ns  in ratings {100*np.mean((dv < DVDT_MAX) & (v < VR_MAX)):.1f}%")
        if '--search' in sys.argv:
            jobs = [(m, k, l) for m in (1, 2, 3, 4) for k in (1, 2, 3) for l in (5, 2, 1) if m*k < 7]
            rows = pool.map(search, jobs, chunksize=1)
            csv.write_text('series,parallel,package_nH,sections,rise_ns\n'+''.join('%d,%d,%g,%d,%.2f\n' % r for r in rows))
    import matplotlib.pyplot as plt
    d = np.genfromtxt(csv, delimiter=',', skip_header=1)
    MUT = '#666666'
    plt.rcParams.update({'font.size': 10, 'text.color': '#191919', 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': MUT,
                         'xtick.color': MUT, 'ytick.color': MUT, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(figsize=(7.2, 4.4), constrained_layout=True)
    for l, c, note in ((5, '#257de0', 'assumed for this package'), (2, '#f47230', 'low-inductance package'), (1, '#00b894', 'near bare die')):
        y = [d[(d[:, 0] == m) & (d[:, 2] == l), 4].min() for m in (1, 2, 3, 4)]
        ax.plot((1, 2, 3, 4), y, '-o', color=c, lw=2, ms=7); ax.text(4.08, y[-1], f'{l} nH, {note}', va='center')
    ax.set(xlim=(.8, 5.6), ylim=(0, 2.4), xticks=(1, 2, 3, 4), xlabel='Diodes in series per section', ylabel='Fastest 10–90% rise time found (ns)')
    ax.set_title('Speed limit inside the diode ratings, by package inductance', loc='left')
    ax.grid(axis='y', color='#e7e7e7', lw=.8); ax.set_axisbelow(True)
    fig.savefig(ROOT/'results'/'limits.png', dpi=160)

if __name__ == '__main__':
    main()
