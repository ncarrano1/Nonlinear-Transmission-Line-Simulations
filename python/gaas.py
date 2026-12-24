"""Picosecond NLTL: a tapered line of GaAs Schottky diodes on a chip.

Each section is a short high-impedance line (series L, skin-effect loss, shunt
Cl) loaded by a diode (series Rs, junction Cj).  Diodes and spacing shrink
toward the output, so the line can carry a faster edge as the edge sharpens.
Values are generic, in the range of published university chips (see README).
"""
import sys
from multiprocessing import Pool

import numpy as np

from nltl import ROOT

VJ, MJ, IS = 0.8, 0.5, 1e-14            # GaAs Schottky, uniform doping
G = dict(N=70, V=5.0, Z0=50.0, Z1=90.0,  # drive, system and unloaded line impedance
         T1=1.5e-12, T2=0.1e-12, SHAPE=2.5,  # line delay per section, first to last
         FD=1.7e12,                      # diode cutoff 1/(2 pi Rs Cavg)
         W=10e-6, TH=1.5e-6,             # effective conductor width and gold thickness (assumed)
         TR=25e-12, TD=5e-12)            # input ramp, 0-100 %
MM_PER_PS = 0.2998/np.sqrt((12.9+1)/2)   # coplanar line on GaAs

# Skin effect: series impedance K sqrt(s), written as parallel R-L pairs whose
# corner frequencies are spaced evenly from 3 GHz to 8 THz.
MU, SIGMA = 4e-7*np.pi, 4.1e7            # gold
POLES = 2*np.pi*np.geomspace(3e9, 8e12, 6)

def line_loss(p):
    """DC resistance and skin-effect resistors, ohm per mm."""
    K = np.sqrt(MU/SIGMA)/p['W']*1e-3; x = np.sqrt(POLES)
    return 1e-3/(SIGMA*p['W']*p['TH']), 2/np.pi*K*x*np.log(x[1]/x[0])

def cavg(V):
    """Average junction capacitance from 0 to V, relative to zero bias."""
    return VJ/(1-MJ)*((1+V/VJ)**(1-MJ)-1)/V

def design(**kw):
    p = {**G, **kw}; u = np.linspace(0, 1, p['N'])**p['SHAPE']
    tau = p['T1']*(p['T2']/p['T1'])**u
    L, Cl = p['Z1']*tau, tau/p['Z1']
    Cd = L/p['Z0']**2 - Cl                  # so a full step sees Z0
    mm = tau*1e12*MM_PER_PS
    return dict(p=p, L=L, Cl=Cl, Cd=Cd, CJ=Cd/cavg(p['V']), Rs=1/(2*np.pi*p['FD']*Cd), mm=mm,
                T=p['TD']+p['TR']+35e-12+1.1*np.sqrt(L*(Cl+Cd)).sum())

def simulate(d, linear=False, dt=None, tol=None):
    """Fixed-step RK4.  Returns time, output voltage and peak diode voltages."""
    p, L, Cl, Cd, CJ, Rs, mm = (d[k] for k in ('p', 'L', 'Cl', 'Cd', 'CJ', 'Rs', 'mm'))
    r0, rk = line_loss(p); R0, RK = r0*mm, rk[:, None]*mm; N, P = p['N'], POLES[:, None]
    if tol: CJ, Rs, R0, RK = CJ*tol['C'], Rs*tol['R'], R0*tol['loss'], RK*tol['loss']
    dt = dt or min(.02e-12, .5*(Rs*Cl*Cd/(Cl+Cd)).min()); n = int(d['T']/dt)
    def f(t, y):
        i, v, w, q = y[0], y[1], y[2], y[3:]            # q: currents in the skin-effect inductors
        up = np.concatenate(([2*p['V']*min(max((t-p['TD'])/p['TR'], 0), 1)-p['Z0']*i[0]], v[:-1]))
        g = (v-w)/Rs
        if linear: dw = g/Cd
        else: dw = (g+IS*np.expm1(np.minimum(-w/.02585, 40)))*np.maximum(1+w/VJ, .5)**MJ/CJ
        out = np.empty_like(y)
        out[0] = (up-v-R0*i-(RK*(i-q)).sum(0))/L
        out[1] = (i-np.append(i[1:], v[-1]/p['Z0'])-g)/Cl
        out[2] = dw; out[3:] = P*(i-q)
        return out
    y = np.zeros((3+len(POLES), N)); o = np.empty(n); vm = np.zeros(N)
    for k in range(n):
        t = k*dt; o[k] = y[1, -1]; vm = np.maximum(vm, y[2])
        a = f(t, y); b = f(t+dt/2, y+dt/2*a); c = f(t+dt/2, y+dt/2*b); e = f(t+dt, y+dt*c)
        y = y+dt/6*(a+2*b+2*c+e)
    return np.arange(n)*dt, o, vm

def edge(t, o):
    """10-90 % rise time in ps, relative to the settled output."""
    top = o[t > t[-1]-3e-12].mean()
    x = lambda l: (lambda k: np.interp(l, o[k-1:k+1], t[k-1:k+1]))(np.argmax(o >= l))
    return (x(.9*top)-x(.1*top))*1e12, top

def sample(seed):
    """One random chip.  Assumed: diode C +/-10% per chip and +/-2% per diode,
    diode resistance +/-15%, line loss +/-20%, all uniform."""
    g = np.random.default_rng(seed); u = lambda s, n=None: 1+g.uniform(-s, s, n)
    d = design(); c = u(.1)*u(.02, d['p']['N'])
    t, o, vm = simulate(d, tol=dict(C=c, R=u(.15)/c, loss=u(.2)))
    return (*edge(t, o), o.max(), vm.max())

def main():
    import matplotlib.pyplot as plt
    def row(tag, **kw):
        d = design(**kw); t, o, vm = simulate(d); r, top = edge(t, o)
        print(f'{tag:34s} rise {r:5.2f} ps  settled {top:.2f} V  peak {o.max():.2f} V  diode {vm.max():.1f} V  length {d["mm"].sum():.1f} mm')
        return d, t, o, r
    d, t, o, r = row('base design')
    print(f"  L {d['L'][0]*1e12:.0f} to {d['L'][-1]*1e12:.0f} pH, zero-bias diode {d['CJ'][0]*1e15:.0f} to {d['CJ'][-1]*1e15:.1f} fF, spacing {d['mm'][0]*1e3:.0f} to {d['mm'][-1]*1e3:.0f} um")
    tl, ol, _ = simulate(d, linear=True); print(f'  same line, fixed capacitors: {edge(tl, ol)[0]:.1f} ps')
    row('7 V drive', V=7.0)
    for f in (1e12, 5e12): row(f'diode cutoff {f/1e12:.0f} THz', FD=f)
    for w in (20e-6, 7e-6): row(f'effective conductor {w*1e6:.0f} um wide', W=w)
    if '--tolerance' in sys.argv:
        with Pool() as pool: x = np.array(pool.map(sample, range(500), chunksize=10)).T
        print(f'500 random chips: rise {np.percentile(x[0], 1):.2f}-{np.percentile(x[0], 99):.2f} ps (1-99%), '
              f'median {np.median(x[0]):.2f} ps, highest diode voltage {x[3].max():.1f} V')

    INK, MUT = '#191919', '#666666'
    plt.rcParams.update({'font.size': 10, 'text.color': INK, 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': MUT,
                         'xtick.color': MUT, 'ytick.color': MUT, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.6), constrained_layout=True)
    p = d['p']; ps = t*1e12; mid = ps[np.argmax(o > .5*edge(t, o)[1])]
    csv = ROOT/'results'/'ltspice_gaas.csv'; q = np.genfromtxt(csv, delimiter=',', skip_header=1) if csv.exists() else None
    for a in ax:
        a.plot(ps, p['V']*np.clip((t-p['TD'])/p['TR'], 0, 1), color='#257de0', lw=2, label='Input (into matched 50 Ω)')
        a.plot(tl*1e12, ol, color='#00b894', lw=2, ls=(0, (5, 2)), label='Output, fixed capacitors')
        a.plot(ps, o, color='#f47230', lw=2, label='Output, GaAs diodes')
        if q is not None: a.plot(q[:, 0], q[:, 1], 'o', ms=5, mfc='white', mec=INK, label='LTspice (GaAs diodes)')
        a.grid(axis='y', color='#e7e7e7', lw=.8); a.set_axisbelow(True); a.set_xlabel('Time (ps)'); a.set_ylim(-.2, 5.4)
    ax[0].set_ylabel('Voltage (V)'); ax[0].set_xlim(0, ps[-1]); ax[1].set_xlim(mid-6, mid+10)
    ax[0].set_title('Input and output', loc='left'); ax[1].set_title('Output edge, close up', loc='left')
    fig.legend(*ax[0].get_legend_handles_labels(), loc='outside lower center', ncol=4, frameon=False)
    fig.savefig(ROOT/'results'/'nltl_gaas.png', dpi=160)

if __name__ == '__main__':
    main()
