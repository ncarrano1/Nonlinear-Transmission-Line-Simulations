"""Basic NLTL edge sharpener: independent Python solver (no SPICE).

State per section: inductor current i[k] and diode junction charge, carried as
junction voltage vj[k].  C(V) = CJ0/(1+V/VJ)^M for reverse bias V.
"""
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parent.parent

# Generic textbook values, not a real part.
P = dict(N=24, CJ0=100e-12, VJ=1.0, M=0.5, IS=1e-15, RS=1.0, RL=0.05,
         V=300.0, Z0=50.0, TR=10e-9, PW=60e-9, TD=5e-9, TSTOP=140e-9)

def qeff(p):
    """Large-signal capacitance Q(V)/V for a step from 0 to V."""
    V, VJ, M = p['V'], p['VJ'], p['M']
    return p['CJ0']*VJ/(1-M)*((1+V/VJ)**(1-M)-1)/V

def design(p):
    Ce = qeff(p); L = p['Z0']**2*Ce
    Cv = p['CJ0']/(1+p['V']/p['VJ'])**p['M']
    t0, t1 = np.sqrt(L*p['CJ0']), np.sqrt(L*Cv)
    return dict(Ceff=Ce, L=L, Cv=Cv, t_foot=t0, t_top=t1, t_shock=np.sqrt(L*Ce),
                squeeze=t0-t1, f_bragg=1/(np.pi*t1))

def src(t, p):
    a, r, w = p['TD'], p['TR'], p['PW']
    return 2*p['V']*np.interp(t, [a, a+r, a+r+w, a+2*r+w], [0, 1, 1, 0])

def simulate(p, linear=False, L=None, npts=14001, rtol=1e-7):
    N = p['N']; L = L or design(p)['L']; Ce = qeff(p); Vt = 0.025852
    def cap(v):
        if linear: return np.full_like(v, Ce)
        x = 1+v/p['VJ']                       # reverse voltage positive
        c = p['CJ0']/np.maximum(x, .5)**p['M']
        lo = x < .5                           # SPICE FC=0.5 linear extension
        c = np.where(lo, p['CJ0']/.5**(1+p['M'])*(1-.5*(1+p['M'])-p['M']*v/p['VJ']), c)
        return c
    def nodes(i, vj):
        out = np.append(i[1:], 0.0)
        v = vj + p['RS']*(i-out)
        v[-1] = (vj[-1]+p['RS']*i[-1])/(1+p['RS']/p['Z0'])
        out[-1] = v[-1]/p['Z0']
        return v, out
    def f(t, y):
        i, vj = y[:N], y[N:]
        v, out = nodes(i, vj)
        up = np.concatenate(([src(t, p)-p['Z0']*i[0]], v[:-1]))
        idio = 0 if linear else p['IS']*(np.exp(np.clip(-vj/Vt, -50, 60))-1)
        return np.concatenate(((up-v-p['RL']*i)/L, (i-out+idio)/cap(vj)))
    t = np.linspace(0, p['TSTOP'], npts)
    s = solve_ivp(f, (0, t[-1]), np.zeros(2*N), t_eval=t, method='LSODA', rtol=rtol, atol=1e-8, max_step=.2e-9)
    assert s.success, s.message
    v = np.array([nodes(s.y[:N, k], s.y[N:, k])[0] for k in range(len(t))]).T
    vin = src(t, p)-p['Z0']*s.y[0]
    return t, vin, v

def rise(t, v, V):
    """10-90 % of the target amplitude V, first crossings."""
    def x(l):
        k = np.argmax(v >= l); return np.interp(l, v[k-1:k+1], t[k-1:k+1])
    return x(.9*V)-x(.1*V)

def main():
    import matplotlib.pyplot as plt
    p, d = P, design(P)
    csv = ROOT/'results'/'ltspice_out.csv'
    t, vin, v = simulate(p, npts=28001)
    tl, _, vl = simulate(p, linear=True, npts=28001)
    o, V, ns = v[-1], p['V'], t*1e9
    print(f"L = {d['L']*1e9:.2f} nH   Ceff = {d['Ceff']*1e12:.2f} pF   Bragg cutoff = {d['f_bragg']/1e6:.0f} MHz")
    print(f"output rise   {rise(t, o, V)*1e9:.3f} ns   (same line, fixed capacitors: {rise(tl, vl[-1], V)*1e9:.2f} ns)")
    print(f"output peak   {o.max():.0f} V   highest node inside line: {v.max():.0f} V at n{v.max(1).argmax()+1}")
    print(f"output fall   {rise(t, o[::-1], V)*1e9:.1f} ns")
    INK, MUT = '#191919', '#666666'
    plt.rcParams.update({'font.size': 10, 'text.color': INK, 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': MUT,
                         'xtick.color': MUT, 'ytick.color': MUT, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.6), constrained_layout=True)
    for a in ax:
        a.plot(ns, src(t, p)/2, color='#257de0', lw=2, label='Input (into matched 50 Ω)')
        a.plot(tl*1e9, vl[-1], color='#00b894', lw=2, ls=(0, (5, 2)), label='Output, fixed capacitors')
        a.plot(ns, o, color='#f47230', lw=2, label='Output, nonlinear line')
        if csv.exists():
            c = np.genfromtxt(csv, delimiter=',', skip_header=1)
            a.plot(c[:, 0], c[:, 1], 'o', ms=5, mfc='white', mec=INK, label='LTspice (nonlinear line)')
        a.grid(axis='y', color='#e7e7e7', lw=.8); a.set_axisbelow(True); a.set_xlabel('Time (ns)'); a.set_ylim(-15, 360)
    ax[0].set_ylabel('Voltage (V)'); ax[0].set_xlim(0, 130); ax[1].set_xlim(4, 32)
    ax[0].set_title('Full pulse', loc='left'); ax[1].set_title('Rising edge', loc='left')
    fig.legend(*ax[0].get_legend_handles_labels(), loc='outside lower center', ncol=4, frameon=False)
    fig.savefig(ROOT/'results'/'nltl_basic.png', dpi=160)
    print("\nsections  rise (ns)  peak (V)")
    for n in (8, 12, 16, 20, 24, 28, 32):
        ts, _, vs = simulate({**p, 'N': n}, npts=28001)
        print(f"{n:8d}  {rise(ts, vs[-1], V)*1e9:9.2f}  {vs[-1].max():8.0f}")

if __name__ == '__main__':
    main()
