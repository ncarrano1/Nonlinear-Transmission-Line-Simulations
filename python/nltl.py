"""Basic NLTL edge sharpener: independent Python solver (no SPICE).

States: inductor current i[k] and diode junction voltage vj[k] per section, plus
the last diode's current when package inductance is included.
C(V) = CJ0/(1+V/VJ)^M + CP for reverse bias V.
"""
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parent.parent

# Generic textbook values, not a real part.
P = dict(N=24, CJ0=100e-12, VJ=1.0, M=0.5, IS=1e-15, RS=1.0, RL=0.05,
         CP=0.0, LPK=0.0,
         V=300.0, Z0=50.0, TR=10e-9, PW=60e-9, TD=5e-9, TSTOP=140e-9)

def qeff(p):
    """Large-signal capacitance Q(V)/V for a step from 0 to V."""
    V, VJ, M = p['V'], p['VJ'], p['M']
    return p['CJ0']*VJ/(1-M)*((1+V/VJ)**(1-M)-1)/V + p['CP']

def design(p):
    Ce = qeff(p); L = p['Z0']**2*Ce
    Cv = p['CJ0']/(1+p['V']/p['VJ'])**p['M'] + p['CP']
    t0, t1 = np.sqrt(L*(p['CJ0']+p['CP'])), np.sqrt(L*Cv)
    return dict(Ceff=Ce, L=L, Cv=Cv, t_foot=t0, t_top=t1, t_shock=np.sqrt(L*Ce),
                squeeze=t0-t1, f_bragg=1/(np.pi*t1))

def src(t, p):
    a, r, w = p['TD'], p['TR'], p['PW']
    return 2*p['V']*np.interp(t, [a, a+r, a+r+w, a+2*r+w], [0, 1, 1, 0])

def simulate(p, linear=False, L=None, npts=14001, rtol=1e-7, full=False):
    N = p['N']; L = L or design(p)['L']; Ce = qeff(p); Vt = 0.025852*p.get('SERIES', 1)
    def cap(v):
        if linear: return np.full_like(v, Ce)
        x = 1+v/p['VJ']                       # reverse voltage positive
        c = p['CJ0']/np.maximum(x, .5)**p['M']
        lo = x < .5                           # SPICE FC=0.5 linear extension
        c = np.where(lo, p['CJ0']/.5**(1+p['M'])*(1-.5*(1+p['M'])-p['M']*v/p['VJ']), c)
        return c + p['CP']
    RS, RL, Z0, LP = p['RS'], p['RL'], p['Z0'], p['LPK']
    # Constant inductance matrix.  Branch currents: i[0..N-1], then the last
    # diode's current, which is independent only when LPK > 0.
    A = np.diag(np.full(N+1, L+2*LP)) - LP*(np.eye(N+1, k=1)+np.eye(N+1, k=-1))
    A[0, 0] = L+LP; A[N-1] = 0; A[N] = 0
    A[N-1, N-1] = L; A[N, N] = LP or 1.0
    if N > 1: A[N-1, N-1] += LP; A[N-1, N-2] = -LP
    Ai = np.linalg.inv(A)
    def unpack(y):
        i, vj = y[:N], y[N:2*N]
        if LP: idN = y[2*N]
        else:  idN = i[-1] - (vj[-1]+RS*i[-1])/(1+RS/Z0)/Z0
        idio = np.append(i[:-1]-i[1:], idN)       # current into each diode
        return i, vj, idio
    def derivs(t, y):
        i, vj, idio = unpack(y)
        e = vj + RS*idio                          # voltage behind package inductance
        vN = Z0*(i[-1]-idio[-1]) if LP else e[-1]
        rhs = np.empty(N+1)
        rhs[0] = src(t, p)-Z0*i[0]-e[0]
        rhs[1:N-1] = e[:N-2]-e[1:N-1]
        rhs[N-1] = e[N-2]-vN
        rhs[:N] -= RL*i
        rhs[N] = vN-e[-1] if LP else 0.0
        return i, vj, idio, e, vN, Ai@rhs
    def f(t, y):
        i, vj, idio, e, vN, di = derivs(t, y)
        leak = 0 if linear else p['IS']*(np.exp(np.clip(-vj/Vt, -50, 60))-1)
        out = np.concatenate((di[:N], (idio+leak)/cap(vj)))
        return np.append(out, di[N]) if LP else out
    t = np.linspace(0, p['TSTOP'], npts)
    s = solve_ivp(f, (0, t[-1]), np.zeros(2*N+(LP > 0)), t_eval=t, method='LSODA',
                  rtol=rtol, atol=1e-8, max_step=.2e-9)
    assert s.success, s.message
    v = np.empty((N, len(t)))
    for k in range(len(t)):
        i, vj, idio, e, vN, di = derivs(t[k], s.y[:, k])
        v[:-1, k] = e[:-1] + LP*(di[:N-1]-di[1:N]); v[-1, k] = vN
    vin = src(t, p)-Z0*s.y[0]
    if full: return t, vin, v, s.y[N:2*N]         # also junction voltages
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
