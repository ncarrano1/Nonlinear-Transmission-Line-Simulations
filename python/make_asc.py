"""Writes the LTspice schematics in ltspice/ from the Python parameters.

nltl_basic.asc       generic diode            (parameters in nltl.py, N >= 12)
nltl_sic_direct.asc  C3D02065E, direct swap   (parameters in sic.py)
nltl_sic_rated.asc   C3D02065E, redesigned    (parameters in sic.py)
nltl_sic_fast.asc    C3D02065E, 2 in series   (parameters in sic.py)
nltl_gaas.asc        GaAs chip, picoseconds   (parameters in gaas.py)
"""
import numpy as np

import gaas
from nltl import P, ROOT
from sic import DIODE, DIRECT, FAST, RATED

HW = ('WINDOW 0 32 56 VTop 2', 'WINDOW 3 5 56 VBottom 2')
X0, Y0, XS = 192, 160, -288               # first section, and the source

def schematic(fname, title, N, parallel, damp, params, model, meas, note, tstop, sub=False, watch=0, series=1):
    PER, DX = 12, 160 if parallel == 1 else 288
    DY = (304 if not damp else 416) + 96*(series-1)
    o, w = [], []
    def wire(*a): w.append('WIRE %d %d %d %d' % a)
    def flag(x, y, n): w.append(f'FLAG {x} {y} {n}')
    def part(sym, x, y, rot, name, val=None, extra=(), win=()):
        o.append(f'SYMBOL {sym} {x} {y} {rot}'); o.extend(win)
        o.append(f'SYMATTR InstName {name}')
        if val: o.append(f'SYMATTR Value {val}')
        o.extend(extra)
    def diode(x, y, name, val, gnd=True):                 # cathode at (x, y), anode grounded
        part('diode', x+16, y+64, 'R180', name, val, ('SYMATTR Prefix X',) if sub else (),
             ('WINDOW 0 -8 32 Right 2', 'WINDOW 3 0 0 Invisible 0'))
        if gnd: flag(x, y+64, 0)
    part('voltage', XS, Y0, 'R0', 'V1', 'PULSE(0 {2*VPK} {TD} {TR} {TR} {PW})', win=('WINDOW 3 -32 160 Left 2',))
    wire(XS, Y0, XS, Y0+16); flag(XS, Y0, 'gen'); flag(XS, Y0+96, 0)
    part('res', -16, Y0+16, 'R270', 'Rsrc', '{Z0}', win=HW)
    wire(XS, Y0, 0, Y0); wire(80, Y0, X0, Y0); flag(128, Y0, 'in')
    for k in range(1, N+1):
        r, c = divmod(k-1, PER); x, y = X0+c*DX, Y0+r*DY
        if c == 0 and r: flag(x, y, f'n{k-1}')
        part('ind', x, y+16, 'R270', f'L{k}', '{L}', ('SYMATTR SpiceLine Rser={RL}',), HW)
        wire(x+16, y, x, y); wire(x+96, y, x+DX, y)
        xn, yd, pre = x+112, y+48, 'XD' if sub else 'D'
        if damp:
            wire(xn, y, xn, y+16); part('res', xn-16, y, 'R0', f'Rd{k}', '{RDAMP}'); yd = y+128
            wire(xn, y+96, xn, yd)
            flag(xn, yd, f'd{k}')
        else: wire(xn, y, xn, yd)
        for m in range(parallel):
            xd = xn+96*m
            if m: wire(xd-96, yd, xd, yd)
            val = 'NLCAP' if not sub else 'SIC2A_MON' if (k, m) == (watch, 0) else 'SIC2A'
            for s in range(series):
                tag = '' if parallel*series == 1 else 'abcdefgh'[m+s]
                diode(xd, yd+96*s, f'{pre}{k}{tag}', val if s == 0 else 'SIC2A', gnd=s == series-1)
                if s < series-1:
                    wire(xd, yd+96*s+64, xd, yd+96*(s+1)); flag(xd, yd+96*(s+1), f's{k}{tag}')
        flag(x+DX, y, f'n{k}') if (c == PER-1 or k == N) else flag(xn, y, f'n{k}')
    r, c = divmod(N-1, PER); x, y = X0+(c+1)*DX, Y0+r*DY
    wire(x, y, x+64, y); wire(x+64, y, x+64, y+16)
    part('res', x+48, y, 'R0', 'RLOAD', '{Z0}'); flag(x+64, y+96, 0)
    yt = Y0+(r+1)*DY
    def text(x, y, s, kind='!', sz=2): o.append(f'TEXT {x} {y} Left {sz} {kind}' + s.replace('\n', '\\n'))
    text(XS, 48, title, ';', 4)
    text(XS, yt, params)
    text(XS, yt+32*(params.count('\n')+2), model+f'\n.tran 0 {tstop} 0 20p\n.options plotwinsize=0')
    text(1000, yt, meas); text(1000, yt+32*(meas.count('\n')+3), note, ';')
    (ROOT/'ltspice'/fname).write_text('\n'.join(['Version 4', 'SHEET 1 2500 1200']+w+o)+'\n', encoding='ascii')

def gaas_asc():
    d = gaas.design(); p = d['p']; N = p['N']; PER, DX, DY = 14, 208, 304
    o, w = [], []
    def wire(*a): w.append('WIRE %d %d %d %d' % a)
    def flag(x, y, n): w.append(f'FLAG {x} {y} {n}')
    def part(sym, x, y, rot, name, *attrs, win=()):
        o.append(f'SYMBOL {sym} {x} {y} {rot}'); o.extend(win); o.append(f'SYMATTR InstName {name}')
        o.extend(f'SYMATTR {a}' for a in attrs)
    def text(x, y, s, kind='!', sz=2): o.append(f'TEXT {x} {y} Left {sz} {kind}' + s.replace('\n', '\\n'))
    part('voltage', XS, Y0, 'R0', 'V1', 'Value PULSE(0 {2*VPK} {TD} {TR} {TR} 1n)', win=('WINDOW 3 -32 160 Left 2',))
    wire(XS, Y0, XS, Y0+16); flag(XS, Y0, 'gen'); flag(XS, Y0+96, 0)
    part('res', -16, Y0+16, 'R270', 'Rsrc', 'Value {Z0}', win=HW)
    wire(XS, Y0, 0, Y0); wire(80, Y0, X0, Y0); flag(128, Y0, 'in')
    for k in range(1, N+1):
        r, c = divmod(k-1, PER); x, y = X0+c*DX, Y0+r*DY
        if c == 0 and r: flag(x, y, f'n{k-1}')
        part('ind', x, y+16, 'R270', f'XL{k}', f"Value LINE L={d['L'][k-1]*1e12:.3f}p MM={d['mm'][k-1]:.5f}", 'Prefix X', win=(HW[0], 'WINDOW 3 0 0 Invisible 0'))
        wire(x+16, y, x, y); wire(x+96, y, x+DX, y)
        xc, xd = x+112, x+176
        wire(xc, y, xc, y+48); part('cap', xc-16, y+48, 'R0', f'C{k}', f"Value {d['Cl'][k-1]*1e15:.4f}f", win=('WINDOW 0 -8 8 Right 1', 'WINDOW 3 24 56 Left 1'))
        flag(xc, y+112, 0)
        wire(xd, y, xd, y+48)
        part('diode', xd+16, y+112, 'R180', f'D{k}', 'Value GAAS', f"Value2 {d['CJ'][k-1]*1e15:.4f}", win=('WINDOW 0 -8 56 Left 1', 'WINDOW 3 0 0 Invisible 0', 'WINDOW 123 0 0 Invisible 0'))
        flag(xd, y+112, 0); flag(x+DX if (c == PER-1 or k == N) else xc, y, f'n{k}')
    r, c = divmod(N-1, PER); x, y = X0+(c+1)*DX, Y0+r*DY
    wire(x, y, x+64, y); wire(x+64, y, x+64, y+16)
    part('res', x+48, y, 'R0', 'RLOAD', 'Value {Z0}'); flag(x+64, y+96, 0)
    yt = Y0+(r+1)*DY; T = d['T']; rs1 = 1/(2*np.pi*p['FD']*1e-15*gaas.cavg(p['V']))
    r0, rk = gaas.line_loss(p)
    sub = f'.subckt LINE a b\\nL0 a 0x {{L}} Rser={{{r0:.4f}*MM}} Rpar=1g\\n'.replace('0x', 'x0')
    for j, (rj, pj) in enumerate(zip(rk, gaas.POLES)):
        z = 'b' if j == len(rk)-1 else f'x{j+1}'
        sub += f'R{j+1} x{j} {z} {{{rj:.4f}*MM}}\\nL{j+1} x{j} {z} {{{rj/pj*1e15:.4f}f*MM}} Rser=1u Rpar=1g\\n'
    sub += '.ends'
    text(XS, 48, f'Picosecond NLTL: {N} GaAs Schottky diodes on a chip, tapered', ';', 4)
    text(XS, yt, f".param VPK={p['V']:g} Z0={p['Z0']:g} TR={p['TR']*1e12:g}p TD={p['TD']*1e12:g}p\n"
         f".model GAAS D(Is=1e-17 N=1 Cjo=1f Rs={rs1:.3f} Vj={gaas.VJ} M={gaas.MJ} Fc=0.5)\n"
         f'.tran 0 {T*1e12:.1f}p 0 0.02p\n.options plotwinsize=0')
    text(XS, yt+192, sub.replace('\\n', '\n'))
    text(1200, yt, f'.meas TRAN Vtop AVG V(n{N}) FROM={T*1e12-3:.1f}p TO={T*1e12:.1f}p\n'
         f'.meas TRAN T10 WHEN V(n{N})=0.1*Vtop RISE=1\n.meas TRAN T90 WHEN V(n{N})=0.9*Vtop RISE=1\n'
         f'.meas TRAN Tr_out PARAM T90-T10\n.meas TRAN Vpeak MAX V(n{N})')
    text(1200, yt+224, 'The number on each diode is its area: 1 = 1 fF at zero bias, with Rs scaling as 1/area.\n'
         'Generic values in the range of published GaAs chips. Not a specific foundry process.\n'
         'Each LINE block is a length of line: L in pH, MM long, with skin-effect loss from the subcircuit.\n'
         'Rpar=1g turns off the damping LTspice adds to inductors by default, which hides picosecond edges.', ';')
    (ROOT/'ltspice'/'nltl_gaas.asc').write_text('\n'.join(['Version 4', 'SHEET 1 3400 2200']+w+o)+'\n', encoding='ascii')

def meas(N, *extra):
    return '\n'.join([
        '.meas TRAN Tr_gen TRIG V(gen)=0.2*VPK RISE=1 TARG V(gen)=1.8*VPK RISE=1',
        f'.meas TRAN Tr_out TRIG V(n{N})=0.1*VPK RISE=1 TARG V(n{N})=0.9*VPK RISE=1',
        f'.meas TRAN Vpeak MAX V(n{N})', f'.meas TRAN Vtop AVG V(n{N}) FROM=40n TO=70n', *extra])

SRC = '.param VPK=300 Z0=50\n.param TR=10n PW=60n TD=5n\n'

def basic():
    N = P['N']
    schematic('nltl_basic.asc', f'Basic nonlinear transmission line edge sharpener, {N} sections', N, 1, 0,
        SRC+'.param CJ0=100p VJ=1 MJ=0.5 RSD=1 RL=0.05\n.param Ceff=CJ0*VJ/(1-MJ)*((1+VPK/VJ)**(1-MJ)-1)/VPK\n.param L=Z0*Z0*Ceff',
        '.model NLCAP D(Is=1e-15 N=1 Rs={RSD} Cjo={CJ0} Vj={VJ} M={MJ} Fc=0.5)',
        meas(N, '.meas TRAN Tr_n12 TRIG V(n12)=0.1*VPK RISE=1 TARG V(n12)=0.9*VPK RISE=1',
             f'.meas TRAN Tdelay TRIG V(gen)=VPK RISE=1 TARG V(n{N})=VPK/2 RISE=1', '.meas TRAN L_used PARAM L'),
        'D1..DN are reverse-biased diodes used only as voltage-dependent capacitors.\n'
        'Generic model, not a real part. L is computed so the 300 V front sees Z0.', '140n')

def sic(fname, title, cfg, worst):
    d = DIODE
    prm = (SRC+f".param CJ0={d['CJ0']*1e12:g}p VJ={d['VJ']} MJ={d['M']} CPAR={d['CP']*1e12:g}p\n"
           f".param RSD={d['RS']} LPK={d['LPK']*1e9:g}n RL=0.05"
           + (f" NPAR={cfg['parallel']}" if 'L' not in cfg else '')
           + (f" RDAMP={cfg['damp']}" if cfg['damp'] else '')
           + (f"\n.param L={cfg['L']*1e9:g}n" if 'L' in cfg else
              '\n.param Ceff=NPAR*(CJ0*VJ/(1-MJ)*((1+VPK/VJ)**(1-MJ)-1)/VPK+CPAR)\n.param L=Z0*Z0*Ceff'))
    body = 'D1 a x DSIC\nCP a x {CPAR}\nLP x k {LPK}\n'
    mdl = ('.model DSIC D(Is=1e-16 N=1 Rs={RSD} Cjo={CJ0} Vj={VJ} M={MJ} Fc=0.5)\n'
           f'.subckt SIC2A a k\n{body}.ends\n'
           f'.global vj\n.subckt SIC2A_MON a k\n{body}E1 vj 0 x a 1\n.ends')
    schematic(fname, title, cfg['N'], cfg.get('parallel', 1), cfg['damp'], prm, mdl,
        meas(cfg['N'], '.meas TRAN Vdiode_max MAX V(vj)', '.meas TRAN dVdt_max MAX D(V(vj))', '.meas TRAN L_used PARAM L'),
        'Diode model fitted to typical values in the public Wolfspeed C3D02065E datasheet.\n'
        f'V(vj) is the voltage across the most stressed diode (section {worst}).\n'
        'Not the manufacturer model. LPK (package inductance) is an assumed value.\n'
        'Datasheet limits: 650 V and 200 V/ns.', '160n', sub=True, watch=worst, series=cfg.get('series', 1))

if __name__ == '__main__':
    from sic import study
    basic(); gaas_asc()
    for f, t, cfg in (('nltl_sic_direct.asc', 'NLTL with SiC diodes swapped in directly (exceeds dV/dt rating)', DIRECT),
                      ('nltl_sic_rated.asc', 'NLTL redesigned to stay inside the SiC diode ratings', RATED),
                      ('nltl_sic_fast.asc', 'Fast NLTL, two SiC diodes in series per section, inside ratings', FAST)):
        s = study(**cfg); sic(f, t, cfg, s['dvdt'].argmax()+1)
