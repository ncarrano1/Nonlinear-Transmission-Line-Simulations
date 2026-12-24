"""Writes ltspice/nltl_basic.asc.  Change N in nltl.py (12 or more), then rerun this."""
from nltl import P, ROOT
N, PER, DX = P['N'], 12, 160
X0, Y0, DY = 192, 160, 304
o, w = [], []
def wire(*a): w.append('WIRE %d %d %d %d' % a)
def flag(x, y, n): w.append(f'FLAG {x} {y} {n}')
def part(sym, x, y, rot, name, val=None, extra=(), win=()):
    o.append(f'SYMBOL {sym} {x} {y} {rot}'); o.extend(win)
    o.append(f'SYMATTR InstName {name}')
    if val: o.append(f'SYMATTR Value {val}')
    o.extend(extra)
HW = ('WINDOW 0 32 56 VTop 2', 'WINDOW 3 5 56 VBottom 2')
# source and its 50 ohm resistance
part('voltage', -64, Y0, 'R0', 'V1', 'PULSE(0 {2*VPK} {TD} {TR} {TR} {PW})', win=('WINDOW 3 -32 160 Left 2',))
wire(-64, Y0, -64, Y0+16); flag(-64, Y0, 'gen'); flag(-64, Y0+96, 0)
part('res', -16, Y0+16, 'R270', 'Rsrc', '{Z0}', win=HW)
wire(-64, Y0, 0, Y0); wire(80, Y0, X0, Y0); flag(128, Y0, 'in')
for k in range(1, N+1):
    r, c = divmod(k-1, PER); x, y = X0+c*DX, Y0+r*DY
    if c == 0 and r: flag(x, y, f'n{k-1}')
    part('ind', x, y+16, 'R270', f'L{k}', '{L}', ('SYMATTR SpiceLine Rser={RL}',), HW)
    wire(x+16, y, x, y); wire(x+96, y, x+DX, y)
    xn = x+112
    wire(xn, y, xn, y+48)
    part('diode', xn+16, y+112, 'R180', f'D{k}', 'NLCAP', win=('WINDOW 0 -8 32 Left 2', 'WINDOW 3 0 0 Invisible 0'))
    flag(xn, y+112, 0); flag(x+DX, y, f'n{k}') if (c == PER-1 or k == N) else flag(xn, y, f'n{k}')
r, c = divmod(N-1, PER); x, y = X0+(c+1)*DX, Y0+r*DY
wire(x, y, x+64, y); wire(x+64, y, x+64, y+16)
part('res', x+48, y, 'R0', 'RLOAD', '{Z0}'); flag(x+64, y+96, 0)
yt = Y0+(r+1)*DY
def text(x, y, s, kind='!', sz=2): o.append(f'TEXT {x} {y} Left {sz} {kind}' + s.replace('\n', '\\n'))
text(-96, 48, f'Basic nonlinear transmission line edge sharpener, {N} sections', ';', 4)
text(-96, yt, '''.param VPK=300 Z0=50
.param TR=10n PW=60n TD=5n
.param CJ0=100p VJ=1 MJ=0.5 RSD=1 RL=0.05
.param Ceff=CJ0*VJ/(1-MJ)*((1+VPK/VJ)**(1-MJ)-1)/VPK
.param L=Z0*Z0*Ceff''')
text(-96, yt+176, '.model NLCAP D(Is=1e-15 N=1 Rs={RSD} Cjo={CJ0} Vj={VJ} M={MJ} Fc=0.5)\n.tran 0 140n 0 20p\n.options plotwinsize=0')
text(960, yt, f'''.meas TRAN Tr_gen TRIG V(gen)=0.2*VPK RISE=1 TARG V(gen)=1.8*VPK RISE=1
.meas TRAN Tr_n12 TRIG V(n12)=0.1*VPK RISE=1 TARG V(n12)=0.9*VPK RISE=1
.meas TRAN Tr_out TRIG V(n{N})=0.1*VPK RISE=1 TARG V(n{N})=0.9*VPK RISE=1
.meas TRAN Vpeak MAX V(n{N})
.meas TRAN Vtop AVG V(n{N}) FROM=40n TO=70n
.meas TRAN Tdelay TRIG V(gen)=VPK RISE=1 TARG V(n{N})=VPK/2 RISE=1
.meas TRAN L_used PARAM L''')
text(960, yt+256, 'D1..DN are reverse-biased diodes used only as voltage-dependent capacitors.\nGeneric model, not a real part. L is computed so the 300 V front sees Z0.', ';')
open(ROOT/'ltspice'/'nltl_basic.asc', 'w').write('\n'.join(['Version 4', 'SHEET 1 2500 1100']+w+o)+'\n')
