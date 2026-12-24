"""Layout study for the fast SiC line: strays from the KiCad board, then the line.

python python/layout.py              extract the board, simulate 24 sections, draw
python python/layout.py --options    also compare four layout ideas (slow)
python python/layout.py --tolerance  also run 3000 random cases (slow)

Capacitance comes from the field solver below (within 4% of the standard
microstrip formula).  Loop inductance comes from FastHenry; set FASTHENRY to its
path to recompute it, otherwise the saved values in results/ are used.
"""
import json, os, re, subprocess, sys, tempfile
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from numba import njit

from nltl import ROOT
from sic import DIODE as D

H, ER = 1.6, 4.3          # board thickness (mm) and relative permittivity
BOND = 1.5e-9             # inductance per diode beyond a flat strap (assumed)
N, L, RD = 24, 21.5e-9, 10.0
STRAYS = ROOT/'results'/'layout_strays.json'

# --- capacitance of flat copper on both board faces (method of moments) -----
E0=8.854e-12
def corners(xf,yf,x,y): return [(xf[:,None]-x[None,:,i],yf[:,None]-y[None,:,j],(1 if (i+j)%2==0 else -1)) for i in(0,1) for j in(0,1)]
def pot(xf,yf,z,X,Y):
    s=0
    for a,b,sg in corners(xf,yf,X,Y):
        r=np.sqrt(a*a+b*b+z*z); t=a*np.log(np.maximum(b+r,1e-30))+b*np.log(np.maximum(a+r,1e-30))
        if z: t=t-z*np.arctan2(a*b,z*r)
        s=s+sg*t
    return s/(4*np.pi)
def ez(xf,yf,z,X,Y):
    s=0
    for a,b,sg in corners(xf,yf,X,Y): s=s+sg*np.arctan2(a*b,abs(z)*np.sqrt(a*a+b*b+z*z))
    return np.sign(z)*s/(4*np.pi)
def lines(vals,lo,hi,fine,sig,grow=1.6):
    v=sorted(set([lo,hi]+[round(x,4) for x in vals if lo<x<hi])); out=[lo]
    c0,c1=min(sig),max(sig)
    for a,b in zip(v,v[1:]):
        if b<=c0 or a>=c1:
            seg=[0]; d=fine
            while seg[-1]+d<b-a: seg.append(seg[-1]+d); d*=grow
            seg=np.array(seg+[b-a]); 
            if len(seg)>2 and seg[-1]-seg[-2]<.5*(seg[-2]-seg[-3]): seg=np.delete(seg,-2)
            out+=list(a+seg[1:]) if a>=c1 else list(b-seg[::-1][1:])
        else: n=max(1,int(np.ceil((b-a)/fine))); out+=list(a+(b-a)*np.arange(1,n+1)/n)
    return np.array(out)
def solve(top,bot,box,h,er,fine=.6):
    """top/bot: list of (name,x0,x1,y0,y1), later entries win; None name clears copper."""
    xs=[r[i] for r in top+bot for i in(1,2)]; ys=[r[i] for r in top+bot for i in(3,4)]
    sg=[r for r in top+bot if r[0] not in('G',None)]
    gx=lines(xs,box[0],box[1],fine,[r[i] for r in sg for i in(1,2)]); gy=lines(ys,box[2],box[3],fine,[r[i] for r in sg for i in(3,4)])
    X=np.array([(a,b) for a,b in zip(gx,gx[1:]) for _ in gy[1:]]); Y=np.array([(a,b) for _ in gx[1:] for a,b in zip(gy,gy[1:])])
    xc,yc=X.mean(1),Y.mean(1); n=len(xc); A=(X[:,1]-X[:,0])*(Y[:,1]-Y[:,0])
    def own(rects):
        o=np.full(n,'',dtype=object)
        for nm,x0,x1,y0,y1 in rects: o[(xc>x0)&(xc<x1)&(yc>y0)&(yc<y1)]=nm or ''
        return o
    o=np.concatenate((own(top),own(bot))); names=sorted(set(o)-{''})
    mm=1e-3; Xm,Ym,xm,ym,hm=X*mm,Y*mm,xc*mm,yc*mm,h*mm
    P0,Ph=pot(xm,ym,0,Xm,Ym),pot(xm,ym,hm,Xm,Ym); Eu,Ed=ez(xm,ym,hm,Xm,Ym),ez(xm,ym,-hm,Xm,Ym)
    et=np.r_[np.ones(n),np.full(n,er)]; eb=np.r_[np.full(n,er),np.ones(n)]; bare=o==''
    M=np.empty((2*n,2*n),np.float64); M[:n,:n]=P0; M[n:,n:]=P0; M[:n,n:]=Ph; M[n:,:n]=Ph; del P0,Ph
    for off,E,o0 in ((0,Eu,n),(n,Ed,0)):
        k=np.where(bare[off:off+n])[0]; M[k+off]=0; M[np.ix_(k+off,np.arange(o0,o0+n))]=(et-eb)[k+off][:,None]*E[k]; M[k+off,k+off]=((et+eb)/2)[k+off]
    R=np.array([(o==k).astype(float) for k in names]).T
    q=np.linalg.solve(M,R); del M
    Epv=np.vstack((Eu@q[n:],Ed@q[:n])); free=et[:,None]*(q/2+Epv)+eb[:,None]*(q/2-Epv)
    a2=np.r_[A,A]*mm*mm; C=np.array([[(free[:,j]*a2)[o==i].sum() for j in range(len(names))] for i in names])*E0*1e12
    return names,(C+C.T)/2,2*n
def pairs(names,C):
    d={}
    for i,a in enumerate(names):
        for j,b in enumerate(names):
            if i<j: d[a,b]=-C[i,j]
    for i,a in enumerate(names): d[a,'inf']=C[i].sum()
    return d

# --- copper from the KiCad file --------------------------------------------
def blocks(s,key):
    for m in re.finditer(r'\('+key+r'[\s"]',s):
        d=0
        for e in range(m.start(),len(s)):
            d+=(s[e]=='(')-(s[e]==')')
            if d==0: break
        yield s[m.start():e+1]
def copper(path):
    s=open(path).read(); R=[]
    num=lambda k,b:[float(x) for x in re.search(r'\('+k+r' ([-\d. ]+)\)',b).group(1).split()]
    for f in blocks(s,'footprint'):
        ref=re.search(r'"Reference" "([^"]+)"',f).group(1); a=num('at',f); x0,y0,th=a[0],a[1],np.radians(a[2] if len(a)>2 else 0)
        for p in blocks(f,'pad'):
            n=re.search(r'\(net "([^"]+)"',p); 
            if not n: continue
            q=num('at',p); w,h=num('size',p); X=x0+q[0]*np.cos(th)+q[1]*np.sin(th); Y=y0-q[0]*np.sin(th)+q[1]*np.cos(th)
            if abs(np.sin(th))>.5: w,h=h,w
            R.append((ref,n.group(1).strip('/'),'B' if '"B.Cu"' in p else 'F',X-w/2,X+w/2,Y-h/2,Y+h/2))
    for g in blocks(s,'segment'):
        a,b,w=num('start',g),num('end',g),num('width',g)[0]/2; n=re.search(r'\(net "([^"]+)"',g).group(1).strip('/'); l=re.search(r'layer "(.)',g).group(1)
        R.append(('trk',n,l,min(a[0],b[0])-w,max(a[0],b[0])+w,min(a[1],b[1])-w,max(a[1],b[1])+w))
    for z in blocks(s,'zone'):
        P=[tuple(map(float,q)) for q in re.findall(r'\(xy ([-\d.]+) ([-\d.]+)\)',z[:z.index('filled_polygon')])]; ys=sorted({p[1] for p in P})
        for a,b in zip(ys,ys[1:]):
            m=(a+b)/2; c=sorted(p[0] for p,q in zip(P,P[1:]+P[:1]) if p[0]==q[0] and min(p[1],q[1])<m<max(p[1],q[1]))
            for u,v in zip(c[::2],c[1::2]): R.append(('zone','GND','B',u,v,a,b))
    return R
def section(R,cx=100.,cy=100.,pitch=8.):
    """copper of one repeating section, relative to the line node"""
    T,B=[],[]
    for ref,n,l,x0,x1,y0,y1 in R:
        if n=='IN':
            if ref=='L1': n='NODE'; x0+=pitch; x1+=pitch       # next section's input pad belongs to this node
            else: continue
        if ref=='TP3' or (n=='GND' and l=='F'): continue
        if n=='GND': n='G'
        (T if l=='F' else B).append((n,round(x0-cx,4),round(x1-cx,4),round(y0-cy,4),round(y1-cy,4)))
    B.sort(key=lambda r:r[0]!='G'); return T,B
def strays(T,B,nbr=False):
    if nbr: T=T+[(n+"'",a+8,b+8,c,d) for n,a,b,c,d in T if n!='NODE']; B=B+[(n+"'",a+8,b+8,c,d) for n,a,b,c,d in B if n!='G']
    n,C,k=solve(T,B,(-19,24 if nbr else 19,-15,27),H,ER,fine=.55 if not nbr else .8); d=pairs(n,C); g=lambda a,b:d.get((a,b),d.get((b,a),0.)); e=lambda a:d[a,'inf']
    r=dict(NODE_G=g('G','NODE')+e('NODE'),DR_G=g('DR','G')+e('DR'),MID_G=g('G','MID')+e('MID'),DR_MID=g('DR','MID'),NODE_DR=g('DR','NODE'))
    if nbr: r.update(DR_DR=g('DR',"DR'"),MID_MID=g('MID',"MID'"))
    return r

# --- branch loop inductance ------------------------------------------------
def loop(exe):
    """Inductance of the branch loop from FastHenry.  Each diode is a flat metal strap."""
    tmp = Path(tempfile.mkdtemp())
    a,S=H,.5
    N={'N1':(0,0,a),'N2':(0,1.9,a),'N3':(0,4.8,a),'N4':(0,6.8,a),'N5':(0,9.,a+S),'N6':(2.28,13.7,a+S),'N7':(2.28,15.2,a),'N8':(2.2,18.9,a),'N9':(2.2,18.9,0),'NP1':(0,17.,-S),'NP2':(2.28,12.3,-S),'NP3':(2.28,10.8,0),'NV':(2.28,5.2,0)}
    E=[('N1','N2',1.5,.035),('N2','N3',1.6,.4),('N3','N4',1.5,.035),('N4','N5',4,.3),('N5','N6',3.5,.5),('N6','N7',.8,.5),('N7','N8',2,.035),('N8','N9',1,1),('N9','NP1',4,.3),('NP1','NP2',3.5,.5),('NP2','NP3',.8,.5),('NP3','NV',2,.035)]
    s=['* branch loop','.units mm','.default sigma=5.8e4 nhinc=1 nwinc=5','G1 x1=-11.4 y1=-8.4 z1=0 x2=11.4 y2=-8.4 z2=0 x3=11.4 y3=5 z3=0','+ thick=0.035 seg1=40 seg2=24','+ NG0 (0,0,0)','+ NGV (2.28,4.9,0)']
    s+=[f'{k} x={v[0]} y={v[1]} z={v[2]}' for k,v in N.items()]+[f'E{i} {p} {q} w={w} h={t}' for i,(p,q,w,t) in enumerate(E)]+['.equiv NV NGV','.external N1 NG0','.freq fmin=3e8 fmax=3e8 ndec=1','.end']
    open(tmp/'sec.inp','w').write('\n'.join(s)+'\n'); subprocess.run([exe,'sec.inp'],cwd=tmp,capture_output=True,timeout=600)
    m=re.findall(r'([-+\d.e]+)\s+([-+\d.e]+)j',open(tmp/'Zc.mat').read()); return float(m[-1][1])/(2*np.pi*3e8)*1e9

# --- the line with strays --------------------------------------------------
@njit(cache=True)
def run(N,L,Rd,Cn,Cd,Cm,Cx,Lb,CJ0,VJ,M,CP,RS,CLp,dt,nt,V,Z0,ZL,fc):
    # per section: i, vn, vd, i1, w1, vm, i2, w2
    y=np.zeros((N,8)); out=np.zeros(nt); vmax=np.zeros((N,2)); dmax=np.zeros((N,2))
    f=np.zeros((4,N,8)); z=np.zeros((N,8)); det=(Cd+Cx)*(Cm+Cx)-Cx*Cx
    ks=(.5,.5,1.)
    for n in range(nt):
        for s in range(4):
            t=n*dt+(0 if s==0 else dt if s==3 else dt/2)
            if s==0: z[:]=y
            else: z[:]=y+dt*ks[s-1]*f[s-1]
            x=(t-5e-9)/10e-9; src=2*V*min(max(x,0.),1.)
            for k in range(N):
                i,vn,vd,i1,w1,vm,i2,w2=z[k]
                up=z[k-1,1] if k else src-Z0*i
                f[s,k,0]=(up-vn-.05*i)/L[k]
                nxt=z[k+1,0] if k<N-1 else vn/ZL
                ir=(vn-vd)/Rd[k]; f[s,k,1]=(i-nxt-ir)/Cn
                a=ir-i1; b=i1-i2
                f[s,k,2]=(a*(Cm+Cx)+b*Cx)/det; f[s,k,5]=(b*(Cd+Cx)+a*Cx)/det
                f[s,k,3]=(vd-vm-w1-RS*i1)/Lb; f[s,k,6]=(vm-w2-RS*i2)/Lb
                for j in range(2):
                    w=w1 if j==0 else w2; c=i1 if j==0 else i2; u=1+w/VJ
                    C=CJ0*fc[k,j]*u**(-M) if u>.5 else CJ0*fc[k,j]*.5**(-M)*(1+M*(1-2*u))
                    g=c/(C+CP*fc[k,j]); 
                    if w<-.9 and g<0: g=0.
                    f[s,k,4 if j==0 else 7]=g
        out[n]=y[N-1,1]
        for k in range(N):
            for j,q in ((0,4),(1,7)):
                vmax[k,j]=max(vmax[k,j],y[k,q]); dmax[k,j]=max(dmax[k,j],abs(f[0,k,q])*1e-9)
        y+=dt/6*(f[0]+2*f[1]+2*f[2]+f[3])
    return out,vmax,dmax
def line(N,L,Rd,e,tol=None,dt=3e-12,ZL=50.,V=300.,wave=False):
    o=np.ones; t=tol or {}
    La=L*o(N)*t.get('L',1); Ra=Rd*o(N)*t.get('R',1); s=t.get('C',1.); p=1e-12
    T=45e-9+N*1.7*np.sqrt(L*14e-12); nt=int(T/dt)
    out,vm,dm=run(N,La,Ra,max(e['NODE_G'],.05)*p*s+1e-15,e['DR_G']*p*s,e['MID_G']*p*s,e['DR_MID']*p*s,(e['L']/2*1e-9+BOND)*t.get('Lb',1),*[D[k] for k in('CJ0','VJ','M','CP','RS')],0.,dt,nt,V,50.,ZL,t.get('fc',o((N,2))))
    tt=np.arange(nt)*dt; top=out[-int(4e-9/dt):].mean()
    if not np.isfinite(out).all() or out.max()<.8*V: q=dict(rise=99,peak=9,dip=0,v=9e9,dv=9e9)
    else:
        X=lambda l:(lambda k:np.interp(l,out[k-1:k+1],tt[k-1:k+1]))(np.argmax(out>=l)); t9=X(.9*top)
        q=dict(rise=(t9-X(.1*top))*1e9,peak=out.max()/top,dip=out[(tt>t9)&(tt<t9+15e-9)].min()/top,v=vm.max(),dv=dm.max(),dv1=dm[:,0].max(),dv2=dm[:,1].max())
    return (q,tt,out) if wave else q

# --- four layout ideas, first-pass geometry (mm) ---------------------------
LINE=[('NODE',-3.6,1.0,-.75,.75),('NODE',-3.6,-2.96,-1.4,1.4),('NODE',.36,1.0,-1.4,1.4)]   # trace between two inductors
def dio(kn,an,y0,sx=1,sy=1,tab=7.):       # tab edge starts at y0, going +y (sy=1) or -y; anode lead at x=+2.28*sx
    f=lambda a,b:tuple(sorted((y0+sy*a,y0+sy*b))); c=3.5
    r=[(kn,-tab/2,tab/2,*f(c-tab/2,c+tab/2))]
    r+=[(kn,*sorted((-2.3*sx-1,-2.3*sx+1)),*f(9.15,12.65)),(an,*sorted((2.28*sx-1,2.28*sx+1)),*f(9.15,12.65))]
    return r
def res(y): return [('NODE',-.875,.875,y,y+1.125),('DR',-.875,.875,y+2.925,y+4.05)]
yR=1.3; yD=yR+4.05+.6
top0=LINE+[('NODE',-.875,.875,.7,yR)]+res(yR)+[('DR',-.875,.875,yR+4.05,yD)]
def stack(tab=7.):
    y2=yD+12.65+.6; t=top0+dio('DR','MID',yD,tab=tab)+[('MID',1.28,3.28,yD+12.65,y2+3.5-tab/2)]+dio('MID','G',y2,tab=tab); return t,y2
def back(tab=7.,gnd_to=5.5):
    t=top0+dio('DR','MID',yD,tab=tab)
    yb=yD+15.65                                # far edge of D2 tab on the bottom face, tab runs back toward the line
    b=dio('MID','G',yb,sx=1,sy=-1,tab=tab); return t,b,yb
W=12.
def layouts():
    t,y2=stack(); yend=y2+12.65; L={}
    L['A  stack, 2-layer, solid ground']=(t,[('G',-W,W,-9,yend+4)],1.6)
    L['B  stack, 4-layer, ground 0.2 mm below']=(t,[('G',-W,W,-9,yend+4)],.2)
    ts,y2s=stack(5.6)
    cut=[('G',-W,W,-9,yend+4),(None,-3.9,3.9,yD-.3,yend-3.8)]
    L['C  stack, ground cut away under diodes']=(ts,cut,1.6)
    tb,b,yb=back(5.6)
    g=[('G',-W,W,-9,yD-.6),('G',1.28,3.28,yD-.7,yb-12.6)]
    L['D  one diode on each side']=(tb,g+b,1.6)
    return L

LOOP = {'A': 11.6, 'B': 4.38, 'C': 16.37, 'D': 9.76}      # nH, FastHenry
TUNED = {'A': (26, 21.5e-9, 8.2), 'B': (30, 27.3e-9, 3.0), 'C': (26, 16.6e-9, 10.0), 'D': (24, 21.5e-9, 9.1)}

def options():
    print('\nlayout ideas: rise time with the original parts, then retuned')
    for name, (top, bot, h) in layouts().items():
        n, C, _ = solve(top, bot, (-W-6, W+6, -14, max(r[4] for r in top+bot)+6), h, ER, fine=.75)
        d = pairs(n, C); g = lambda a, b: d.get((a, b), d.get((b, a), 0.)); e = lambda a: d[a, 'inf']
        s = dict(NODE_G=g('G', 'NODE')+e('NODE'), DR_G=g('DR', 'G')+e('DR'), MID_G=g('G', 'MID')+e('MID'), DR_MID=g('DR', 'MID'), L=LOOP[name[0]])
        a, b = line(22, 24e-9, 15., s), line(*TUNED[name[0]], s)
        print(f"{name:42s} pads {s['DR_G']:5.2f} and {s['MID_G']:5.2f} pF  loop {s['L']:5.2f} nH  {a['rise']:.2f} -> {b['rise']:.2f} ns  ({b['dv']:.0f} V/ns)")

def draw(s):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    MUT, INK = '#666666', '#191919'
    plt.rcParams.update({'font.size': 10, 'text.color': INK, 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': MUT,
                         'xtick.color': MUT, 'ytick.color': MUT, 'axes.spines.top': False, 'axes.spines.right': False})
    col = {'IN': '#84b9f3', 'NODE': '#257de0', 'DR': '#f47230', 'MID': '#00b894', 'GND': '#c2c2c2'}
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 4.9), width_ratios=(1, 1, 1.75), constrained_layout=True)
    cu = copper(ROOT/'kicad'/'nltl_section.kicad_pcb')
    note = {'F': [('L1', 96, 97.6), ('R1', 98.2, 103.4), ('D1 tab', 100, 108.8), ('D1 anode', 106, 116.2)],
            'B': [('Ground', 94, 97), ('D2 tab', 100, 117), ('D2 anode', 106, 110)]}
    for a, f, t in ((ax[0], 'F', 'Front copper'), (ax[1], 'B', 'Back copper, seen through the board')):
        a.add_patch(Rectangle((88, 91), 24, 31.5, fc='#f9f9f9', ec='#c2c2c2'))
        for ref, n, l, x0, x1, y0, y1 in sorted(cu, key=lambda c: c[1] != 'GND'):
            if l == f: a.add_patch(Rectangle((x0, y0), x1-x0, y1-y0, fc=col[n], ec='none'))
        for w, x, y in note[f]: a.text(x, y, w, ha='center', va='center', fontsize=8.5)
        a.set(xlim=(87.5, 112.5), ylim=(123, 90.5), aspect='equal'); a.axis('off'); a.set_title(t, loc='left')
    names = (('IN', 'IN'), ('NODE', 'Line node'), ('DR', 'D1 cathode'), ('MID', 'Between diodes'), ('GND', 'Ground'))
    fig.legend([Rectangle((0, 0), 1, 1, fc=col[k]) for k, _ in names], [v for _, v in names], loc='outside lower left', ncol=5, frameon=False)
    a = ax[2]; none = dict(NODE_G=.3, DR_G=.05, MID_G=.05, DR_MID=0., L=7.0)
    for lab, c, args in (('No layout strays, 22 sections', '#257de0', (22, 24e-9, 15., none)), ('Same parts on this layout', '#f47230', (22, 24e-9, 15., s)),
                         (f'Retuned, {N} sections', '#00b894', (N, L, RD, s))):
        q, t, o = line(*args, wave=True, dt=1e-12 if args[3] is none else 3e-12)
        t0 = t[np.argmax(o > .1*o[-500:].mean())]; a.plot((t-t0)*1e9, o, color=c, lw=2, label=f"{lab}: {q['rise']:.2f} ns")
    a.set(xlim=(-2, 9), ylim=(-10, 350), xlabel='Time from the 10% point (ns)', ylabel='Voltage (V)'); a.set_title('Output edge', loc='left')
    a.grid(axis='y', color='#e7e7e7', lw=.8); a.set_axisbelow(True); a.legend(frameon=False, loc='lower right')
    fig.savefig(ROOT/'results'/'layout.png', dpi=160)

def sample(a):
    seed, s = a; g = np.random.default_rng(seed); u = lambda w, n=None: 1+g.uniform(-w, w, n)
    q = line(N, L, RD, s, tol=dict(L=u(.05, N), R=u(.05, N), C=u(.2), Lb=u(.3), fc=u(.1)*u(.1, (N, 2))), ZL=50*u(.02))
    return q['rise'], q['v'], q['dv']

def main():
    saved = json.load(open(STRAYS))
    s = strays(*section(copper(ROOT/'kicad'/'nltl_section.kicad_pcb')))
    s['L'], s['M'] = saved['L'], saved['M']
    if os.environ.get('FASTHENRY'): s['L'] = loop(os.environ['FASTHENRY'])
    json.dump({k: round(float(v), 3) for k, v in s.items()}, open(STRAYS, 'w'), indent=1)
    print('strays, pF and nH:', {k: round(float(v), 2) for k, v in s.items()})
    s['L'] += 2*s['M']                     # neighbouring sections switch almost together
    q = line(N, L, RD, s)
    print(f"{N} sections, {L*1e9:g} nH, {RD:g} ohm: rise {q['rise']:.2f} ns  peak {q['peak']*296.5:.0f} V  diode {q['v']:.0f} V  {q['dv']:.0f} V/ns")
    q = line(22, 24e-9, 15., s); print(f"earlier parts (22 sections, 24 nH, 15 ohm) on this layout: rise {q['rise']:.2f} ns")
    draw(s)
    if '--options' in sys.argv: options()
    if '--tolerance' in sys.argv:
        with Pool() as p: x = np.array(p.map(sample, [(i, s) for i in range(3000)], chunksize=50)).T
        print(f"3000 cases: rise {np.percentile(x[0], 1):.2f}-{np.percentile(x[0], 99):.2f} ns (1-99%)  worst {x[1].max():.0f} V, {x[2].max():.0f} V/ns  "
              f"in ratings {100*np.mean((x[2] < 200) & (x[1] < 650)):.1f}%")

if __name__ == '__main__':
    main()
