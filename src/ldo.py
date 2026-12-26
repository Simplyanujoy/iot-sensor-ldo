"""PMOS low-dropout regulator: 1.8 V to 1.5 V. Level-1 MOSFET nodal simulator."""
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

KP={'n':300e-6,'p':60e-6}; VT=0.45; LAM=0.1; COX,COV=8.63e-3,3e-10
# name: (type, drain, gate, source, W um, L um)
MOS={'M1':('n','x','fbx','tail',10,0.5),'M2':('n','gate','ref','tail',10,0.5),
     'M3':('p','x','x','vin',10,0.5),'M4':('p','gate','x','vin',10,0.5),
     'M5':('n','tail','bias','0',8,0.5),'M8':('n','bias','bias','0',2,0.5),
     'MP':('p','out','gate','vin',1200,0.2)}
BASE=dict(vin=1.8, iload=10e-3, C=1e-6, esr=0.3, R1=30e3, R2=120e3, iref=10e-6, vref=1.2)
N=['x','gate','tail','bias','out','fb','c']; I={n:i for i,n in enumerate(N)}

def ids(t,wl,d,g,s):
    k=1 if t=='n' else -1; d,g,s=k*d,k*g,k*s; sw=1
    if d<s: d,s,sw=s,d,-1
    vov,vds=g-s-VT,d-s
    if vov<=0: i=0.0
    else: i=KP[t]*wl*((vov*vds-vds*vds/2) if vds<vov else vov*vov/2)*(1+LAM*vds)
    return k*sw*i

def caps(p):
    c=[('c','0',p['C'])]
    for t,d,g,s,w,l in MOS.values():
        c+=[(g,s,(2/3*w*l*1e-12*COX)+COV*w*1e-6),(g,d,COV*w*1e-6)]
    return c

def kcl(v,p,src,cap=None):
    V=lambda n,u=v,s=src: u[I[n]] if n in I else s.get(n,0.0)
    f=np.zeros(len(N))
    def flow(a,b,i):
        if a in I: f[I[a]]+=i
        if b in I: f[I[b]]-=i
    s=dict(src); s.setdefault('fbx',v[I['fb']])
    for t,d,g,sn,w,l in MOS.values():
        flow(d,sn,ids(t,w/l,V(d,v,s),V(g,v,s),V(sn,v,s)))
    for a,b,r in (('out','fb',p['R1']),('fb','0',p['R2']),('out','c',p['esr'])):
        flow(a,b,(V(a,v,s)-V(b,v,s))/r)
    flow('vin','bias',p['iref']); flow('out','0',src['iload'])
    if cap:
        old,os_,h=cap; os_=dict(os_); os_.setdefault('fbx',old[I['fb']])
        for a,b,c in caps(p):
            flow(a,b,c*((V(a,v,s)-V(b,v,s))-(V(a,old,os_)-V(b,old,os_)))/h)
    return f

def sources(p): return dict(vin=p['vin'],ref=p['vref'],iload=p['iload'])

def solve(p,src=None,v0=None,cap=None):
    src=src or sources(p)
    v=np.array([1.2,1.0,0.55,0.66,1.5,1.2,1.5]) if v0 is None else v0.copy()
    for _ in range(500):
        f=kcl(v,p,src,cap)
        J=np.array([(kcl(v+1e-7*e,p,src,cap)-f)/1e-7 for e in np.eye(len(N))]).T
        dv=np.linalg.solve(J,-f); v+=np.clip(dv,-0.05,0.05)
        if abs(dv).max()<1e-9: return v
    raise RuntimeError('no convergence')

def small_signal(p,freqs,inp):
    """inp='fbx': loop gain (loop opened at M1 gate). inp='vin': closed-loop supply gain."""
    v=solve(p); src=sources(p); d=1e-6
    if inp=='fbx': src['fbx']=v[I['fb']]
    f0=kcl(v,p,src)
    G=np.array([(kcl(v+d*e,p,src)-f0)/d for e in np.eye(len(N))]).T
    b=(kcl(v,p,dict(src,**{inp:src[inp]+d}))-f0)/d
    out=[]
    for f in freqs:
        s=2j*np.pi*f; Y=G.astype(complex); r=b.astype(complex)
        for a,c_,c in caps(p):
            for n,m in ((a,c_),(c_,a)):
                if n not in I: continue
                for node,sg in ((n,1),(m,-1)):
                    # open loop: fbx is its own source; closed loop: it is the fb node
                    node='fb' if node=='fbx' and inp!='fbx' else node
                    if node in I: Y[I[n],I[node]]+=sg*s*c
                    elif node==inp: r[I[n]]+=sg*s*c
        x=np.linalg.solve(Y,-r); out.append(-x[I['fb']] if inp=='fbx' else x[I['out']])
    return np.array(out)

def loop(p):
    f=np.logspace(0,8,321); h=small_signal(p,f,'fbx')
    db=20*np.log10(abs(h)); ph=np.degrees(np.unwrap(np.angle(h)))
    k=np.argmax(db<0); lf=np.log10(f)
    fu=np.interp(0,[db[k],db[k-1]],[lf[k],lf[k-1]])
    return f,db,ph,db[0],10**fu,180+np.interp(fu,lf,ph)

def load_step(p,lo=0.1e-3,hi=10e-3,edge=1e-6):
    t=np.concatenate([np.linspace(0,10e-6,101),np.linspace(10e-6,60e-6,1001)[1:],
                      np.linspace(60e-6,110e-6,1001)[1:]])
    il=np.interp(t,[0,10e-6,10e-6+edge,60e-6,60e-6+edge,110e-6],[lo,lo,hi,hi,lo,lo])
    src=dict(sources(p),iload=lo); v=solve(p,src); y=[v[I['out']]]
    for k in range(1,len(t)):
        new=dict(src,iload=il[k]); v=solve(p,new,v,(v,src,t[k]-t[k-1])); src=new; y.append(v[I['out']])
    return t,il,np.array(y)

def metrics(p=BASE):
    at=lambda **k: solve(dict(p,**k))[I['out']]
    v=solve(p)
    pm={il:loop(dict(p,iload=il))[3:] for il in (0.1e-3,1e-3,10e-3)}
    t,il,y=load_step(p)
    iq=p['iref']+abs(ids('n',16,v[I['tail']],v[I['bias']],0))+v[I['fb']]/p['R2']
    psrr=-20*np.log10(abs(small_signal(p,[1e3],'vin')[0]))
    return dict(vout=v[I['out']],load_reg_mV=(at(iload=0.1e-3)-at())*1e3,
        line_reg_mV=(at(vin=1.98)-at(vin=1.7))*1e3,iq_uA=iq*1e6,psrr_1k_dB=psrr,
        dip_mV=(y[0]-y.min())*1e3,overshoot_mV=(y.max()-y[0])*1e3,loop=pm),(t,il,y)

if __name__=='__main__':
    m,(t,il,y)=metrics()
    for k,val in m.items():
        if k!='loop': print(f'{k}: {val:.3f}')
    for i,(a0,fu,pm) in m['loop'].items():
        print(f'load {i*1e3:g} mA: loop gain {a0:.1f} dB, UGF {fu/1e3:.0f} kHz, PM {pm:.1f} deg')
    for e in (0.01,0.1,0.3,0.6,1.0):
        print(f'ESR {e}: PM', [round(float(loop(dict(BASE,esr=e,iload=i))[5]),1) for i in (0.1e-3,1e-3,10e-3)])
    for vin in (1.55,1.6,1.7):
        print(f'Vin {vin}: Vout {solve(dict(BASE,vin=vin))[I["out"]]:.3f}')
    for i in (0.1e-3,10e-3):
        f,db,ph,*_=loop(dict(BASE,iload=i)); plt.subplot(211); plt.semilogx(f,db,label=f'{i*1e3:g} mA'); plt.subplot(212); plt.semilogx(f,ph)
    plt.subplot(211); plt.ylabel('Loop gain (dB)'); plt.legend(); plt.grid(True)
    plt.subplot(212); plt.ylabel('Phase (deg)'); plt.xlabel('Hz'); plt.grid(True); plt.savefig('docs/loop.png',dpi=120); plt.close()
    plt.subplot(211); plt.plot(t*1e6,il*1e3); plt.ylabel('Load (mA)')
    plt.subplot(212); plt.plot(t*1e6,y); plt.ylabel('Vout (V)'); plt.xlabel('us'); plt.savefig('docs/load_step.png',dpi=120)
