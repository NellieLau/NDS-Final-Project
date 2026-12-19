# Noisy-gain simulation behind Appendix A5 (skewness criterion with estimated gains). `alpha` here is the noise-gain exponent, written gamma in the paper.
# Run: python noisy_criterion.py  -> writes noisy_criterion_rows.json
import numpy as np
rng=np.random.default_rng(2026)
n=20; T=40000
def lfi(X,Y):
    D=X.mean(0)-Y.mean(0); S=(np.cov(X.T)+np.cov(Y.T))/2; return D@np.linalg.solve(S,D)
def draw_z(kind,size):
    if kind=='symmetric': z=np.clip(rng.standard_normal(size),-2.5,2.5)
    elif kind=='right-skewed': z=rng.gamma(2.0,1.0,size)                       # skewness ~1.4
    else: z=np.where(rng.random(size)<0.02, rng.uniform(8,15,size), rng.normal(0,0.5,size))  # rare surges
    return (z-z.mean())/z.std()
rows=[]
for kind in ['symmetric','right-skewed','surges']:
  for rho2 in [1.0,0.9,0.81,0.6]:
    for alpha in [1.0,1.22,1.4,1.6,1.8]:
      for rep in range(10):
        muA=rng.uniform(2,10,n); muB=muA+rng.normal(0,0.8,n); v=rng.uniform(1,4,n)
        k=rng.uniform(0.05,0.3,n)
        tau=np.sqrt((1-rho2)/rho2)
        khat=k+rng.normal(0,0.03,n)
        res={}
        for s,mu in [('A',muA),('B',muB)]:
            z=draw_z(kind,T); d=np.maximum(1+np.outer(z,k),0.02)
            zh=z+tau*rng.standard_normal(T); dh=np.maximum(1+np.outer(zh,khat),0.05)
            r=mu*d+rng.standard_normal((T,n))*np.sqrt(v*d**alpha)
            res[s]=dict(sub=r-mu*(dh-1),div=r/dh,d=d,dh=dh)
        Isub=lfi(res['A']['sub'],res['B']['sub']); Idiv=lfi(res['A']['div'],res['B']['div'])
        D=muA-muB; w=D**2/v
        dall=np.vstack([res['A']['d'],res['B']['d']]); dhall=np.vstack([res['A']['dh'],res['B']['dh']])
        m=lambda X,p: np.mean(X**p,0)
        oracle = np.sum(w/m(dall,alpha)) - np.sum(w/m(dall,alpha-2))          # >0: sub wins (true gains)
        plug   = np.sum(w/m(dhall,alpha)) - np.sum(w/m(dhall,alpha-2))        # same, from estimated gains
        x=dhall-1; s2=np.mean(x**2,0); k3=np.mean(x**3,0); s2t=np.mean(x**2/dhall,0); k3t=-np.mean(x**3/dhall**2,0)
        S=(2*alpha-3)*s2+(alpha-2)**2*k3; L=(2*alpha-3)*s2t-(alpha-1)**2*k3t
        cert = 'sub' if np.all(S<0) else ('div' if np.all(L>0) else 'none')
        rows.append(dict(kind=kind,rho2=rho2,alpha=alpha,actual='sub' if Isub>Idiv else 'div',
                         margin=abs(Isub-Idiv)/max(Isub,Idiv),oracle='sub' if oracle>0 else 'div',
                         plug='sub' if plug>0 else 'div',cert=cert))
import json; json.dump(rows,open('noisy_criterion_rows.json','w'))
def summ(R,label):
    dec=[r for r in R if r['margin']>0.01]
    pa=np.mean([r['plug']==r['actual'] for r in dec]) if dec else np.nan
    oa=np.mean([r['oracle']==r['actual'] for r in dec]) if dec else np.nan
    c=[r for r in R if r['cert']!='none']; ca=np.mean([r['cert']==r['actual'] for r in c]) if c else np.nan
    print(f"{label:34s} decisive {len(dec):3d}/{len(R)} | plug-in correct {pa:.2f} | oracle-rule correct {oa:.2f} | certified {len(c):3d}, correct {ca:.2f}")
for kind in ['symmetric','right-skewed','surges']:
    for rho2 in [1.0,0.9,0.81,0.6]:
        summ([r for r in rows if r['kind']==kind and r['rho2']==rho2],f'{kind}, reliability {rho2}')
print('--- by alpha (all gain shapes, reliability 0.81)')
for a in [1.0,1.22,1.4,1.6,1.8]:
    R=[r for r in rows if r['alpha']==a and r['rho2']==0.81]
    print(f"alpha {a}: actual winner sub in {sum(r['actual']=='sub' for r in R)}/{len(R)}; ", end='')
    summ(R,'')
