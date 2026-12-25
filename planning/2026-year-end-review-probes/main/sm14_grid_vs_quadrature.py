import numpy as np
from scipy.integrate import quad
from scipy.special import erf
from real_files import nodes_uniform, nodes_cubic
SL=0.03; q=np.geomspace(1e-4,0.3,300)
def exact(f,qi): return quad(lambda l: f(np.sqrt(qi**2+l**2)),0,SL,points=[min(qi,SL*0.99),min(10*qi,SL*0.999)],limit=500,epsrel=1e-11)[0]/SL
def sm(f,nodes,n):
    l,w=nodes(SL,n); return (f(np.sqrt(q[:,None]**2+l[None,:]**2))*w).sum(1)
models={'Q^-4':lambda x:x**-4.,'Q^-3':lambda x:x**-3.,'Q^-2':lambda x:x**-2.,
 'Guinier Rg=30000+Porod':lambda x:1e9*np.exp(-(x*3e4)**2/3)+1e-4*(erf(x*3e4/6**.5)**3/x)**4,
 'Guinier Rg=50':lambda x:np.exp(-(x*50)**2/3),
 'sphere R=300':lambda x:(3*(np.sin(x*300)-x*300*np.cos(x*300))/(x*300)**3)**2}
for name,f in models.items():
    ex=np.array([exact(f,qi) for qi in q])
    line=f"{name:24}"
    for lab,nd,n in (("uni200",nodes_uniform,200),("cub200",nodes_cubic,200),("cub400",nodes_cubic,400)):
        e=np.abs(sm(f,nd,n)/ex-1)*100
        line+=f" {lab}: max {e.max():8.3f}% at {q[e.argmax()]:.1e}"
    print(line)
