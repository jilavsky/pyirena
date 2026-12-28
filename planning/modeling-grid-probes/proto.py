"""Probe for planning/TODO.md "Modeling radius grid" (26-12-2026). Run from this folder."""
import sys, pathlib; _root = pathlib.Path(__file__ if '__file__' in dir() else 'proto.py').resolve().parents[2]
sys.path.insert(0, str(_root / 'validationData')); sys.path.insert(1, str(_root))
import numpy as np, _models as M, _spec as S, generate_validation_data as G

def f_sph(x):
    x=np.asarray(x,float)
    return np.where(x<1e-3, 1-x**2/10+x**4/280, 3*(np.sin(x)-x*np.cos(x))/np.where(x==0,1,x)**3)
def css_intensity(q, r, pN, phi, slds, t1, t2):
    rc=r; rm=r+t1; rt=rm+t2
    d=(slds[0]-slds[1], slds[1]-slds[2], slds[2]-slds[3])
    V=lambda R:4/3*np.pi*R**3
    F=sum(dk*V(R)[None,:]*f_sph(q[:,None]*R[None,:]) for dk,R in zip(d,(rc,rm,rt)))
    return phi*np.trapezoid(F**2*pN[None,:],r,axis=1)/np.trapezoid(pN*V(rt),r)*1e-4

med,sig,phi=60.0,0.25,0.01; t1,t2=15.0,10.0; slds=(10.0,4.0,7.0,1.0); bg=0.01
r=S._fine_r_grid(med,sig); pN=M.lognormal_pdf(r,med,sig); pN/=np.trapezoid(pN,r)
q=S.logq(2e-3,0.5,400)
I_true=css_intensity(q,r,pN,phi,slds,t1,t2)+bg
Vt=4/3*np.pi*(r+t1+t2)**3
n_true=phi/(np.trapezoid(pN*Vt,r)*1e-24)
rmean=np.trapezoid(r*pN,r)
qq=np.array([1e-5,2e-5]); Iq=css_intensity(qq,r,pN,phi,slds,t1,t2)
Rg=np.sqrt(-3*np.diff(np.log(Iq))[0]/np.diff(qq**2)[0])
print(f"I range {I_true.min():.3g}..{I_true.max():.3g}; n={n_true:.5g}/cm3 <R>N={rmean:.4f} (analytic {med*np.exp(sig**2/2):.4f}) Rg={Rg:.3f}")
I,dI,info=G.add_noise("modeling_coreshellshell_number",I_true)

from pyirena.core import modeling as MD
def fit(I,dI,patch_old=False):
    orig=MD._pop_geometry
    if patch_old:
        from pyirena.core.form_factors import particle_geometry
        def old(rg,pop):   # pre-fix: CSS treated as a sphere of the core radius
            g=dict(orig(rg,pop)); g['volume']=4/3*np.pi*np.asarray(rg)**3; return g
        MD._pop_geometry=old
    try:
        cfg=MD.ModelingConfig(); cfg.q_min,cfg.q_max=q[0]*.99,q[-1]*1.01; cfg.background=bg*.6; cfg.fit_background=True
        p=MD.SizeDistPopulation(); p.dist_type='lognormal'
        p.dist_params={'min_size':0.0,'mean_size':med*.6,'sdeviation':sig*.6}
        p.dist_params_fit={'min_size':False,'mean_size':True,'sdeviation':True}
        p.dist_params_limits={'min_size':(0,1e6),'mean_size':(1,1e6),'sdeviation':(0.01,3)}
        p.form_factor='css_sphere_by_core'
        p.ff_params=dict(sld_core=slds[0],sld_shell1=slds[1],sld_shell2=slds[2],sld_solvent=slds[3],t_shell1=t1,t_shell2=t2)
        p.contrast=1.0; p.fit_contrast=False; p.scale=phi*.6; p.fit_scale=True; p.use_number_dist=True; p.n_bins=200
        cfg.populations=[p]
        res=MD.ModelingEngine().fit(cfg,q,I,dI)
        c=res.config.populations[0]; d=res.derived[0]
        n=np.sum(res.number_dists[0]*MD.bin_widths(res.radius_grids[0]))
        out=dict(median=c.dist_params['mean_size']/med-1, sdev=c.dist_params['sdeviation']/sig-1, scale=c.scale/phi-1,
                 bg=res.config.background/bg-1, n=n/n_true-1, rN=d['num_mean_r']/rmean-1, Rg=d['Rg']/Rg-1)
        return out, res.reduced_chi_squared
    finally:
        MD._pop_geometry=orig
for old in (False,True):
    o,c=fit(I,dI,old); print("OLD geometry" if old else "today       ", "  ".join(f"{k}={100*v:+.2f}%" for k,v in o.items()), f"chi2r={c:.3f}")
orig=G.seed_for
for s in "abcde":
    G.seed_for=lambda n,_s=s: orig(_s); I2,dI2,_=G.add_noise("x",I_true); o,c=fit(I2,dI2)
    print("seed",s,"  ".join(f"{k}={100*v:+.2f}%" for k,v in o.items()), f"chi2r={c:.3f}")
