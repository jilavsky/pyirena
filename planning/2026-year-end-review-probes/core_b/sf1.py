import numpy as np
from scipy.special import erf
from pyirena.core import simple_fits as S, modeling as M
q=np.geomspace(1e-3,0.5,200)
# --- Hybrid Hermans vs Igor formula (IR3S_HybridHermans, cutoff==1)
def igor_hh(q,B,amoth,amosig,cryth,crysig,G2,Rg2,G3,Rg3,B3,P3):
    qs2=q/erf(1.06*q*Rg2/np.sqrt(6))**3
    qs3=q/erf((1.06 if P3<=3 else 1.0)*q*Rg3/np.sqrt(6))**3
    s=qs2/(2*np.pi)
    H1=np.exp(2j*np.pi*amoth*s-2*np.pi**2*amosig**2*s**2); H2=np.exp(2j*np.pi*cryth*s-2*np.pi**2*crysig**2*s**2)
    I=(B/(2*np.pi)**4/s**4)*np.real((1-H1)*(1-H2)/(1-H1*H2))
    return I+G2*np.exp(-Rg2**2*q**2/3)+G3*np.exp(-Rg3**2*q**2/3)+B3*np.exp(-Rg2**2*q**2/3)*qs3**(-P3)
p=[v for _,v,_,_ in S.MODEL_REGISTRY['Hybrid Hermans']['params']]
a=S._hybrid_hermans(q,*p); b=igor_hh(q,*p)
print('HybridHermans defaults: pyirena/Igor ratio min %.3g max %.3g'%((a/b).min(),(a/b).max()))
for qq in (0.002,0.01,0.03,0.1): 
    i=np.argmin(abs(q-qq)); print('   q=%.3g py=%.4g igor=%.4g'%(q[i],a[i],b[i]))
# --- sigma = 0 point
rng=np.random.default_rng(0); qg=np.linspace(0.005,0.02,40); Ig=100*np.exp(-qg**2*60**2/3); e=0.02*Ig; Im=Ig+rng.normal(0,e)
m=S.SimpleFitModel(); r=m.fit(qg,Im,e); print('Guinier ok: Rg %.3f +- %.3f chi2r %.3g'%(r['params']['Rg'],r['params_std']['Rg'],r['reduced_chi2']))
e2=e.copy(); e2[30]=0.0; Im2=Im.copy(); Im2[30]*=1.10
m=S.SimpleFitModel(); r=m.fit(qg,Im2,e2); print('Guinier one sigma=0 pt: Rg %.3f +- %.3g chi2r %.3g success %s'%(r['params']['Rg'],r['params_std']['Rg'],r['reduced_chi2'],r['success']))
# --- Teubner-Strey degeneracy
qt=np.geomspace(0.005,0.3,150); It=S._teubner_strey(qt,1.0,0.1,-30.,5000.); et=0.02*It; Itn=It+rng.normal(0,et)
m=S.SimpleFitModel(); m.set_model('Teubner-Strey'); m.params.update(Prefactor=2.0,A=0.2,C1=-50.,C2=9000.)
r=m.fit(qt,Itn,et); print('TS fit params',{k:'%.4g'%v for k,v in r['params'].items()}); print('   std',{k:'%.3g'%v for k,v in r['params_std'].items()},'derived',r['derived'])
# --- invariant on dilute spheres
R=50.;phi=0.02;contrast=100.
qi=np.geomspace(1e-4,3.0,3000); x=qi*R; P=(3*(np.sin(x)-x*np.cos(x))/x**3)**2
Ii=phi*(1-phi)*contrast*(4/3*np.pi*R**3)*P*1e-4
for tail in (False,True):
    res=S.calculate_invariant(qi,Ii,contrast=contrast,porod_tail=tail); print('invariant tail',tail,'phi=%.5f (true 0.02) qmax_used %.3g warn=%r'%(res['volume_fraction'],res['q_max_used'],res['warning'][:60]))
qi2=qi[qi<0.3]; Ii2=Ii[qi<0.3]
for tail in (False,True):
    res=S.calculate_invariant(qi2,Ii2,contrast=contrast,porod_tail=tail); print('invariant qmax=0.3 tail',tail,'phi=%.5f qmax_used %.3g Kp %.4g (true Kp %.4g)'%(res['volume_fraction'],res['q_max_used'],res['porod_kp'],2*np.pi*contrast*1e-4*phi*(1-phi)*3/R))
# --- UF invariant for P<3
for Pv in (4.0,2.5,2.0):
    pop=M.UnifiedLevelPopulation(G=100,Rg=100,B=1e-4,P=Pv); print('UF level P=%.1f invariant ->'%Pv, M._uf_invariant(pop))
# --- surface fractal porod transition grid dependence
sf=M.SurfaceFractalPopulation(use_porod_transition=True,Qc=0.3,QcWidth=0.1)
qa=np.geomspace(1e-3,0.2,100); qb=np.geomspace(1e-3,1.0,100)
print('surf fractal @q=0.15 (Qc=0.3): grid to 0.2 ->',np.interp(0.15,qa,M._surface_fractal_intensity(qa,sf)),' grid to 1.0 ->',np.interp(0.15,qb,M._surface_fractal_intensity(qb,sf)))
sf.Qc=0.1
qa=np.geomspace(1e-3,0.2,12); qb=np.geomspace(1e-3,0.2,400)
print('surf fractal @q=0.19 (Qc=0.1): coarse grid ->',np.interp(0.19,qa,M._surface_fractal_intensity(qa,sf)),' fine ->',np.interp(0.19,qb,M._surface_fractal_intensity(qb,sf)))
