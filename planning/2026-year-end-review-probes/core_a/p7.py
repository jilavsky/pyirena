import numpy as np, warnings
warnings.simplefilter('ignore')
from pyirena.core.unified import UnifiedFitModel, compute_invariant_sv
q=np.geomspace(1e-4,0.5,120)
def chk(tag,setup,smear=False):
    u=UnifiedFitModel(2); a,b=u.levels
    a.Rg=30;a.G=50;a.B=3e-4;a.P=3.6
    b.Rg=800;b.G=5e5;b.B=1e-6;b.P=2.5;b.RgCO=30
    for l in (a,b): l.fit_P=True
    setup(u)
    if smear: u.use_slit_smearing=True; u.slit_length=0.02
    u.q_data=q; u.I_data=np.ones_like(q); u.error_data=1.0/np.maximum(q**-3,1e-3)**0+0*q+1; u.error_data=u.calculate_intensity(q)
    p=u._pack_parameters(); J=u._jacobian(p.copy())
    Jn=np.zeros_like(J)
    for i in range(len(p)):
        h=1e-6*abs(p[i]) or 1e-9
        pp=p.copy();pp[i]+=h; pm=p.copy();pm[i]-=h
        Jn[:,i]=(u._residuals(pp)-u._residuals(pm))/(2*h)
    u._unpack_parameters(p)
    rel=np.linalg.norm(J-Jn,axis=0)/np.linalg.norm(Jn,axis=0); rel=rel[None,:]
    print(tag,'npar',len(p),'max rel err per column',np.round(rel.max(axis=0),5))
chk('plain',lambda u:None)
chk('linkB',lambda u:setattr(u.levels[0],'link_B',True))
chk('massfr',lambda u:setattr(u.levels[1],'mass_fractal',True))
chk('linkRgCO',lambda u:setattr(u.levels[1],'link_RGCO',True))
def corr(u):
    l=u.levels[0]; l.correlations=True; l.PACK=2.5; l.ETA=80; l.fit_ETA=l.fit_PACK=True
chk('corr',corr)
chk('corr+smear',corr,True)
def rgco(u): u.levels[1].fit_RgCO=True
chk('fitRgCO',rgco)
# invariant hand check: sphere R=100, contrast 1e20 (delta rho^2 = 1e20 cm^-4), phi small
# Guinier/Porod sphere: G = phi*V*drho2 (cm^-1): V[A^3]*1e-24*1e20 ; Rg=sqrt(3/5)R; B=2 pi drho2 S/V [cm^-1 A^-4]: 2*pi*1e20*1e-32? 
R=100.;phi=0.01;V=4/3*np.pi*R**3
G=phi*V*1e-4; Rg=np.sqrt(.6)*R
SV=phi*3/R                 # A^-1
B=2*np.pi*1e-4*SV          # drho2=1e20 cm^-4 = 1e-12 A^-4 ; B[cm^-1 A^-4]=2pi*drho2[cm^-4]*S/V[cm^-1]*1e-32 -> 2pi*1e20*(SV*1e8)*1e-32
inv,sv=compute_invariant_sv(G,Rg,B,4.0)
print('invariant cm^-4',inv,'expected 2pi^2 phi(1-phi) drho2 =',2*np.pi**2*phi*(1-phi)*1e20,' dilute',2*np.pi**2*phi*1e20)
print('Sv m2/cm3',sv,'true S/V m2/cm3',SV*1e8*1e-4, ' ratio',sv/(SV*1e4))
