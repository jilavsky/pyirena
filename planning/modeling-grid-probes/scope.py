exec(open('proto.py').read().split("I,dI,info=")[0])
from pyirena.core import modeling as MD
import pyirena.core.distributions as D
from pyirena.core.form_factors import bin_widths
def pyi(shape, ffp, number, sigma, nb=200, tail=0.01):
    p=MD.SizeDistPopulation(); p.dist_type='lognormal'; p.dist_params={'min_size':0.0,'mean_size':med,'sdeviation':sigma}
    p.form_factor=shape; p.ff_params=ffp; p.contrast=100.0; p.scale=phi; p.use_number_dist=number
    rg=D.generate_radius_grid('lognormal',p.dist_params,n_bins=nb,tail_precision=tail)
    eng=MD.ModelingEngine(); vd,nd=eng.build_distributions(p,rg); return eng.build_g_matrix(p,q,rg,use_cache=False)@(vd*bin_widths(rg))
def indep(shape, number, sigma):
    r=S._fine_r_grid(med,sigma,n=20000,n_sigma=9); pdf=M.lognormal_pdf(r,med,sigma)
    if shape=='sphere':
        V=4/3*np.pi*r**3; F2V=lambda: 100.0*V[None,:]**2*f_sph(q[:,None]*r[None,:])**2   # contrast*V^2 f^2
        w = pdf if number else pdf/V                      # number weights
        return phi*np.trapezoid(F2V()*w[None,:],r,axis=1)/np.trapezoid(w*V,r)*1e-4
    rc=r; rm=r+t1; rt=rm+t2; d=(slds[0]-slds[1],slds[1]-slds[2],slds[2]-slds[3]); Vf=lambda R:4/3*np.pi*R**3
    F=sum(dk*Vf(R)[None,:]*f_sph(q[:,None]*R[None,:]) for dk,R in zip(d,(rc,rm,rt)))
    w = pdf if number else pdf/Vf(rt)
    return phi*np.trapezoid(F**2*w[None,:],r,axis=1)/np.trapezoid(w*Vf(rt),r)*1e-4
css=dict(sld_core=slds[0],sld_shell1=slds[1],sld_shell2=slds[2],sld_solvent=slds[3],t_shell1=t1,t_shell2=t2)
for shape,ffp in (('sphere',{}),('css_sphere_by_core',css)):
    for number in (False,True):
        for sigma in (0.15,0.25,0.4):
            d=pyi(shape,ffp,number,sigma)/indep(shape,number,sigma)-1
            print(f"{shape:20s} {'number' if number else 'volume'} sigma={sigma}: low-Q {100*d[0]:+6.2f}%  max |dev| {100*np.max(abs(d)):6.2f}%")
