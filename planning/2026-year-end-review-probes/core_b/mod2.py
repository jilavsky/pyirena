import numpy as np
from pyirena.core import modeling as M
from pyirena.core.form_factors import bin_widths, build_g_matrix
E=M.ModelingEngine()
def derived(pop):
    rg=E.build_radius_grid(pop); vd,nd=E.build_distributions(pop,rg)
    return M.compute_derived(rg,vd,nd,pop), rg, vd, nd
narrow={'dist_type':'gauss','dist_params':{'mean_size':100.0,'width':0.5}}
import pyirena.core.distributions as D
print(D.DIST_PARAM_NAMES)
def mk(**k):
    p=M.SizeDistPopulation(dist_type='gauss', dist_params={n:v for n,v in zip(D.DIST_PARAM_NAMES['gauss'],[100.0,0.5])}, scale=0.01)
    for a,b in k.items(): setattr(p,a,b)
    return p
# core-shell with shell SLD == core SLD: homogeneous sphere of R=120 -> Rg = sqrt(3/5)*120 = 92.95
p=mk(form_factor='cs_sphere_by_core', ff_params={'sld_core':10.,'sld_shell':10.,'sld_solvent':0.,'t_shell':20.})
d,_,_,_=derived(p); print('CS homogeneous: Rg',d['Rg'],'expected',np.sqrt(.6)*120)
# independent: Rg from Guinier of the model itself
q=np.array([1e-4,2e-4]); G=build_g_matrix(q=q,r_grid=np.array([100.]),shape='cs_sphere_by_core',contrast=1,**p.ff_params)[:,0]
print('   Guinier Rg from FF', np.sqrt(-3*np.log(G[1]/G[0])/(q[1]**2-q[0]**2)))
p=mk(form_factor='cs_sphere_by_core', ff_params={'sld_core':20.,'sld_shell':10.,'sld_solvent':0.,'t_shell':20.})
d,_,_,_=derived(p); G=build_g_matrix(q=q,r_grid=np.array([100.]),shape='cs_sphere_by_core',contrast=1,**p.ff_params)[:,0]
print('CS core20/shell10/solv0: derived Rg',d['Rg'],' Guinier Rg from FF', np.sqrt(-3*np.log(G[1]/G[0])/(q[1]**2-q[0]**2)))
# cylinders
p=mk(form_factor='cylinder_ar', ff_params={'aspect_ratio':2.0}); d,_,_,_=derived(p)
r=100.;L=200.; print('cyl_ar Sv',d['specific_surface'],'expected',(2*np.pi*r*2*L+2*np.pi*r*r)/(np.pi*r*r*2*L))
p=mk(form_factor='cylinder_length', ff_params={'length':50.0}); d,_,_,_=derived(p)
H=50.; print('cyl_len Sv',d['specific_surface'],'expected',(2*np.pi*r*H+2*np.pi*r*r)/(np.pi*r*r*H))
# spheroid number dist
p=mk(form_factor='spheroid', ff_params={'aspect_ratio':5.0}); d,rg,vd,nd=derived(p)
dr=bin_widths(rg); print('spheroid AR=5: N total [1/cm3]',np.sum(nd*dr),'expected',0.01/(4/3*np.pi*100.**3*5)*1e24)
# css
ffp={'sld_core':10.,'sld_shell1':1.,'sld_shell2':5.,'sld_solvent':9.46,'t_shell1':50.,'t_shell2':50.}
p=mk(form_factor='css_sphere_by_core', ff_params=ffp); d,rg,vd,nd=derived(p)
print('css: N total',np.sum(nd*dr),'expected',0.01/(4/3*np.pi*200.**3)*1e24, 'derived',d)
# css number-dist weighting: broad lognormal
pb=M.SizeDistPopulation(dist_type='lognormal',dist_params={'min_size':0.,'mean_size':30.,'sdeviation':0.5},scale=0.01,form_factor='css_sphere_by_core',ff_params=ffp,use_number_dist=True)
rg=E.build_radius_grid(pb); dr=bin_widths(rg); vd,nd=E.build_distributions(pb,rg)
pdf=D.pdf('lognormal',rg,pb.dist_params); Vt=4/3*np.pi*(rg+100.)**3
vref=pdf*Vt; vref*=0.01/np.sum(vref*dr)
qq=np.logspace(-3,-0.5,60); G=build_g_matrix(q=qq,r_grid=rg,shape='css_sphere_by_core',contrast=1,**ffp)
Icode=G@(vd*dr); Iref=G@(vref*dr)
print('css number-dist: I code/I ref min,max', (Icode/Iref).min(), (Icode/Iref).max())
