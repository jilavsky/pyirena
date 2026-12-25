import numpy as np, warnings
warnings.simplefilter('ignore')
from pyirena.core.unified import UnifiedFitModel, panel_auto_limits
from pyirena.core.fit_runner import run_unified
q=np.geomspace(1e-3,0.3,150)
for Ptrue,Pstart in ((0.9,1.3),(5.4,4.6)):
    t=UnifiedFitModel(1); l=t.levels[0]; l.Rg=300; l.G=1e3; l.P=Ptrue; l.B=1e3*np.exp(-Ptrue/2)*(1.5*Ptrue)**(Ptrue/2)/300**Ptrue; t.background=1e-3
    I=t.calculate_intensity(q); err=0.02*I
    u=UnifiedFitModel(1); l=u.levels[0]; l.Rg=300; l.G=1e3; l.P=Pstart; l.fit_P=True; l.B=t.levels[0].B*40; u.background=1e-3
    for n in ('Rg','G','B'): setattr(l,n+'_limits',panel_auto_limits(n,getattr(l,n)))
    print('true P',Ptrue,'start limits P',l.P_limits,'B',l.B_limits)
    try:
        r=run_unified(u,q,I,err); print('  ok P=%.3f B/Btrue=%.3f chi2r=%.3g'%(l.P,l.B/t.levels[0].B,r.result['reduced_chi_squared']), 'P limits now',l.P_limits)
    except Exception as e:
        print('  RAISES',type(e).__name__,e,'| P=%.3f P_limits=%s'%(l.P,l.P_limits))
