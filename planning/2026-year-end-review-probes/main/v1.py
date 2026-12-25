import numpy as np, inspect
from scipy.integrate import quad
from pyirena.core import smearing
print(inspect.signature(smearing.smear_curve))
q=np.geomspace(1e-4,0.3,500); SL=0.03
for P in (4,3):
    f=lambda x: x**-P
    try:
        sm=smearing.smear_curve(q,f(q),SL)
    except Exception as e:
        print('smear_curve err',e); sm=None
    S=smearing.SlitSmearer(q,SL)
    sm2=S.smear(f(S.q_ext))
    for i in (0,5,10,20,60):
        ex=quad(lambda l: f(np.hypot(q[i],l)),0,SL,points=[q[i],5*q[i]],limit=400)[0]/SL
        print(P,f"{q[i]:.3e}", "matrix err %.2f%%"%(100*(sm2[i]/ex-1)), ("curve err %.2f%%"%(100*(sm[i]/ex-1)) if sm is not None else ''))
# lognormal peak
from pyirena.core import waxs_peakfit as w
fn=[n for n in dir(w) if 'lognormal' in n.lower()]; print(fn)
