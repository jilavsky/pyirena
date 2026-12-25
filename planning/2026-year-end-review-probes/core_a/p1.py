import numpy as np
from scipy.integrate import quad
from pyirena.core.smearing import SlitSmearer, smear_curve
for qmin,SL in [(1e-4,0.03),(1e-4,0.015),(3e-4,0.03),(1e-3,0.03),(2e-5,0.03)]:
    q=np.geomspace(qmin,0.3,200)
    for P in (4.0,3.0,2.0):
        f=lambda x: x**-P
        sm=SlitSmearer(q,SL).smear_model(f)
        ex=np.array([quad(lambda l: (qq*qq+l*l)**(-P/2),0,SL,points=[qq,3*qq,10*qq] if 10*qq<SL else None,limit=200)[0]/SL for qq in q[:60:6]])
        print(qmin,SL,P,np.round(sm[:60:6]/ex-1,4))
    # guinier
    for Rg in (3000,10000,30000):
        f=lambda x: np.exp(-x*x*Rg*Rg/3)
        sm=SlitSmearer(q,SL).smear_model(f)
        ex=np.array([quad(lambda l: f(np.sqrt(qq*qq+l*l)),0,min(SL,20/Rg),limit=200)[0]/SL for qq in q[:30:6]])
        print('G',qmin,SL,Rg,np.round(sm[:30:6]/ex-1,4))
