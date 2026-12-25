import numpy as np
from scipy.integrate import quad
SL=0.03
def trap(f,q,l):
    return np.trapezoid(f(np.sqrt(q*q+l*l)),l)/SL
for name,f in (('P4',lambda x:x**-4.),('G3e4',lambda x:np.exp(-x*x*3e4**2/3))):
  for q in (2e-5,1e-4,1e-3,1e-2):
    ex=quad(lambda l:f(np.sqrt(q*q+l*l)),0,SL,points=[q,3*q,10*q,1e-4,3e-4,1e-3],limit=500)[0]/SL
    u=trap(f,q,np.linspace(0,SL,200))
    c=trap(f,q,SL*np.linspace(0,1,200)**3)
    print(name,q,'uniform %.4f cubic %.5f'%(u/ex-1,c/ex-1))
