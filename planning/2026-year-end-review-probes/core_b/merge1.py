import numpy as np
from pyirena.core.data_merge import DataMerge, MergeConfig
from pyirena.core import waxs_peakfit as W
rng=np.random.default_rng(0)
f=lambda q: 1e-3*q**-3+0.5*np.exp(-(q-0.3)**2/2e-4)+0.02
q1=np.geomspace(1e-3,0.4,300); q2=np.linspace(0.15,3,400)
I1=f(q1); I2=f(q2)
for true_scale in [1.0, 37.0, 1e-5, 1e5]:
    I2raw=I2/true_scale
    cfg=MergeConfig(q_overlap_min=0.2,q_overlap_max=0.38,fit_background=False)
    r=DataMerge().optimize(q1,I1,0.02*I1,q2,I2raw,0.02*I2raw,cfg)
    print('true scale',true_scale,'-> fitted',r.scale,'success',r.success,'chi2',r.chi_squared)
# scale DS1 path
cfg=MergeConfig(q_overlap_min=0.2,q_overlap_max=0.38,fit_background=False,scale_dataset=1)
r=DataMerge().optimize(q1,I1/5e4,0.02*I1/5e4,q2,I2,0.02*I2,cfg); print('scale DS1 true 5e4 ->',r.scale,r.success)
# background+scale
I1b=I1+0.07
cfg=MergeConfig(q_overlap_min=0.2,q_overlap_max=0.38)
r=DataMerge().optimize(q1,I1b,0.02*I1b,q2,I2/3,0.02*I2/3,cfg); print('bg 0.07 scale 3 ->',r.background,r.scale)
# qshift
cfg=MergeConfig(q_overlap_min=0.2,q_overlap_max=0.38,fit_qshift=True,qshift_dataset=2)
r=DataMerge().optimize(q1,I1b,0.02*I1b,q2-0.004,I2/3,0.02*I2/3,cfg); print('qshift 0.004 ->',r.q_shift,r.background,r.scale)
# ---- lognormal peak
q=np.linspace(0.05,0.15,2001)
print('LN on full grid: max',W.lognormal_peak(q,1.0,0.1,0.01).max())
qt=np.linspace(0.2,0.3,5)
print('LN tail-only grid (Q0=0.1,FWHM=0.01,A=1):',W.lognormal_peak(qt,1.0,0.1,0.01))
print('Gauss same grid:',W.gauss_peak(qt,1.0,0.1,0.01))
print('LN single point q=0.2:',W.lognormal_peak(np.array([0.2]),1.0,0.1,0.01))
qc=np.linspace(0.05,0.15,21)  # coarse grid missing the mode
qc2=qc+0.0025
print('LN coarse grid peak value at Q0 (interp):', np.interp(0.1,qc2,W.lognormal_peak(qc2,1.0,0.1,0.004)), 'max',W.lognormal_peak(qc2,1.0,0.1,0.004).max())
