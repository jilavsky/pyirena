import numpy as np, copy
from pyirena.core import waxs_peakfit as W
rng=np.random.default_rng(1)
q=np.linspace(1,3,400); I=5+2*q+50*W.gauss_peak(q,1,2.0,0.05)+rng.normal(0,0.2,400); dI=np.full(400,0.2)
pk=[W.default_peak_params('Gauss',Q0=2.01,A=40,FWHM=0.06)]
for bg in ['Linear','SNIP']:
    for bad in ['none','nan','zero-sigma']:
        I2=I.copy(); d2=dI.copy()
        if bad=='nan': I2[100]=np.nan
        if bad=='zero-sigma': d2[100]=0
        m=W.WAXSPeakFitModel(bg,copy.deepcopy(pk))
        try:
            r=m.fit(q,I2,d2,W.default_bg_params(bg),copy.deepcopy(pk))
            print(bg,bad,r['success'],r.get('message'),'A=',r['peaks'][0]['A']['value'] if 'peaks' in r else None)
        except Exception as e: print(bg,bad,'EXC',type(e).__name__,str(e)[:90])
# no_limits with fewer points than params
m=W.WAXSPeakFitModel('5th Polynomial',copy.deepcopy(pk),no_limits=True)
try:
    r=m.fit(q[:8],I[:8],dI[:8],W.default_bg_params('5th Polynomial'),copy.deepcopy(pk)); print('few pts',r['success'],r['message'])
except Exception as e: print('few pts EXC',type(e).__name__,str(e)[:90])
# weight modes: chi2 meaning
for wm in ['standard','equal','relative']:
    m=W.WAXSPeakFitModel('Linear',copy.deepcopy(pk)); r=m.fit(q,I,dI,W.default_bg_params('Linear'),copy.deepcopy(pk),weight_mode=wm)
    print(wm,'red chi2',r['reduced_chi2'],'A',r['peaks'][0]['A']['value'],'+-',r['peaks_std'][0]['A'], 'sum resid^2/dof', np.nansum(r['residuals']**2)/r['dof'])
