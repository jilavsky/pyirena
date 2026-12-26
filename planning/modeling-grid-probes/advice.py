exec(open('scope.py').read().split("css=dict(")[0])
css=dict(sld_core=slds[0],sld_shell1=slds[1],sld_shell2=slds[2],sld_solvent=slds[3],t_shell1=t1,t_shell2=t2)
settings=[(200,0.01),(200,1e-3),(500,1e-3),(500,1e-4),(1000,1e-4),(1000,1e-5),(2000,1e-6)]
print("case".ljust(34)+"".join(f"{nb}/{t:g}".rjust(12) for nb,t in settings))
for shape,ffp in (('sphere',{}),('css_sphere_by_core',css)):
    for number in (False,True):
        for sigma in (0.25,0.4):
            ref=indep(shape,number,sigma)
            row=[]
            for nb,t in settings:
                d=pyi(shape,ffp,number,sigma,nb,t)/ref-1; row.append(np.max(abs(d)))
            print(f"{shape[:6]} {'num' if number else 'vol'} s={sigma}".ljust(34)+"".join(f"{100*v:11.2f}%" for v in row))
