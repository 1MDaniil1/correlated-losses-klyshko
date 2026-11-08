import os, sys, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from accept import *
S=Setup(L=5000., z=2e6, w=2000.)
xs=np.round(np.arange(0.25,2.001,0.125),4); out={}
for a in [1500.,2000.,3000.]:
    r0=gfac(S,a,models=('M0',),N=600_000,seed=7)
    row=[]
    for x in xs:
        Rd=a+x*S.w; f=S.z*50./Rd
        r1=gfac(S,a,models=('M0',),N=600_000,seed=7,accept=make_accept(S.z,f=f,pupil=False))
        row.append(r1['M0'][2]/r0['M0'][2]-1)
    out[str(a)]=row; print(a/1e3,' '.join('%.3g'%(100*v) for v in row),flush=True)
json.dump({'x':xs.tolist(),**out},open('pad_scan.json','w'))
