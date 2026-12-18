"""L11d. Post hoc rank-grid exceptions, certificate by integer arithmetic."""
from denominators import LABELS,M,possible,load,grid,feasible
from pathlib import Path
import sys
import pandas as pd
import numpy as np


def run(path,out):
    data=load(path)
    sizes=possible(47)
    report=[]
    for lab,n in zip(LABELS,[47,46,44,44]):
        arr=data[lab].iloc[:,1].to_numpy(float)
        loss,hits=grid(arr,n)
        z=arr*2*np.sqrt(M(n)*(M(n)-loss))
        extra=np.flatnonzero(abs(z-z.round())>=1e-7)
        assert len(extra)==len(arr)-hits
        for eps in [1e-14,1e-12,1e-10]:
            shared=set(sizes)
            z=[]
            for i in extra:
                if abs(arr[i])<1e-6 and eps>1e-14:continue
                ans=feasible(arr[i],sizes,eps)
                assert n in ans
                shared&=set(ans)
                z.append((min(ans),int(i+2)))
                report.append(dict(trait=lab,tolerance=eps,row=int(i+2),n_min=min(ans),n_max=max(ans),
                                   permitted='|'.join(map(str,ans))))
            print(lab,eps,len(z),sorted(shared),'largest minimum and a row',max(z),flush=True)
    pd.DataFrame(report).to_csv(Path(out)/'rare_grid.csv',index=False)


if __name__=='__main__':run(*sys.argv[1:])
