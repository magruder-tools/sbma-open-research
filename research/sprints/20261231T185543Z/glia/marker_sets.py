"""Export actual gene membership used as context for the additional mouse cord studies."""
import sys
from cord_panels import panels
from cells import GROUPS,EXTRA
from nuclei import save

def run(folder,cache,out):
    sets=panels(folder,cache,out)
    sets.update({'marker_'+k:v.split() for k,v in {**GROUPS,**EXTRA}.items()})
    save(out,'cord_reference_genes',[dict(panel=k,gene=g) for k,v in sets.items() for g in v])
if __name__=='__main__':
    run(*sys.argv[1:])
