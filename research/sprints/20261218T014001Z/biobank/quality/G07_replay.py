"""Offline synthetic likelihood checks. No BAM, VCF or sequence inputs."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse, hashlib, itertools, os, subprocess, sys

HERE=Path(__file__).resolve().parent
TAG='e368b9f4dbf7ab7585036a5ff2e68480d0623c80'
EXPECTED='e0c920f034a62bbf112c1aa6cb0b2f5d1f73ad9c8b14e7216c685b9013502ec3'
OBJECTS='likelihood_maximizer mathops read_class enclosing_class flanking_class spanning_class locus options frr_class'.split()


def verify(base):
    names=['src/'+n+'.cpp' for n in OBJECTS]+['GangSTRConfig.h.in']
    names.extend('src/'+p.name for p in (base/'src').glob('*.h'))
    h=hashlib.sha256()
    for name in sorted(names):
        h.update(name.encode()+b'\n'+(base/name).read_bytes())
    if h.hexdigest()!=EXPECTED:
        raise ValueError('Source verification failed. Expected GangSTR v2.5 '+TAG)


def probes(root,work,dep):
    compiler=os.environ.get('CXX','g++')
    inc=['-I'+str(root),'-I'+str(work)]
    libs=['-lnlopt','-lgsl','-lgslcblas','-lm']
    if dep:
        inc.append('-I'+str(dep/'include'))
        lib=dep/'lib/x86_64-linux-gnu'
        libs=['-L'+str(lib),'-Wl,-rpath,'+str(lib)]+libs
    conf=(root/'GangSTRConfig.h.in').read_text()
    for k,v in [('NAME','GangSTR'),('VERSION','2.5.0'),('VERSION_MAJOR','2'),
                ('VERSION_MINOR','5'),('VERSION_PATCH','0')]:
        conf=conf.replace('@PROJECT_'+k+'@',v)
    (work/'GangSTRConfig.h').write_text(conf)
    # One local operator sensitivity. The upstream checkout is left unchanged.
    lines=(root/'src/frr_class.cpp').read_text().splitlines(keepends=True)
    if lines[62].count('^ 2')!=1: raise ValueError('Unexpected coefficient')
    lines[62]=lines[62].replace('^ 2','* dist_sdev')
    (work/'square.cpp').write_text(''.join(lines))

    def run(*cmd):
        subprocess.run([compiler,*cmd],cwd=work,check=True,env={**os.environ,'TMPDIR':str(work)})

    def obj(name,src,flags=()):
        output=name+'.o'
        run('-std=c++11','-O2',*inc,*flags,'-c',str(src),'-o',output)
        return output

    originals={n:obj(n,root/'src'/(n+'.cpp')) for n in OBJECTS}
    common=[o for n,o in originals.items() if n not in ('frr_class','mathops')]
    variants={'native':originals['frr_class'],'square':obj('square',work/'square.cpp')}
    for exact in (False,True):
        suffix='_exact' if exact else ''
        driver=obj('probe'+suffix,HERE/'G07_probe.cpp',['-DEXACT_SUM'] if exact else [])
        maths=[] if exact else [originals['mathops']]
        for variant,fr in variants.items():
            label=variant+suffix
            run(driver,*common,fr,*maths,*libs,'-o',label)
            yield label,work/label


def perturb(text, fixed=False):
    # For each of the 14 nonempty cells of the designed mixed example, add or subtract 1.
    base=next(l for l in text.splitlines() if l.startswith('mixed\t')).split('\t')
    data=base[-1].split()
    rows=[]
    for i,step in itertools.product(range(2,len(data),3),(-1,1)):
        c=data[:]
        if fixed and c[i-2]!="F": continue
        if fixed: base[-3]="78"
        c[i]=str(int(c[i])+step)
        rows.append('\t'.join([f'{c[i-2]}{c[i-1]}{step:+d}',*base[1:-2],'0',' '.join(c)]))
    return '\n'.join(rows)+'\n'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path,help='Offline GangSTR source directory at v2.5')
    p.add_argument('out',type=Path,help='New output directory')
    p.add_argument('--deps',type=Path,help='Optional local Linux amd64 prefix with include/ and lib/x86_64-linux-gnu/')
    args=p.parse_args()
    root,out=args.source.resolve(),args.out.resolve()
    verify(root)
    out.mkdir(parents=True,exist_ok=False)
    cases={tag:(HERE/(tag+'_cases.tsv')).read_text() for tag in ['G07','G08']}
    cases['perturb']=perturb(cases['G08'])
    cases['fixed']=perturb(cases['G08'],fixed=True)
    for block in ('perturb','fixed'):
        (out/(block+'_cases.tsv')).write_text(cases[block])
    with TemporaryDirectory(dir=out) as tmp:
        dep=args.deps.resolve() if args.deps else None
        for label,exe in probes(root,Path(tmp),dep):
            print('Testing',label,flush=True)
            for block,rows in cases.items():
                fn=out/(block+'_'+label)
                with fn.with_suffix('.tsv').open('w') as output:
                    subprocess.run([str(exe),str(fn)+'_profile.tsv'],input=rows,text=True,
                                   stdout=output,check=True,cwd=tmp)
    subprocess.run([sys.executable,str(HERE/'G07_verify.py'),str(out)],check=True)


if __name__=='__main__':
    main()
