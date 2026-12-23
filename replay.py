"""Offline reproducibility checks. Writes only to disposable directories."""
import argparse,hashlib,json,os,shutil,subprocess,sys,tempfile
from pathlib import Path

BASE=Path(__file__).resolve().parent
CHECKS=BASE/'checks'


def hashfile(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def manifest():
    locked={}
    for line in (BASE/'SHA256SUMS').read_text().splitlines():
        digest,rel=line.split('  ',1)
        path=BASE/rel
        assert not path.is_symlink() and BASE in path.resolve().parents
        assert rel not in locked and hashfile(path)==digest,rel
        locked[rel]=digest
    actual={str(p.relative_to(BASE)) for p in BASE.rglob('*')
            if p.is_file() and p.name not in ['SHA256SUMS','.DS_Store']
            and '__pycache__' not in p.parts and '.git' not in p.relative_to(BASE).parts}
    assert set(locked)==actual,sorted(set(locked)^actual)
    print('Verified file hashes',len(locked),flush=True)


def go():
    args=argparse.ArgumentParser()
    args.add_argument('--sdk',type=Path,help='Folder containing bin/lean and bin/leanchecker')
    args.add_argument('--source',type=Path,help='Zhang–Gems source workbook outside this release')
    args.add_argument('--keep-figures',type=Path,help='New folder in which to save optional plots')
    args.add_argument('--figures',type=Path,help='Path to Python with matplotlib and numpy')
    args.add_argument('--html',action='store_true',help='Also test the standalone numeric model in Node')
    args.add_argument('--lp',type=Path,help='Optional Python with scipy and numpy for new LP solves')
    args.add_argument('--reader',type=Path,help='Optional Python with openpyxl for new LP solves')
    a=args.parse_args()
    if bool(a.lp) != bool(a.reader):
        args.error('Specify --lp and --reader together')
    if a.lp and not a.source:
        args.error('The independent LP calculation needs --source')
    if a.keep_figures and (not a.figures or a.keep_figures.exists() or BASE in a.keep_figures.resolve().parents):
        args.error('Use --figures and choose a new directory outside this checkout')
    manifest()
    with tempfile.TemporaryDirectory(prefix='joint-gains-') as tmp:
        tmp=Path(tmp)
        out=BASE/'results'
        if a.source:
            expected=(BASE/'input.sha256').read_text().split()[0]
            if not a.source.is_file() or hashfile(a.source)!=expected:
                raise ValueError('Workbook hash does not match input.sha256. See DATA.md.')
            (tmp/'data').mkdir()
            source=tmp/'data/source.xlsx'
            shutil.copyfile(a.source,source)
            assert hashfile(source)==expected
            shutil.copytree(BASE/'audit/lp',tmp/'audit/lp')
            out=tmp/'results'
        else:
            print('Reference tables only. Pass --source to run the data and transport certificate checks.')
        env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',SOURCE_DATE_EPOCH='1798027200',
                 MPLCONFIGDIR=str(tmp/'matplotlib'))
        def call(script,*params,py=sys.executable):
            res=subprocess.run([str(py),'-E','-s','-B',str(CHECKS/script),*map(str,params)],
                   cwd=tmp,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180)
            if res.returncode:
                raise RuntimeError(script+'\n'+res.stdout)
            return res.stdout.strip()
        if a.source:
            run=json.loads(call('analysis.py',source,out))
            print('Main calculation',run,flush=True)
            assert run==dict(comparisons=30,source_records=2600,positive_all_trials=0,positive_net=3,strict_gaps=22,trials=90)
            print(call('short.py',source,out),flush=True)
            print('Deletion checks',call('influence.py',source,out),flush=True)
            print('Prefix scenarios',call('prefix.py',source,out),flush=True)
            items=sorted(p.name for p in out.glob('*.csv'))
            assert items==sorted(p.name for p in (BASE/'results').glob('*.csv'))
            for name in items:
                assert hashfile(out/name)==hashfile(BASE/'results'/name),name
            print('Byte-identical result tables',len(items),flush=True)
        for test in ('reverse','signed','flow_test','boundaries','small','compression','compatibility','prescribed','plateau'):
            if test in ('reverse','signed') and not a.source:
                continue
            r=json.loads(call(test+'.py',*([source,out] if test in ('reverse','signed') else [])))
            assert r==json.loads((BASE/'audit'/(test+'.json')).read_text()),test
            print(test,{k:(len(v) if isinstance(v,list) else v) for k,v in r.items()},flush=True)
        for tool,file,params in [('verify_roots','root_checks',[tmp,BASE/'audit/lp']),
                                 ('intervals','intervals',[tmp]),('frontier','frontier',[out])]:
            if tool!='frontier' and not a.source:
                continue
            current=json.loads(call(tool+'.py',*params))
            assert current==json.loads((BASE/'audit'/(file+'.json')).read_text()),tool
            print(tool,current,flush=True)
        windows=json.loads(call(BASE/'audit/window_bounds.py'))
        assert windows==json.loads((BASE/'audit/window_bounds.json').read_text())
        print('Cell-wise bounds checked without the renewal formula',len(windows['bounds_in_millionths']),flush=True)
        strict=json.loads(call(BASE/'audit/rigidity.py'))
        assert strict==json.loads((BASE/'audit/rigidity.json').read_text())
        print('Rigidity examples on exponential densities',strict,flush=True)
        if a.lp:
            extra=json.loads(call('interval_samples.py',py=a.lp.resolve()))
            assert extra==json.loads((BASE/'audit/lp-trimmed.json').read_text()),extra
            fresh=tmp/'lp'
            print(call('direct_lp.py',tmp,fresh,a.reader.resolve(),py=a.lp.resolve()),flush=True)
            assert hashfile(fresh/'replication.json')==hashfile(BASE/'audit/lp/replication.json')
            solved=json.loads(call('verify_roots.py',tmp,fresh))
            assert solved==json.loads((BASE/'audit/root_checks.json').read_text())
            print('New LP witnesses verified, solver free to choose among optimal plans.')
        call('explorer.py',tmp/'Explorer.html')
        assert hashfile(tmp/'Explorer.html')==hashfile(BASE/'Explorer.html')
        print('Identical HTML from aggregate counts')
        if a.html:
            subprocess.run(['node',str(CHECKS/'explorer_test.js')],check=True,cwd=tmp,timeout=30)
        if a.sdk:
            r=json.loads(call('formal.py',a.sdk.resolve(),tmp/'lean'))
            v='v33' if '4.33.1' in r['version'] else 'v37'
            ref=json.loads((BASE/'audit'/v/'results.json').read_text())
            for k in ['axioms','inputs','replayed','wrong_diagnostics_rejected']:
                assert r[k]==ref[k],k
            print('Lean',r['version'],r['axioms'],'five mutations rejected',flush=True)
        if a.figures:
            print(call('plots.py',tmp/'figures',py=a.figures.resolve()),flush=True)
            for name in ['compression','trimming','size','profile']:
                for ext in ['pdf','svg']:
                    x=tmp/'figures'/(name+'.'+ext)
                    assert x.stat().st_size>1000
                    print('Generated',x.name,hashfile(x))
            if a.keep_figures:
                shutil.copytree(tmp/'figures',a.keep_figures)
        print('PASS. Optional checks:',{'lean':bool(a.sdk),'figures':bool(a.figures),'source':bool(a.source),'numeric_html':bool(a.html),'lp':bool(a.lp)})


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    go()
