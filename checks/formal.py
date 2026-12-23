"""Build just the three named modules from a clean directory. No Lake dependencies."""
import hashlib,json,os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
home=Path(__file__).resolve().parents[1]
source=home/'formal'


def check(sdk,output):
    output.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ,PATH=str(sdk/'bin')+os.pathsep+os.environ.get('PATH',''),
             LEAN_PATH=str(output),LEAN_NUM_THREADS='1')
    def run(tag,args,fail=False):
        r=subprocess.run(args,cwd=output,env=env,stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT,timeout=75,text=True)
        msg=r.stdout
        (output/(tag+'.log')).write_text(msg)
        assert not any(t in msg for t in ['PANIC at','sorryAx','declaration uses','unknown module','unknown identifier','internal exception']),msg
        if fail:
            assert r.returncode==1 and msg.count('error:')==1 and 'mismatch' in msg.lower(),msg
        else:
            assert r.returncode==0 and 'error:' not in msg and 'warning:' not in msg,msg
        return msg

    lean=str(sdk/'bin/lean')
    ver=run('version',[lean,'--version'])
    assert '4.33.1' in ver or '4.37.1' in ver
    hashes={}
    for name in ('Segments','Compression','Audit'):
        p=source/(name+'.lean')
        t=p.read_text()
        assert not re.search(r'\b(sorry|admit|unsafe|axiom|native_decide|set_option)\b',t),name
        hashes[p.name]=hashlib.sha256(p.read_bytes()).hexdigest()
        shutil.copyfile(p,output/p.name)
        msg=run(name,[lean,'-j1','-o',name+'.olean',p.name])
    verified_axioms={}
    for target in ['placement','integerChain','gridUpper','prescription']:
        ax=['propext','Quot.sound']
        if '4.37.1' in ver or target=='prescription':
            ax.insert(1,'Classical.choice')
        verified_axioms[target]=ax
        exp="'JointGain."+target+"' depends on axioms: ["+', '.join(ax)+"]"
        assert msg.splitlines().count(exp)==1,msg
        assert ('@'+target+' :') in msg or ('\n'+target+' :') in msg,msg
    assert msg.count('depends on axioms:')==4
    modules=['Segments','Compression','Audit']
    stream=run('replay',[str(sdk/'bin/leanchecker'),'-v',*modules])
    assert sorted(stream.splitlines())==sorted('replaying '+x for x in modules),stream
    checks=[]
    reports={}
    def validate(name,msg,expected):
        if name+'.lean:' not in msg or not all(w in msg for w in expected):
            return False
        if 'has type' not in msg or 'expected to have type' not in msg:
            return False
        have,want=msg.split('expected to have type',1)
        want=want.split('@placement')[0]
        if name=='Stronger':
            return 'reward w P n ≤' in have and 'reward w P n <' in want
        if name=='Premise':
            return 'False →' in have and 'False →' not in want
        if name=='Grid':
            return 'fine' in have and 's < q' in have and 's < q' in want and 'L <' in want
        if name=='Lengths':
            return 'power h ds ≤' in have and 'power h ds <' in want
        if name=='Window':
            return 'Fits' in have and '< U j k - L i k' in want
        return False
    def mutate(name,needle,repl,expected):
        assert t.count(needle)==1
        data=t.replace(needle,repl)
        (output/(name+'.lean')).write_text(data)
        msg=run(name,[lean,'-j1',name+'.lean'],True)
        assert validate(name,msg,expected),msg
        reports[name]=(msg,expected)
        checks.append((name,hashlib.sha256(data.encode()).hexdigest(),hashlib.sha256(msg.encode()).hexdigest()))
    mutate('Stronger','reward w P n ≤ (q : Int) * reward','reward w P n < (q : Int) * reward',
           ('reward w P n ≤','reward w P n <'))
    mutate('Premise','  integerChain n q L U P w M hq h0 hm hcap hfit',
           '  fun (_extra : False) ↦ integerChain n q L U P w M hq h0 hm hcap hfit',('False','reward'))
    mutate('Window','P (j+1) - P i ≤ U j k - L i k :=','P (j+1) - P i < U j k - L i k :=',
           ('Fits','U j k - L i k'))
    mutate('Grid','else 0) L ≤','else 0) L <',('gridUpper','fine'))
    mutate('Lengths','power h ds ≤','power h ds <',('power h ds ≤','power h ds <'))
    assert len(set(b for _,_,b in checks))==5
    for name,(msg,expected) in reports.items():
        for other,(foreign,_) in reports.items():
            if other!=name:
                substituted=re.sub(r'^.*?error: ',msg.split('error: ')[0]+'error: ',foreign,count=1)
                assert not validate(name,substituted,expected)
    record={'version':ver.strip(),'axioms':verified_axioms,'wrong_diagnostics_rejected':20,'inputs':hashes,'negative':checks,'replayed':modules}
    (output/'results.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
