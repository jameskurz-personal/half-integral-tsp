from summaries import *
import gzip,sys,subprocess
from verify17 import verify
from contextlib import redirect_stdout
import time
def collect(final):
    rows=[];checks=[];unc=[];res=[];accepted=[];digests=[]
    keys=sorted(int(f.stem) for f in P('run17').glob('*.ok'))
    if final:assert keys==list(range(1200))
    for k in keys:
        p=f'run17/{k}';a=f'f17/{k}.atoms'
        q=qc(f'f17/{k}.count');d=ck(p+'.check');e=ck(p+'.c2')
        lines=lambda x:P(p+x).read_text().splitlines()
        fail=lines('.unc');solved=lines('.accepted');left=lines('.res')
        assert fail==lines('.fail') and Counter(fail)==Counter(solved+left) and len(fail)==len(set(fail))
        assert q['atoms']==d['graphs'] and 119*d['graphs']==d['cases_covered']+d['uncovered'] and len(fail)==d['uncovered']
        assert e['graphs']==e['cases_covered']==len(solved) and e['uncovered']==118*len(solved)
        assert [s.split()[0] for s in solved]==[s[2:] for s in lines('.two') if s.startswith('G ')]
        assert re.fullmatch('[a-f0-9]{64}',get(p+'.sha'))
        assert [int(x) for x in re.findall(r'\d+',get(p+'.g2'))]==[len(fail),len(left)]
        assert int(get(p+'.gen').split()[2])==d['graphs'] and int(get(p+'.gen').split()[-1])==len(fail)
        digest={s.split()[1]:s.split()[0] for s in lines('.digests')}
        if final:
            assert all(sha(f)==h for f,h in digest.items())
            assert sha(p+'.headers')==digest[a]
        rows.append(dict(k=k,quartic=q['quartic'],atoms=d['graphs'],cases=119*d['graphs'],certs1=d['certs'],covered1=d['cases_covered'],unc1=len(fail),certs2=e['certs'],covered2=len(solved),residual=len(left),**tt(p+'.time'),g6_sha256=digest[f'raw17/{k}.g6'],atoms_sha256=digest[a],first_sha256=get(p+'.sha'),two_sha256=digest[p+'.two'],unc_sha256=digest[p+'.unc'],res_sha256=digest[p+'.res']))
        checks.extend([str(k)+' '+get(p+ext) for ext in ['.gen','.check','.g2','.c2']])
        digests.extend(lines('.digests')+[get(p+'.sha')+'  '+p+'.first.stream'])
        unc.extend(fail);accepted.extend(solved);res.extend(left)
    total=aggregate(rows)
    assert len(unc)==len(set(unc))
    failed=lambda lines:{s.split()[0] for s in lines}
    total.update(pieces=len(keys),graphs1=total['atoms']-len(failed(unc)),graphs2=len(failed(unc))-len(failed(res)),graphs_fractional=len(failed(res)),unc_by_law=dict(Counter(x.split()[2] for x in unc)),res_by_law=dict(Counter(x.split()[2] for x in res)))
    print(total,flush=True)
    residual={}
    for key in res:
        name='solved/'+hashlib.sha256((key+'\n').encode()).hexdigest()+'.json'
        if not P(name).exists():
            print('missing',key)
            if final:raise ValueError('missing law')
            continue
        d,=json.load(open(name));g=d['g6']
        if g not in residual:residual[g]=d
        else:residual[g]['laws'].extend(d['laws'])
    if not final:return
    assert total['atoms']==82698184 and total['quartic']==86221634
    assert total['covered1']+total['covered2']+len(res)==total['cases']
    write('counts/census17.json',json.dumps(total,indent=2)+'\n')
    tab('manifests/census17.csv',rows)
    for f,content in [('logs/checkers17.txt',checks),('manifests/streams17.sha256',digests),('counts/one_lift_uncovered.txt',unc),('counts/two_lift_accepted.txt',accepted),('fractional/residual17.txt',res)]:
        write(f,''.join(s+'\n' for s in content))
    write('fractional/laws_n17_exceptions.json',json.dumps(list(residual.values()),separators=(',',':'))+'\n')
    with open(out/'logs/fractional17.txt','w') as log,redirect_stdout(log):
        verify(out/'fractional/residual17.txt',out/'fractional/laws_n17_exceptions.json')
    with gzip.open(out/'manifests/two_lift17.cert.gz','wb',compresslevel=5) as z:
        for k in keys:z.write(P(f'run17/{k}.two').read_bytes())
    print(get(out/'logs/fractional17.txt').splitlines()[-1])
if __name__=='__main__':collect('final' in sys.argv)
