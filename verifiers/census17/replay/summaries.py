from pathlib import Path as P
from recurrence import count
from statistics import stdev,mean
import csv,hashlib, json,math,re
from collections import Counter
from tsp43lib import need
lab=count()
out=P('artifacts')
def sha(f):return hashlib.sha256(P(f).read_bytes()).hexdigest()
def get(f):return P(f).read_text().strip()
def write(f,data): (out/f).write_text(data)
def tab(f,data):
    with open(out/f,'w') as fh:
        w=csv.DictWriter(fh,list(data[0]));w.writeheader();w.writerows(data)
def qc(f):
    t=get(f).split()
    return {k:int(x) for k,x in zip(t[::2],t[1::2])}
def ck(f):
    a=get(f).split()
    assert a[0:3]==['check_certificates','laws','ZT'] and a[15]=='special_hist'
    t={k:int(x) for k,x in zip(a[3:15:2],a[4:15:2])}
    assert t['cases_covered']==sum(map(int,a[16:])) and t['label_mismatch']==0
    return t
def tt(f):
    return {k:60*int(a)+float(b) for k,a,b in re.findall(r'(real|user|sys)\s+(\d+)m([.\d]+)s',get(f))}
def aggregate(ds):
    return {k:sum(d[k] for d in ds) for k,v in ds[0].items() if type(v) in (int,float) and k not in ('n','k','maxaut')}
def counts():
    rows=[];stats=[]
    for n in [*range(8,16),17]:
        qs=[]
        for k in range(1 if n<14 else 30 if n<17 else 1200):
            p=f'zd/{n}' if n<14 else f'f{n}/{k}'
            q=qc(p+'.count')
            assert n==q['n'] and q['quartic']==q['atoms']+q['nonatoms']
            assert q['atoms']==P(p+'.atoms').stat().st_size//(2+(n*(n-1)//2+5)//6)
            if n>=14:
                assert P(p+'.ok').exists()
                assert P(f'raw{n}/{k}.g6').stat().st_size==q['quartic']*(2+(n*(n-1)//2+5)//6)
                if n<=15:assert get(p+'.ref')==get(p+'.count') and sha(p+'.base')==sha(p+'.atoms')
            rows.append(dict(k=k,**q));qs.append(q)
        total=aggregate(qs)
        assert total['labelled_quartic']==lab[n]
        stats.append(dict(n=n,**total))
    tab('counts/filter_pieces.csv',rows);tab('counts/orders.csv',stats);print(stats[-1])
def zd():
    data=[];summary=[];lines=[];bad=[]
    for n in range(8,15):
        A=P(f'zd/{n}.atoms').read_bytes()
        pcm=[];un=[]
        for k in range((len(A.splitlines())+499)//500):
            p=f'zrun/{n}.{k:03d}'
            assert P(p+'.ok').exists() and get(p+'.stock')==get(p+'.check')
            a=P(p+'.atoms').read_bytes();pcm.append(a)
            assert a==P(p+'.headers').read_bytes()
            d=ck(p+'.check');assert d['graphs']==len(a.splitlines()) and 7*n*d['graphs']==d['cases_covered']+d['uncovered']
            unc=P(p+'.unc').read_text().splitlines();assert len(unc)==d['uncovered']
            un.extend(unc)
            data.append(dict(n=n,k=k,**d,atom_sha256=sha(p+'.atoms'),stream_sha256=get(p+'.sha')))
            lines.append(f'{p} '+get(p+'.check'))
        assert b''.join(pcm)==A
        bad.extend(un)
        dd=aggregate([d for d in data if d['n']==n]);fails=len({x.split()[0] for x in un})
        summary.append(dict(n=n,**dd,passing_atoms=dd['graphs']-fails,failing_atoms=fails))
    assert sorted(bad)==sorted(get('frac/zkeys').splitlines())
    tab('manifests/zero_pieces.csv',data);tab('counts/zero.csv',summary)
    write('logs/zero_checkers.txt','\n'.join(lines)+'\n')
    write('zero/failed_keys.txt','\n'.join(bad)+'\n')
    print('zero',aggregate(summary))
def bench():
    rows=[]
    for n in [17,18]:
        for f in sorted(P('bench').glob(f'{n}.*.ok')):
            p=str(f)[:-3];k=int(p.split('.')[-1]);t=tt(p+'.time')
            q=qc(p+'.count')
            d=dict(k=k,**q,**t,status=get(p+'.status'))
            if n==17:
                d.update(ck(p+'.check'));d['sha256']=get(p+'.sha')
                assert d['graphs']==q['atoms'] and d['cases_covered']+d['uncovered']==119*d['graphs']
            rows.append(d)
    tab('counts/calibration17.csv',rows[:10]);tab('counts/timed18.csv',rows[10:])
    assert len(rows)==20
    base=aggregate(rows[:10]);timed=aggregate(rows[10:])
    full=[]
    for row in rows[10:]:
        k=row['k'];p=f'more18/{k}';q=qc(p+'.count')
        assert P(p+'.ok').exists()
        tt1,tt2=([float(x) for x in get(p+'.'+s).split()] for s in ('tg','tf'))
        full.append(dict(k=k,**q,geng_user=tt1[1],geng_sys=tt1[2],filter_user=tt2[1],filter_sys=tt2[2],**tt(p+'.time'),**ck(p+'.check'),sha256=get(p+'.sha')))
    tab('counts/complete18.csv',full)
    s=aggregate(full);scale=lab[18]/s['labelled_quartic']
    cpu=(s['geng_user']+s['geng_sys']+s['filter_user']+s['filter_sys'])*scale
    check=(s['user']+s['sys'])/s['graphs']*s['atoms']*scale
    rate=base['atoms']/(base['user']+base['sys'])
    data=dict(cal17=base,cal18=timed,complete18=s,baseline_atoms_per_cpu_s=rate,baseline_minutes=82698184/rate/60/60,
             n18_raw_graphs=s['quartic']*1000,n18_raw_atoms=s['atoms']*1000,
             n18_labelled=lab[18],n18_scale=scale,n18_graphs=s['quartic']*scale,n18_atoms=s['atoms']*scale,
             n18_graph_filter_cpu_s=cpu,n18_first_pass_cpu_s=check)
    for c in [60,100,120]:
        data[f'n18_hours_{c}']=[cpu/c/3600,(cpu+check)/c/3600]
    write('counts/estimates.json',json.dumps(data,indent=2)+'\n');print(data)
if __name__=='__main__':counts();zd();bench()
