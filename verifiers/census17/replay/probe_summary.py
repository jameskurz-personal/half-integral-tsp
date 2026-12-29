from summaries import *
rows=[]
for f in sorted(P('more18').glob('*.fastok')):
    p=str(f)[:-7]
    d=ck(p+'.fastcheck')
    assert d['uncovered']==0 and d['cases_covered']==126*d['graphs']
    rows.append(dict(k=int(f.stem),**d,**tt(p+'.fasttime'),sha256=get(p+'.fastsha')))
assert len(rows)==10
tab('counts/fast18.csv',rows)
data=json.loads(get(out/'counts/estimates.json')); t=aggregate(rows)
work=(t['user']+t['sys'])/t['graphs']*data['n18_atoms']
data['n18_fast']=t;data['n18_fast_cpu_s']=work
data['n18_fast_hours']={str(c):(work+data['n18_graph_filter_cpu_s'])/3600/c for c in [60,100,120]}
print(t,data['n18_fast_hours'])
write('counts/estimates.json',json.dumps(data,indent=2)+'\n')
