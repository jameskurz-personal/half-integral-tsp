import json,sys,glob,os,hashlib,warnings
os.environ['ALLOW_D']='1'
from laws import get
from verify_fractional_laws import cases
from tsp43lib import *
warnings.filterwarnings('ignore',message='Unrecognized options')
for fn in sorted(glob.glob('run17/*.ok')):
    for line in open(fn[:-3]+'.res'):
        g,r,q=line.split();r=int(r)
        name='solved/'+hashlib.sha256(line.encode()).hexdigest()+'.json'
        if os.path.exists(name):continue
        try:
            data=get(g,r,q,0)
        except Exception as e:
            print('universal attempt failed',line,e,flush=True);continue
        n,E=graph6(g)
        expected=('Z',int(q[1])) if q.startswith('Z') else ('T',stars(n,E)[r][['T111','T100','T010','T001'].index(q)])
        assert list(cases(data))==[(r,expected)]
        with open(name+'.tmp','w') as f:json.dump([data],f)
        os.replace(name+'.tmp',name)
