"""Deterministic exhaustive integer replay from archived geng input.
python3 replay.py 12 for a quick smoke test; python3 verify.py --full for everything.
"""
import subprocess,sys,gzip,json,hashlib,os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from checkcuts import check
def call(cmd,b=b''):
    p=subprocess.run(cmd,input=b,capture_output=True,check=True)
    return p.stdout,p.stderr
def check_order(n,B,want):
    digest,*target=want
    assert hashlib.sha256(B).hexdigest()==digest
    jobs=1 if n<13 else min(int(os.environ.get('JOBS','11')),11)
    def work(i):
        miss,stat=call(['./census',str(i),str(jobs)],B)
        hard,res=call(['./cover'],miss)
        a=list(map(int,stat.split()));b=list(map(int,res.split()))
        assert a[3]==b[0]==miss.count(b'\n') and b[1]==hard.count(b'\n')
        return a+b[1:],hard
    with ThreadPoolExecutor(jobs) as pool:r=list(pool.map(work,range(jobs)))
    out=[sum(col) for col in zip(*(v for v,k in r))]
    print(n,out,flush=True)
    assert target==out and sum(out[:2])==B.count(b'\n')
    return [s for _,b in r for s in b.splitlines()]
def more():
    assert check()==Path('cuts.log').read_text()
    expected=Path('named.log').read_bytes()
    keys=[line.split()[0] for line in expected.decode().splitlines()]
    assert call([sys.executable,'named.py']+keys)[0]==expected
    from hamdp import run
    assert run()==Path('hamdp.log').read_text()
    print('Named census, cut bounds, Hamilton exclusions passed')
if __name__=='__main__':
    cap=int(sys.argv[1]) if len(sys.argv)>1 else 15
    for s in ['census','cover','cuts','nonham']:
        subprocess.run(['clang++','-std=c++17','-O3','-march=native',s+'.cpp','-o',s],check=True)
    if cap==0:more();sys.exit()
    data=json.load(open('counts.json'));hard=[]
    with gzip.open('graphs.g6.gz','rb') as h:
        for n in range(5,cap+1):
            v=data[str(n)]
            hard+=check_order(n,b''.join(h.readline() for _ in range(v[1]+v[2])),v)
        if cap==15:assert not h.read()
    assert sorted(hard)==[k for k in gzip.open('hard.txt.gz','rb').read().splitlines() if k[0]-63<=cap]
    if cap==15:more()
