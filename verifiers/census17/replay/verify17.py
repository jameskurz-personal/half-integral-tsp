"""Check the exact residual key set against the supplied fractional law library."""
import sys,json
from collections import Counter
from verify_fractional_laws import cases
from tsp43lib import graph6,is_atom,need,stars
def verify(keys,laws):
    lines=[tuple(s.split()) for s in open(keys)]
    data=json.load(open(laws))
    found=[];n_laws=n_terms=0
    for d in data:
        g=d['g6'];n,E=graph6(g)
        need(n==d['n']==17 and E==[tuple(e) for e in d['E']] and is_atom(n,E),'graph or atom')
        groups=cases(d)
        for (r,(kind,i)),acc in groups.items():
            name='Z'+str(i) if kind=='Z' else ['T111','T100','T010','T001'][stars(n,E)[r].index(i)]
            found.append((g,str(r),name))
            print(g,r,name,len(acc),'laws, all markings')
        n_laws+=len(d['laws']);n_terms+=sum(len(x['law']) for x in d['laws'])
    need(len(lines)==len(set(lines)) and Counter(lines)==Counter(found),'fractional coverage mismatch')
    print('PASS',len(data),'graphs',len(lines),'residual cases',n_laws,'laws',n_terms,'weighted outcomes')
if __name__=='__main__':verify(*sys.argv[1:])
