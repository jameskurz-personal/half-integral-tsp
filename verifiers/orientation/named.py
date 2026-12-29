import json,subprocess,sys
def graph6(D):
    n=len(D)//2; E={tuple(sorted(e)) for e in D}
    bits=''.join(str(int((i,j) in E)) for j in range(n) for i in range(j))
    bits+='0'*(-len(bits)%6)
    return chr(n+63)+''.join(chr(63+int(bits[i:i+6],2)) for i in range(0,len(bits),6))
if __name__=='__main__':
    s=open('census.cpp').read().replace('using U=unsigned;', 'using U=unsigned long long;').replace('[32]','[64]').replace('[16]','[32]').replace('1u<<','1ull<<').replace('__builtin_ctz(','__builtin_ctzll(').replace('__builtin_popcount(','__builtin_popcountll(').replace('n<=15','n<=31')
    subprocess.run(['clang++','-O3','-march=native','-std=c++17','-x','c++','-','-o','named'],input=s,text=True,check=True)
    jobs={name:graph6(D) for name,mode,D,L in map(json.loads,open('stress.jsonl')) if mode=='random0'}
    for name in sys.argv[1:]:
        print(name,flush=True,end=' ')
        r=subprocess.run(['./named'],input=jobs[name]+'\n',text=True,capture_output=True,check=True)
        print(r.stderr.strip(),flush=True)
        if r.stdout:open('named-'+name+'.miss','w').write(r.stdout)
