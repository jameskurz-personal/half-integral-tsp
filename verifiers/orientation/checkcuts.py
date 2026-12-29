import json,subprocess
def check():
    src='';seen=set()
    for name,mode,D,law in map(json.loads,open('stress.jsonl')):
        if name in seen:continue
        seen.add(name)
        k=12 if name=='PG23' else 10 if name in ['C2','C5','Robertson19','S16B','r10_22','R40_5_1','R30_5_2','BP4_1'] else 8
        src+=f'{name} {len(D)//2} {k} '+' '.join(str(i) for e in D for i in e)+'\n'
    return subprocess.run(['./cuts'],input=src,text=True,capture_output=True,check=True).stdout
if __name__=='__main__':print(check(),end='')
