import sys,hashlib
sha=hashlib.sha256()
rest=b''
with open(sys.argv[1],"wb") as hdr:
 while data:=sys.stdin.buffer.read(524288):
    sha.update(data)
    sys.stdout.buffer.write(data)
    s=rest+data
    e=s.rfind(b'\n')+1
    rest=s[e:]
    if e==0: continue
    i=0 if s.startswith(b'G ') else s.find(b'\nG ',0,e)+1
    while s.startswith(b'G ',i) and i<e:
        j=s.index(b'\n',i,e)
        hdr.write(s[i+2:j+1])
        i=s.find(b'\nG ',j,e)+1
        if not i: break
if rest: raise ValueError("partial last line")
sys.stdout.buffer.flush()
with open(sys.argv[2],'w') as f: print(sha.hexdigest(),file=f)
