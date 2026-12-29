"""Decode a graph6 word and reversal bit mask."""
def decode(s,d):
    n=ord(s[0])-63
    E=[(i,j) for j in range(n) for i in range(j) if (ord(s[1+(j*(j-1)//2+i)//6])-63)>>(5-(j*(j-1)//2+i)%6)&1]
    return [e[::-1] if int(d)>>k&1 else e for k,e in enumerate(E)]
