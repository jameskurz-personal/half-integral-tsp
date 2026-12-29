using U=unsigned long long;
// Four bit sets of currently allowed classes. Choose a class with minimum domain.
static bool visit(U left,U a,U b,U c,U d){
  if(!left)return true;
  if(++nodes>NL || (left&~(a|b|c|d)))return false;
  U ab=a&b,cd=c&d, aob=a|b,cod=c|d;
  U singles=left&~(ab|cd|(aob&cod)),pick=singles;
  if(!pick)pick=left&~((ab&cod)|(cd&aob));
  if(!pick)pick=left&~(ab&cd);
  if(!pick)pick=left;
  U random=rnd();
  U high=pick&(~0ull<<(random&31));
  int i=__builtin_ctzll(high?high:pick);
  U x=1ull<<i,mask=~adjc[i];
  left^=x;
  int choices=!!(a&x)+2*!!(b&x)+4*!!(c&x)+8*!!(d&x);
  while(choices){
    int y=choices & (15<<((random>>6)&3));
    int j=__builtin_ctz(y?y:choices);choices^=1<<j;
    if(visit(left,j==0?a&mask:a,j==1?b&mask:b,j==2?c&mask:c,j==3?d&mask:d)){val[i]=j;return true;}
    if(nodes>NL)return false;
  }
  return false;
}
static bool dfs(int count){
  U A=(1ull<<count)-1;return visit(A,A,A,A,A);
}
