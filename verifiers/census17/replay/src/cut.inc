// Search for a minimum-cardinality shore with cut <=4 and 2<=size<=n/2.
// Size 2 or 3 is impossible. Deleting a vertex of internal degree <=2
// would preserve cut<=4, so minimum internal degree is at least 3.
// Thus size 4 implies K4, and larger examples contain a full closed star.
// A minimum shore is connected (otherwise take one component).
static bool grow(u32 S){
  int sz=__builtin_popcount(S), budget=n/2-sz;
  if(budget<0)return false;
  int cut=0; u32 frontier=0;
  for(u32 b=S;b;b&=b-1){
    u32 o=adj[__builtin_ctz(b)]&~S; int k=__builtin_popcount(o);
    if(k>=2){
      if(k-1>budget)return false;
      for(u32 a=o;a;a&=a-1)if(grow(S|(o^(a&-a))))return true;
      return false;
    }
    cut+=k; frontier|=o;
  }
  if(cut<=4)return true;
  if(budget>0)for(u32 a=frontier;a;a&=a-1)if(grow(S|(a&-a)))return true;
  return false;
}
static int mincut(){
  for(int i=0;i<n;i++){
    u32 A=adj[i];
    for(u32 b=A&~((2u<<i)-1); b;b&=b-1){
      u32 C=A&adj[__builtin_ctz(b)];
      while(C){if(adj[__builtin_ctz(C)]&C)return 4; C&=C-1;}
    }
    if(grow(A|(1u<<i)))return 4;
  }
  return 6;
}
