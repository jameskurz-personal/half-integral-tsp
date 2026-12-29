// For each Euler orientation (up to reversal), seek three disjoint good rows covering all arcs.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <string>
using namespace std;
using U=unsigned;
int n,m,a[32],b[32],u[32],v[32],inc[16],doo[16],di[16];
U all,edge,adj[16],out[16],in[16],touch[16],mask[16];
long long cnt,bad,ng,skip;
string line;
inline int low(U x){return __builtin_ctz(x);}
bool connected(U R){
 U seen=1,unprocessed=1;
 while(unprocessed){
  int j=low(unprocessed);unprocessed&=unprocessed-1;
  U x=touch[j]&~R;
  while(x){
   int k=low(x);x&=x-1;
   U y=(1u<<(a[k]^b[k]^j))&~seen;seen|=y;unprocessed|=y;
  }
  if(seen==all)return true;
 }
 return false;
}
U cyc[16],red[16];int nc;
bool choose(int i,U S,U T){
 if(i==nc)return connected(S)&&connected(T);
 return choose(i+1,S|red[i],T|(cyc[i]^red[i]))||choose(i+1,T|red[i],S|(cyc[i]^red[i]));
}
bool split(U R,U self){
 if(!connected(R))return false;
 U avail=edge^R; nc=0;
 while(avail){
  int e=low(avail),start=u[e],j=start;
  U s=0,t=0;
  do{
   U x=out[j]&avail;
   if(x){int k=low(x);s|=1u<<k;avail^=1u<<k;j=v[k];}
   else {assert(self>>j&1);self^=1u<<j;}
   x=in[j]&avail;
   if(x){int k=low(x);t|=1u<<k;avail^=1u<<k;j=u[k];}
   else {assert(self>>j&1);self^=1u<<j;}
  }while(j!=start);
  cyc[nc]=s|t;red[nc++]=s;
 }
 assert(!self);
 return choose(1,red[0],cyc[0]^red[0]);
}
bool matchrow(int j,U cols,U R,U self){
 if(j==n)return split(R,all^self);
 U x=out[j];
 for(;x;x&=x-1){
  int k=low(x);U c=1u<<v[k];
  if((cols&c)&&matchrow(j+1,cols^c,R|(1u<<k),self))return true;
 }
 U c=1u<<j;
 return (cols&c)&&matchrow(j+1,cols^c,R,self|c);
}
void orient(int i,U d){
 if(i==m){
  ++cnt;
  if(!matchrow(1,all^1,0,1)){
   ++bad;cout<<line<<" "<<d<<"\n";
  }
  return;
 }
 int p=a[i],q=b[i];
 for(int h=0;h<1+(i!=0);h++,swap(p,q)){
  if(doo[p]==2||di[q]==2)continue;
  u[i]=p;v[i]=q;doo[p]++;di[q]++;out[p]^=1u<<i;in[q]^=1u<<i;
  orient(i+1,d|(U(h)<<i));
  doo[p]--;di[q]--;out[p]^=1u<<i;in[q]^=1u<<i;
 }
}
int main(int argc,char** argv){
 long long idx=0;
 while(cin>>line){
  if(argc>=3 && (idx++%atoi(argv[2]))!=atoi(argv[1]))continue;
  n=line[0]-63;assert(n<=15);m=0;all=(1u<<n)-1;
  fill(touch,touch+n,0);
  for(int j=1,z=0;j<n;j++)for(int i=0;i<j;i++,z++)if((line[1+z/6]-63)>>(5-z%6)&1){
   a[m]=i;b[m]=j;touch[i]|=1u<<m;touch[j]|=1u<<m;m++;
  }
  assert(m==2*n);edge=(1u<<m)-1;
  for(int j=0;j<n;j++)assert(__builtin_popcount(touch[j])==4);
  // A quartic graph has only even cuts. Check for cuts <=2 by deleting pairs.
  bool ok=true;
  for(int i=0;i<m&&ok;i++)for(int j=0;j<i&&ok;j++)ok=connected((1u<<i)|(1u<<j));
  if(!ok){++skip;continue;}
  ++ng;orient(0,0);
 }
 cerr<<ng<<" "<<skip<<" "<<cnt<<" "<<bad<<endl;
 return 0;
}
