#define main first_main
#include "census.cpp"
#undef main
#include <vector>
#include <fstream>
using namespace std;
vector<U> rows;
void enumerate(int j,U cols,U R){
 if(j==n){if(connected(R))rows.push_back(R);return;}
 for(U x=out[j];x;x&=x-1){
  int k=low(x);U c=1u<<v[k];if(cols&c)enumerate(j+1,cols^c,R|(1u<<k));
 }
 U c=1u<<j;if(cols&c)enumerate(j+1,cols^c,R);
}
int greedy(){
 U counts[162]={edge};int lo=0;
 for(int i=1;i<=150;i++){
  int best=-1;U r=0;
  for(auto x:rows){
    int val=64*__builtin_popcount(x&counts[lo])+16*__builtin_popcount(x&counts[lo+1])+4*__builtin_popcount(x&counts[lo+2])+__builtin_popcount(x&counts[lo+3]);
    if(val>best){best=val;r=x;}
  }
  for(int j=i-1;j>=lo;j--){U c=counts[j]&r;counts[j]^=c;counts[j+1]|=c;}
  if(!counts[lo])lo++;
  if(lo*3>=i)return i;
 }
 return 0;
}
int main(int argc,char **argv){
 U d;int cnt=0,miss=0;long long total=0;
 while(cin>>line>>d){
  n=line[0]-63;assert(n<=15);m=0;all=(1u<<n)-1;
  fill(touch,touch+n,0);fill(out,out+n,0);
  for(int j=1,z=0;j<n;j++)for(int i=0;i<j;i++,z++)if((line[1+z/6]-63)>>(5-z%6)&1){
   a[m]=i;b[m]=j;touch[i]|=1u<<m;touch[j]|=1u<<m;
   u[m]=d>>m&1?j:i;v[m]=i^j^u[m];out[u[m]]|=1u<<m;m++;
  }
  edge=(1u<<m)-1;rows.clear();enumerate(0,all,0);
  if(argc>1){for(auto x:rows)cout<<x<<" ";cout<<endl; continue;}
  int k=greedy();cnt++;total+=k;
  if(!k){cout<<line<<" "<<d<<'\n';miss++;}
 }
 cerr<<cnt<<" "<<miss<<" "<<total<<endl;
}
