// Enumerate single-edge sets of rooted atom. stdin: n m root mode, then edges u v.
// mode 0: every non-root vertex has even degree in singles (0,2,4). mode 1: exactly 2.
// Root patterns: any even subset. Output binary uint64 masks to stdout.
#include <cstdio>
#include <cstdint>
#include <vector>
using namespace std;
int n,m,r,mode;vector<int>U,V;vector<uint64_t> out;
int lastv[128];int deg[128];int rem_[128];
void rec(int e,uint64_t mask){
  if(e==m){out.push_back(mask);return;}
  int u=U[e],v=V[e];
  rem_[u]--;rem_[v]--;
  for(int s=0;s<2;s++){
    deg[u]+=s;deg[v]+=s;
    bool ok=true;
    for(int w:{u,v}){
      if(rem_[w]==0){ if(deg[w]&1)ok=false; if(mode==1&&w!=r&&deg[w]!=2)ok=false;}
      if(mode==1&&w!=r&&(deg[w]>2||deg[w]+rem_[w]<2))ok=false;
    }
    if(ok)rec(e+1,mask|(uint64_t(s)<<e));
    deg[u]-=s;deg[v]-=s;
  }
  rem_[u]++;rem_[v]++;
}
int main(){scanf("%d %d %d %d",&n,&m,&r,&mode);U.resize(m);V.resize(m);
 for(int i=0;i<m;i++){scanf("%d %d",&U[i],&V[i]);rem_[U[i]]++;rem_[V[i]]++;}
 rec(0,0);fwrite(out.data(),8,out.size(),stdout);}
