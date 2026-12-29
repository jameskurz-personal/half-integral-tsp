// Exclude Hamilton cycles by propagating degree equations and rejecting closed subtours.
#include <iostream>
#include <string>
#include <cassert>
#include <cstring>
using namespace std;
int n,t[80][4],u[160],v[160];
long long nodes;
struct state {signed char e[160];};
bool ham(state s){
 ++nodes;
 bool changed=true;int branch=-1;
 while(changed){
  changed=false;branch=-1;int best=10;
  for(int x=0;x<n;x++){
   int yes=0,free=0,a=-1;
   for(int j:t[x]){
    if(s.e[j]==1)yes++;
    if(!s.e[j]){free++;a=j;}
   }
   if(yes>2||yes+free<2)return false;
   if(!free)continue;
   if(yes==2||yes+free==2){
    for(int j:t[x])if(!s.e[j])s.e[j]=yes==2?-1:1;
    changed=true;
   }else if(free<best){branch=a;best=free;}
  }
 }
 int p[80],sz[80];
 for(int i=0;i<n;i++){p[i]=i;sz[i]=1;}
 for(int j=0;j<2*n;j++)if(s.e[j]==1){
  int a=u[j],b=v[j];while(p[a]!=a)a=p[a];while(p[b]!=b)b=p[b];
  if(a==b)return sz[a]==n;
  p[a]=b;sz[b]+=sz[a];
 }
 assert(branch!=-1);
 s.e[branch]=1;if(ham(s))return true;
 s.e[branch]=-1;return ham(s);
}
int main(){
 string name;
 while(cin>>name>>n){
  int deg[80]={};assert(n<=80);
  for(int i=0;i<2*n;i++){
   cin>>u[i]>>v[i];t[u[i]][deg[u[i]]++]=i;t[v[i]][deg[v[i]]++]=i;
  }
  for(int x=0;x<n;x++)assert(deg[x]==4);
  nodes=0;bool h=ham(state{});
  cout<<name<<" "<<n<<" "<<h<<" "<<nodes<<endl;
 }
}
