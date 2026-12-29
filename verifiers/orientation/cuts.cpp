// Disjoint path terminals in a quartic graph. Test cyclic connectivity >= k.
#include <algorithm>
#include <vector>
#include <iostream>
#include <cassert>
#include <string>
using namespace std;
int n,g[310][4],deg[310],backid[310][4],par[310],cap[310][4],queue_[310];
using Path=vector<int>;
bool sink_[310],used[310];
int flow(const Path&S,const Path&T,int k){
 for(int i=0;i<n;i++)for(int j=0;j<4;j++)cap[i][j]=1;
 fill(sink_,sink_+n,false);
 for(int x:T)sink_[x]=true;
 for(int f=0;f<k;f++){
  fill(par,par+n,-1);
  int l=0,r=0,t=-1;
  for(int x:S){par[x]=4;queue_[r++]=x;}
  while(l<r&&t<0){
   int x=queue_[l++];
   for(int j=0;j<4;j++){
    int y=g[x][j];
    if(par[y]==-1&&cap[x][j]){
     par[y]=backid[x][j];
     if(sink_[y]){t=y;break;}
     queue_[r++]=y;
    }
   }
  }
  if(t==-1)return f;
  while(par[t]!=4){
   int j=par[t],x=g[t][j];
   ++cap[t][j];--cap[x][backid[t][j]];t=x;
  }
 }
 return k;
}
vector<Path> P,Q;
void extend(Path& s,int l){
 if(s.size()==l){
  if(!s[0])P.push_back(s);
  if(s.front()<=s.back())Q.push_back(s);
  return;
 }
 for(int y:g[s.back()])if(!used[y]){
  used[y]=true;s.push_back(y);extend(s,l);s.pop_back();used[y]=false;
 }
}
bool check(int k){
 P.clear();Q.clear();
 for(int x=0;x<n;x++){
  Path s={x};used[x]=true;extend(s,k/2-1);used[x]=false;
 }
 for(auto &s:P){
  for(int x:s)used[x]=true;
  for(auto &t:Q){
   bool b=true;for(int y:t)if(used[y])b=false;
   if(b&&flow(s,t,k)<k){for(int x:s)used[x]=false;return false;}
  }
  for(int x:s)used[x]=false;
 }
 return true;
}
int main(){
 string name;int k;
 while(cin>>name>>n>>k){
  assert(n<=300);fill(deg,deg+n,0);
  for(int i=0,x,y;i<2*n;i++){
   cin>>x>>y;int j=deg[x]++,l=deg[y]++;assert(j<4&&l<4);
   g[x][j]=y;g[y][l]=x;backid[x][j]=l;backid[y][l]=j;
  }
  int t=4;while(t<=k&&check(t))t+=2;
  cout<<name<<" "<<n<<" "<<t-2<<endl;
 }
}
