// Clean-room proof automaton for the ring theorem. Does not read ring.json.
// Exact determinization: each node is the FULL set of realizable (colour vector, three partitions) states.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <set>
#include <array>
#include <algorithm>
#include <functional>
#include <numeric>
using namespace std; typedef vector<int> V; typedef vector<char> Set;
struct Mult{int m[3];}; vector<Mult> AL; // edge columns with total <=2
vector<V> parts[4]; map<V,int> pid[4]; int pw3[5]={1,3,9,27,81};
V canon(const V&L){map<int,int>r;V o;for(int x:L){auto it=r.find(x);if(it==r.end())it=r.emplace(x,(int)r.size()).first;o.push_back(it->second);}return o;}
struct DSU{int p[16];DSU(int n){for(int i=0;i<n;i++)p[i]=i;}int f(int x){while(p[x]!=x)x=p[x];return x;}void u(int a,int b){p[f(a)]=f(b);}};
int nst(int n){int b=parts[n].size();return pw3[n]*b*b*b;}
int enc(int n,int c,int a,int b,int d){int B=parts[n].size();return ((c*B+a)*B+b)*B+d;}
int col(int c,int i){return c/pw3[i]%3;}
bool par(int c,const Mult&x,const Mult&y){for(int r=0;r<3;r++)if((1+(c==r)+x.m[r]+y.m[r])&1)return false;return true;}
struct Word{int a,b;V w;}; // w cyclic; -1-i incoming, >=0 outgoing
vector<Word> words; vector<vector<vector<int>>> Tr; // Tr[word][src]=targets
void build(const Word&W){int a=W.a,b=W.b,L=a+b;vector<set<int>> R(nst(a));vector<int> e(L);
 for(int c=0;c<pw3[a];c++)for(int d=0;d<pw3[b];d++){
  V cc(L);for(int i=0;i<L;i++)cc[i]=W.w[i]<0?col(c,-1-W.w[i]):col(d,W.w[i]);
  function<void(int)> rec=[&](int i){ // e[i] joins port i and i+1; port i has edges e[i-1],e[i]
   if(i==L){if(!par(cc[0],AL[e[L-1]],AL[e[0]]))return;
    vector<pair<int,int>> tr[3];
    for(int r=0;r<3;r++)for(int p=0;p<(int)parts[a].size();p++){DSU D(L);auto id=[&](int x){return x<0?-1-x:a+x;};
      for(int j=0;j<L;j++)if(AL[e[j]].m[r])D.u(id(W.w[j]),id(W.w[(j+1)%L]));
      for(int x=0;x<a;x++)for(int y=0;y<x;y++)if(parts[a][p][x]==parts[a][p][y])D.u(x,y);
      bool ok=true;for(int x=0;x<a&&ok;x++){bool t=false;for(int y=0;y<b;y++)t|=D.f(x)==D.f(a+y);ok=t;}
      if(!ok)continue;V q;for(int y=0;y<b;y++)q.push_back(D.f(a+y));tr[r].push_back({p,pid[b][canon(q)]});}
    for(auto&x:tr[0])for(auto&y:tr[1])for(auto&z:tr[2])R[enc(a,c,x.first,y.first,z.first)].insert(enc(b,d,x.second,y.second,z.second));
    return;}
   for(int k=0;k<(int)AL.size();k++){if(i&&!par(cc[i],AL[e[i-1]],AL[k]))continue;e[i]=k;rec(i+1);}};
  rec(0);}
 vector<vector<int>> T(nst(a));for(int s=0;s<nst(a);s++)T[s].assign(R[s].begin(),R[s].end());Tr.push_back(T);}
// half block: ports in path order perm[0..n-1]; cut edges E0 before perm[0], E1 after perm[n-1].
set<array<int,4>> half(int n,const V&perm,Mult E0,Mult E1){set<array<int,4>> out;
 for(int c=0;c<pw3[n];c++){vector<int> e(n+1);function<void(int)> rec=[&](int i){
   if(i==n){if(!par(col(c,perm[n-1]),n==1?E0:AL[e[n-1]],E1))return;array<int,4> s;s[0]=c;
     for(int r=0;r<3;r++){DSU D(n);for(int j=1;j<n;j++)if(AL[e[j]].m[r])D.u(perm[j-1],perm[j]);V q;for(int x=0;x<n;x++)q.push_back(D.f(x));s[1+r]=pid[n][canon(q)];}
     out.insert(s);return;}
   for(int k=0;k<(int)AL.size();k++){if(!par(col(c,perm[i-1]),i==1?E0:AL[e[i-1]],AL[k]))continue;e[i]=k;rec(i+1);}};
  rec(1);}return out;}
bool joined(int n,int p,int q){DSU D(n);for(int x=0;x<n;x++)for(int y=0;y<x;y++)if(parts[n][p][x]==parts[n][p][y]||parts[n][q][x]==parts[n][q][y])D.u(x,y);for(int x=1;x<n;x++)if(D.f(x)!=D.f(0))return false;return true;}
int main(){
 for(int x=0;x<=2;x++)for(int y=0;x+y<=2;y++)for(int z=0;x+y+z<=2;z++)AL.push_back({{x,y,z}}); if(AL.size()!=10)return 1;
 for(int n=1;n<=3;n++){function<void(V)> g=[&](V p){if((int)p.size()==n){pid[n][p]=parts[n].size();parts[n].push_back(p);return;}int m=p.empty()?0:*max_element(p.begin(),p.end())+1;for(int i=0;i<=m;i++){V q=p;q.push_back(i);g(q);}};g({});}
 // alphabet: all cyclic arrangements up to rotation and relabelling of outgoing ports, nonconsecutive
 for(int a=2;a<=3;a++)for(int b=2;b<=3;b++){set<V> seen;V v;for(int i=0;i<a;i++)v.push_back(-1-i);for(int i=0;i<b;i++)v.push_back(i);sort(v.begin(),v.end());
  do{int ch=0,L=a+b;for(int i=0;i<L;i++)ch+=(v[i]<0)!=(v[(i+1)%L]<0);if(ch<=2)continue;int s=find(v.begin(),v.end(),-1)-v.begin();V u;map<int,int>ren;
    for(int i=0;i<L;i++){int x=v[(s+i)%L];if(x>=0){if(!ren.count(x)){int t=ren.size();ren[x]=t;}x=ren[x];}u.push_back(x);}seen.insert(u);}while(next_permutation(v.begin(),v.end()));
  for(auto&u:seen){words.push_back({a,b,u});build(words.back());}printf("alphabet %d->%d: %zu words\n",a,b,seen.size());}
 Mult n01[2]={{{1,0,1}},{{0,1,1}}},n10[2]={{{0,1,1}},{{1,0,1}}},g0[2]={{{1,1,0}},{{0,0,0}}};Mult*BD[3]={n01,n10,g0};
 // halves for all permutations
 map<pair<V,int>,set<array<int,4>>> HF;for(int n=1;n<=3;n++){V p(n);iota(p.begin(),p.end(),0);do for(int k=0;k<3;k++)HF[{p,k}]=half(n,p,BD[k][0],BD[k][1]);while(next_permutation(p.begin(),p.end()));}
 auto image=[&](const Set&S,int w){Set T(nst(words[w].b),0);for(size_t s=0;s<S.size();s++)if(S[s])for(int t:Tr[w][s])T[t]=1;return T;};
 auto close=[&](int n,const Set&S,const V&p,int k){int B=parts[n].size();for(size_t s=0;s<S.size();s++)if(S[s]){int d=s%B,c=s/B%B,b=s/B/B%B,cl=s/B/B/B;
   for(auto&h:HF[{p,k}])if(h[0]==cl&&joined(n,b,h[1])&&joined(n,c,h[2])&&joined(n,d,h[3]))return true;}return false;};
 long nodes=0,arcs=0,checks=0,fail=0;
 auto explore=[&](int n0,Set S0,int mode){ // mode 0 N01,1 N10,2 G ; 12,13 nonconsecutive
   int cap=mode>=10?4:1;map<pair<pair<int,int>,Set>,int> seen;vector<pair<pair<int,int>,Set>> Q;auto put=[&](int h,int n,const Set&S){auto k=make_pair(make_pair(h,n),S);if(seen.emplace(k,1).second)Q.push_back(k);};put(0,n0,S0);
   for(size_t i=0;i<Q.size();i++){int h=Q[i].first.first,n=Q[i].first.second;Set S=Q[i].second;nodes++;
    if(find(S.begin(),S.end(),1)==S.end()){fail++;continue;}
    if(mode<10){V p(n);iota(p.begin(),p.end(),0);do{checks++;if(!close(n,S,p,0)&&!close(n,S,p,1))fail++;if(mode<2&&!close(n,S,p,2))fail++;if(mode<2&&h&&!close(n,S,p,0))fail++;}while(next_permutation(p.begin(),p.end()));}
    else if(h==4&&n==mode-10){V p=n==2?V{0,2}:V{0,1,2};do{int c=0;for(int x=0;x<n;x++)c+=p[x]*pw3[x];checks++;int one=pid[n][V(n,0)];if(!S[enc(n,c,one,one,one)])fail++;}while(next_permutation(p.begin(),p.end()));}
    for(size_t w=0;w<words.size();w++)if(words[w].a==n&&(mode!=13||words[w].b==3)){arcs++;put(min(cap,h+1),words[w].b,image(S,w));}
    if(Q.size()>20000){puts("too many");exit(2);}}
   printf("mode %d width %d: %zu reachable sets\n",mode,n0,Q.size());};
 for(int n=1;n<=3;n++)for(int k=0;k<3;k++){V id(n);iota(id.begin(),id.end(),0);Set S(nst(n),0);for(auto&h:HF[{id,k}])S[enc(n,h[0],h[1],h[2],h[3])]=1;explore(n,S,k);}
 for(int n=2;n<=3;n++){V id(n);iota(id.begin(),id.end(),0);Set S(nst(n),0);int c=n==2?0+2*3:0+1*3+2*9;int f=pid[n][id];S[enc(n,c,f,f,f)]=1;explore(n,S,10+n);}
 printf("nodes %ld arcs %ld closure tests %ld FAILURES %ld\n",nodes,arcs,checks,fail);return fail!=0;}
