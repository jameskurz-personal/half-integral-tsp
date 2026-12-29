// Enumerate matchings of unused edges. On other edges use colours 0..2.
// Non-matched vertices see two copies each of two distinct colours.
// Matched vertices see all three. Every outcome omits one of 0..2.
#include<bits/stdc++.h>
using namespace std;
using U=unsigned long long;
int n,m,eu[32],ev[32],inc[16][4],adj[16],ed[16][16],color[32],pos_[16][32],all;
int nspec,S,order_[32],len,code[16],lut[4096][4];
struct Witness { U bad; string colors; };
struct Group {vector<Witness> w; bool done;};
Group G[16][7]; int left_,Zmask,Tmask,needs[16];
long long solutions,tries,printed;
const char *names[]={"Z0","Z1","Z2","T111","T100","T010","T001"};
// Can a marking hit the forbidden set of every witness?
bool miss(const vector<Witness>& w,U marked,U assigned,int i=0){
 while(i<int(w.size()) && (marked&w[i].bad))++i;
 if(i==int(w.size()))return true;
 for(U b=w[i].bad&~assigned;b;b&=b-1){
  U x=b&-b;int v=__builtin_ctzll(x)/3;
  if(miss(w,marked|x,assigned|(7ull<<(3*v)),i+1))return true;
 }
 return false;
}
void record_(int r,int q,U bad){
 auto &g=G[r][q];if(g.done)return;
 for(auto &c:g.w)if((c.bad&bad)==c.bad)return;
 U assigned=0;
 for(U b=bad;b;b&=b-1)assigned|=7ull<<(3*(__builtin_ctzll(b)/3));
 // Reject if previous boxes cover the candidate: forbid using its bad markings.
 // Individual subsumption above is enough here.
 string s(m,'0');for(int i=0;i<m;i++)s[i]+=color[i];
 g.w.push_back({bad,s});
 if(!miss(g.w,0,0)){g.done=true;left_--;
 needs[r]^=1<<q;
 if(!(needs[r]&7))Zmask&=~(1<<r);
 if(!(needs[r]&120))Tmask&=~(1<<r);
 for(int i=int(g.w.size())-1;i>=0;i--){
   auto h=g.w[i];g.w.erase(g.w.begin()+i);
   if(miss(g.w,0,0))g.w.insert(g.w.begin()+i,h);
 }}
}
int conn(int *A,int vertices){
 int f=vertices&-vertices,seen=f;
 while(f){int v=__builtin_ctz(f);f&=f-1;int a=A[v]&vertices&~seen;f|=a;seen|=a;}
 return seen==vertices;
}
void solution(){
 solutions++;
 if(!(Tmask&~S)){
    bool good=false;
    for(int b=Zmask&S;b;b&=b-1){
      int v=__builtin_ctz(b);int *I=inc[v];
      int q=color[I[0]]==color[I[1]]?0:color[I[0]]==color[I[2]]?1:2;
      if(needs[v]>>q&1){good=true;break;}
    }
    if(!good)return;
 }
 int A[3][16]={};
 for(int e=0;e<m;e++)if(color[e]!=3)
 for(int i=0;i<3;i++)if(i!=color[e]){A[i][eu[e]]|=1<<ev[e];A[i][ev[e]]|=1<<eu[e];}
 for(int i=0;i<3;i++)if(!conn(A[i],all))return;
 int q[16],om[16]; U bad=0;
 for(int v=0;v<n;v++){
  int *I=inc[v];
  if(S>>v&1){
    int t=1;while(color[I[t]]!=color[I[0]])t++;
    q[v]=t-1; bad|=1ull<<(3*v+t-1);
    int c=0;while(__builtin_popcount(A[c][v])!=4)c++;om[v]=c;
  }else{int t=0;while(color[I[t]]!=3)t++;q[v]=3+t;}
 }
 for(int v=0;v<n;v++)if(!G[v][q[v]].done){
  if(q[v]<3&&!conn(A[om[v]],all^(1<<v)))continue;
  record_(v,q[v],bad&~(7ull<<(3*v)));
 }
}
void paint(int i){
 if(!left_||(!(S&Zmask)&&!(Tmask&~S)))return;
 if(i==len){solution();return;}
 int e=order_[i],u=eu[e],v=ev[e],a=pos_[u][e],b=pos_[v][e];
 int mask=lut[code[u]][a]&lut[code[v]][b];
 for(;mask;mask&=mask-1){
  int c=__builtin_ctz(mask);color[e]=c;
  code[u]-=(4-c)<<(3*a);code[v]-=(4-c)<<(3*b);
  paint(i+1);
  code[u]+=(4-c)<<(3*a);code[v]+=(4-c)<<(3*b);
 }
}
void solve(){
 if(!(S&Zmask)){
   bool possible=false;
   for(int b=Tmask&~S;b;b&=b-1){
     int v=__builtin_ctz(b);
     for(int t=0;t<4;t++)if(color[inc[v][t]]==3&&(needs[v]>>(3+t)&1))possible=true;
   }
   if(!possible)return;
 }
 if(__builtin_popcount(S)==2&&!Tmask){
   // Still allow any pair of special vertices containing an open Z root.
 }
 tries++;
 int used[16]={};len=0;
 int r=S==all?-1:__builtin_ctz(all^S),z=0;
 for(int v=0;v<n;v++)code[v]=4*585;
 for(int i=0;r>=0&&i<4;i++){int e=inc[r][i];if(color[e]!=3)color[e]=z++;}
 unsigned edges=0;
 for(int e=0;e<m;e++){
   int u=eu[e],v=ev[e];
   if(color[e]==3||u==r||v==r){
    used[u]++;used[v]++;
    code[u]-=(4-color[e])<<(3*pos_[u][e]);code[v]-=(4-color[e])<<(3*pos_[v][e]);
   }else edges|=1u<<e;
 }
 while(edges){
  int best=-1,k=-1;
  for(unsigned b=edges;b;b&=b-1){
   int e=__builtin_ctz(b),u=eu[e],v=ev[e];
   int score=used[u]*used[u]+used[v]*used[v];
   if(score>best)best=score,k=e;
  }
  order_[len++]=k;edges^=1u<<k;used[eu[k]]++;used[ev[k]]++;
 }
 paint(0);
}
void match(int free_,int spec){
 if(!left_)return;
 if(__builtin_popcount(free_)==spec){S|=free_;solve();S^=free_;return;}
 int v=__builtin_ctz((free_&Zmask)?(free_&Zmask):free_);free_^=1<<v;
 if(spec){S|=1<<v;match(free_,spec-1);S^=1<<v;}
 for(int b=free_&adj[v];b;b&=b-1){
   int w=__builtin_ctz(b),e=ed[v][w];color[e]=3;
   match(free_^(1<<w),spec);color[e]=-1;
 }
 
}
int main(int ac,char**av){
 FILE *ff=fopen(av[1],"w");int maxs=atoi(av[2]);string s;int ng=0,nf=0;
 for(int a=0;a<256;a++){
  int c[4]={};for(int i=0;i<4;i++)c[a>>(2*i)&3]++;
  if(!((c[3]==1&&c[0]*c[1]*c[2]==1)||(!c[3]&&max({c[0],c[1],c[2]})==2&&min({c[0],c[1],c[2]})==0)))continue;
  for(int b=0;b<16;b++){
   int h=0;for(int i=0;i<4;i++)h+=((b>>i&1)?4:(a>>(2*i)&3))<<(3*i);
   for(int i=0;i<4;i++)if(b>>i&1)lut[h][i]|=(1<<(a>>(2*i)&3))&7;
  }
 }
 while(cin>>s){
  printf("G %s\n",s.c_str());ng++;n=s[0]-63;all=(1<<n)-1;left_=7*n;Zmask=Tmask=all;fill(needs,needs+n,127);m=S=0;
  memset(adj,0,sizeof adj);memset(color,-1,sizeof color);int d[16]={};
  for(int v=1,i=0;v<n;v++)for(int u=0;u<v;u++,i++)if((s[1+i/6]-63)>>(5-i%6)&1){
    eu[m]=u;ev[m]=v;ed[u][v]=ed[v][u]=m;adj[u]|=1<<v;adj[v]|=1<<u;
    for(int w:{u,v}){pos_[w][m]=d[w];inc[w][d[w]++]=m;}m++;
  }
  for(int i=n%2;i<=min(n,maxs)&&left_;i+=2)match(all,i);
  for(int r=0;r<n;r++)for(int q=0;q<7;q++){
    auto &g=G[r][q];
    if(!g.done){nf++;fprintf(ff,"%s %d %s\n",s.c_str(),r,names[q]);}
    else for(auto &c:g.w){printed++;printf("%d %d 0 0 %s %s\n",r,q<3?q:q+6,c.colors.c_str(),string(m,'-').c_str());}
    g.w.clear();g.done=false;
  }
 }
 fprintf(stderr,"graphs %d tries %lld solutions %lld certificates %lld failed %d\n",ng,tries,solutions,printed,nf);
 return ferror(ff)||fclose(ff)||fflush(stdout)||ferror(stdout);
}
