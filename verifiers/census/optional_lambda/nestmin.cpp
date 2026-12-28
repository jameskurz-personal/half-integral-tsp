// Exact minimiser of c.l(t) over long columns of a nested 3-cut instance. Integers only.
// Input: n m ; m lines u v arm c ; k ; k lines: size v1..  (laminar sets, each with exactly 3 boundary edges; inner first)
// Long column: t in {0..4}^E, all degrees even, all proper cuts >=4. load = t (fractional) or max(t,4-t) (arm).
// For each set A: table (s,kappa1..3 capped at 4) -> min cost of edges inside A, Pareto-pruned (kappa up, cost down).
#include <vector>
#include <array>
#include <map>
#include <algorithm>
#include <functional>
#include <cstdio>
#include <cstdlib>
using namespace std; typedef array<int,3> A3;
struct Ty{A3 k;int cost;};
int n,m;vector<int>U,V,Ar,C;vector<vector<int>>sets;vector<array<int,3>> bd;
vector<array<vector<Ty>,125>> tab;
static int load(int e,int t){return Ar[e]?max(t,4-t):t;}
int enc(int a,int b,int c){return a*25+b*5+c;}
long long nvalid=0;int target=1<<28;FILE*dumpf=nullptr;FILE*tabf=nullptr;map<vector<int>,int> rows; // columns of total cost >= target need not be seen
// process set A (idx) or whole graph (idx=-1). returns min cost if whole
int process(int idx,const vector<char>&inA,const vector<int>&kids){
  // nodes: loose vertices, 3 terminals per kid, port (if idx>=0)
  vector<int> owner(n,-1);for(size_t q=0;q<kids.size();q++)for(int v:sets[kids[q]])owner[v]=q;
  vector<int> node(n,-1);int N=0;vector<int> kind; // group for parity
  int groups=0;vector<int> grp;
  for(int v=0;v<n;v++)if(inA[v]&&owner[v]<0){node[v]=N++;grp.push_back(groups++);}
  vector<A3> term(kids.size());
  for(size_t q=0;q<kids.size();q++){for(int j=0;j<3;j++){int e=bd[kids[q]][j];int v=owner[U[e]]==(int)q?U[e]:V[e];
      if(node[v]>=0){puts("shared terminal");exit(3);} node[v]=N++;grp.push_back(groups);term[q][j]=node[v];}groups++;}
  int port=-1;if(idx>=0){port=N++;grp.push_back(groups++);}
  vector<int> ed;vector<array<int,2>> en;
  for(int e=0;e<m;e++){bool a=inA[U[e]],b=inA[V[e]];if(!a&&!b)continue;if(a&&b&&owner[U[e]]>=0&&owner[U[e]]==owner[V[e]])continue;
    if(a!=b&&idx<0){puts("bad");exit(3);} int x=a?node[U[e]]:port,y=b?node[V[e]]:port;ed.push_back(e);en.push_back({x,y});}
  int M=ed.size();
  // order edges so that groups close early (greedy)
  {vector<int> ord;vector<char> us(M,0);vector<int> cnt(groups,0);for(auto&p:en){cnt[grp[p[0]]]++;cnt[grp[p[1]]]++;}
   while((int)ord.size()<M){int g=-1;for(int i=0;i<groups;i++)if(cnt[i]>0&&(g<0||cnt[i]<cnt[g]))g=i;
     for(int j=0;j<M;j++)if(!us[j]&&(grp[en[j][0]]==g||grp[en[j][1]]==g)){us[j]=1;ord.push_back(j);cnt[grp[en[j][0]]]--;cnt[grp[en[j][1]]]--;}}
   vector<int> e2;vector<array<int,2>> n2;for(int j:ord){e2.push_back(ed[j]);n2.push_back(en[j]);}ed=e2;en=n2;}
  vector<vector<int>> closes(M);{vector<int> last(groups,-1);for(int j=0;j<M;j++){last[grp[en[j][0]]]=j;last[grp[en[j][1]]]=j;}for(int g=0;g<groups;g++)closes[last[g]].push_back(g);}
  // cut masks: subsets of nodes, last node fixed on side 0
  int NS=1<<(N-1);vector<unsigned> cutE(NS);
  vector<vector<signed char>> pat(kids.size(),vector<signed char>(NS)); // -1 trivial, else index of split terminal
  for(int S=0;S<NS;S++){unsigned w=0;for(int j=0;j<M;j++)if(((S>>en[j][0])^(S>>en[j][1]))&1)w|=1u<<j;cutE[S]=w;
    for(size_t q=0;q<kids.size();q++){int b[3],s=0;for(int j=0;j<3;j++)s+=b[j]=(S>>term[q][j])&1;int r=-1;if(s==1)for(int j=0;j<3;j++)if(b[j])r=j;if(s==2)for(int j=0;j<3;j++)if(!b[j])r=j;pat[q][S]=r;}}
  // port-boundary info
  A3 bj={-1,-1,-1};A3 bn={-1,-1,-1};if(idx>=0)for(int j=0;j<M;j++)for(int q=0;q<3;q++)if(ed[j]==bd[idx][q]){bj[q]=j;bn[q]=en[j][0]==port?en[j][1]:en[j][0];}
  unsigned bmask=0;if(idx>=0)for(int q=0;q<3;q++)bmask|=1u<<bj[q];
  map<array<int,6>,int> res;int best=1<<29;
  vector<int> t(M,0);vector<int> deg(groups,0);
  // order cuts by size of edge support (small cuts fail first)
  vector<int> os;for(int S=1;S<NS;S++)os.push_back(S);sort(os.begin(),os.end(),[&](int a,int b){return __builtin_popcount(cutE[a])<__builtin_popcount(cutE[b]);});
  vector<int> cv(NS);
  vector<vector<unsigned>> doneAt(M);for(int S:os){bool tr=true;for(size_t q=0;q<kids.size();q++)if(pat[q][S]>=0)tr=false;if(tr&&cutE[S])doneAt[31-__builtin_clz(cutE[S])].push_back(cutE[S]);}
  // valid cap for a set: target - (arms outside or on the boundary cost >= 2c each); suffix bound: unassigned arms cost >= 2c
  int cap=target;if(idx>=0)for(int e=0;e<m;e++)if(Ar[e]&&!(inA[U[e]]&&inA[V[e]]))cap-=2*C[e];
  vector<int> suf(M+1,0);for(int j=M-1;j>=0;j--){int e=ed[j];suf[j]=suf[j+1]+((Ar[e]&&!(idx>=0&&(bmask>>j&1)))?2*C[e]:0);}
  vector<int> kmin(kids.size(),1<<29);int kall=0;for(size_t q=0;q<kids.size();q++){for(auto&v:tab[kids[q]])for(auto&y:v)kmin[q]=min(kmin[q],y.cost);kall+=kmin[q];}
  function<void(int,int)> rec=[&](int j,int cost){
    if(cost+suf[j]+kall>=(idx<0?min(best,cap):cap))return;
    if(j==M){
      // kid states
      vector<const vector<Ty>*> L;for(size_t q=0;q<kids.size();q++){int s[3];for(int r=0;r<3;r++){int e=bd[kids[q]][r];int k=find(ed.begin(),ed.end(),e)-ed.begin();s[r]=t[k];}
        L.push_back(&tab[kids[q]][enc(s[0],s[1],s[2])]);if(L.back()->empty())return;}
      for(int S:os){int w=0;unsigned x=cutE[S];while(x){int b=__builtin_ctz(x);x&=x-1;w+=t[b];}cv[S]=w;
        if(w<4){bool tr=true;for(size_t q=0;q<kids.size();q++)if(pat[q][S]>=0)tr=false;if(tr)return;}}
      vector<int> ch(kids.size(),0);
      while(true){int cc=cost;for(size_t q=0;q<kids.size();q++)cc+=(*L[q])[ch[q]].cost;
        bool ok=cc<(idx<0?min(best,cap):cap);
        if(ok)for(int S:os){int w=cv[S];if(w>=4)continue;for(size_t q=0;q<kids.size();q++)if(pat[q][S]>=0)w+=(*L[q])[ch[q]].k[pat[q][S]];if(w<4){ok=false;break;}}
        if(ok){nvalid++;if(idx<0){if(dumpf){vector<int> z(m,-1);for(int i=0;i<M;i++)z[ed[i]]=load(ed[i],t[i]);z.erase(remove(z.begin(),z.end(),-1),z.end());auto it=rows.find(z);if(it==rows.end()||it->second>cc)rows[z]=cc;}else best=min(best,cc);}
          else{A3 k={4,4,4};// port is last node => side 0; S ranges over subsets of A'
            for(int S=1;S<NS;S++){int b0=(S>>bn[0])&1,b1=(S>>bn[1])&1,b2=(S>>bn[2])&1;int s=b0+b1+b2;if(s==0||s==3)continue;int r=s==1?(b0?0:b1?1:2):(!b0?0:!b1?1:2);
              int w=cv[S];for(int q=0;q<3;q++)if((S>>bn[q])&1)w-=t[bj[q]];for(size_t q=0;q<kids.size();q++)if(pat[q][S]>=0)w+=(*L[q])[ch[q]].k[pat[q][S]];k[r]=min(k[r],w);}
            array<int,6> key={t[bj[0]],t[bj[1]],t[bj[2]],k[0],k[1],k[2]};auto it=res.find(key);if(it==res.end()||it->second>cc)res[key]=cc;}}
        size_t q=0;while(q<kids.size()&&++ch[q]==(int)L[q]->size())ch[q++]=0;if(q==kids.size())break;}
      return;}
    int a=grp[en[j][0]],b=grp[en[j][1]];int e=ed[j];bool isb=idx>=0&&(bmask>>j&1);
    for(int x=(!isb&&C[e]==0&&!(idx<0&&dumpf))?3:0;x<=4;x++){t[j]=x; // zero-cost non-boundary edges: {3,4} w.l.o.g.
      deg[a]+=x;deg[b]+=x;bool ok=true;for(int g:closes[j])if(deg[g]%2||deg[g]<4)ok=false;
      if(ok)for(unsigned y0:doneAt[j]){int w=0;for(unsigned y=y0;y;y&=y-1)w+=t[__builtin_ctz(y)];if(w<4){ok=false;break;}}
      if(ok)rec(j+1,cost+(isb?0:C[e]*load(e,x)));deg[a]-=x;deg[b]-=x;}
    t[j]=0;};
  rec(0,0);
  if(idx>=0&&tabf&&idx==0){for(auto&p:res){for(int a:p.first)fprintf(tabf,"%d ",a);fprintf(tabf,"%d\n",p.second);}fclose(tabf);tabf=nullptr;}
  if(idx<0){if(dumpf){for(auto&p:rows){for(int a:p.first)fprintf(dumpf,"%d ",a);fprintf(dumpf,"%d\n",p.second);}fclose(dumpf);}return best;}
  int mn=1<<29;size_t tot=0;
  for(auto&p:res){auto&k=p.first;bool dom=false;for(auto&q:res){auto&l=q.first;if(&p==&q||l[0]!=k[0]||l[1]!=k[1]||l[2]!=k[2])continue;
      if(l[3]>=k[3]&&l[4]>=k[4]&&l[5]>=k[5]&&q.second<=p.second){dom=true;break;}}
    mn=min(mn,p.second);if(!dom){tab[idx][enc(k[0],k[1],k[2])].push_back({{k[3],k[4],k[5]},p.second});tot++;}}
  printf("set %d size %zu level-edges %d nodes %d types %zu pareto %zu min-internal %d\n",idx,sets[idx].size(),M,N,res.size(),tot,mn);fflush(stdout);return mn;}
int main(int argc,char**argv){if(argc>1&&atoi(argv[1])>0)target=atoi(argv[1]);if(argc>3)tabf=fopen(argv[3],"w");if(argc>2&&argv[2][0]!='-')dumpf=fopen(argv[2],"w");if(scanf("%d %d",&n,&m)!=2)return 1;U.resize(m);V=U;Ar=U;C=U;for(int i=0;i<m;i++)if(scanf("%d %d %d %d",&U[i],&V[i],&Ar[i],&C[i])!=4)return 1;
  int k;if(scanf("%d",&k)!=1)return 1;sets.resize(k);for(auto&s:sets){int z;if(scanf("%d",&z)!=1)return 1;s.resize(z);for(int&v:s)if(scanf("%d",&v)!=1)return 1;}
  tab.resize(k);vector<vector<char>> in(k+1,vector<char>(n,0));for(int i=0;i<k;i++)for(int v:sets[i])in[i][v]=1;in[k].assign(n,1);
  for(int i=0;i<k;i++){vector<int>b;for(int e=0;e<m;e++)if(in[i][U[e]]!=in[i][V[e]])b.push_back(e);if(b.size()!=3){puts("not a 3-cut");return 2;}bd.push_back({b[0],b[1],b[2]});}
  auto kidsof=[&](int i){vector<int>r;for(int a=0;a<k;a++)if(a!=i){bool sub=true;for(int v:sets[a])if(!in[i][v])sub=false;if(!sub||(i<k&&sets[a].size()>=sets[i].size()))continue;
      bool mx=true;for(int b=0;b<k;b++)if(b!=a&&b!=i&&sets[b].size()>sets[a].size()&&in[b][sets[a][0]]&&(i==k||(sets[b].size()<sets[i].size()&&in[i][sets[b][0]])))mx=false;if(mx)r.push_back(a);}return r;};
  for(int i=0;i<k;i++)process(i,in[i],kidsof(i));
  int b=process(-1,in[k],kidsof(k));if(b>=target)printf("OK: no long column has c.l < %d (valid combos %lld)\n",target,nvalid);else printf("MIN c.l = %d  (valid combos %lld)\n",b,nvalid);}
