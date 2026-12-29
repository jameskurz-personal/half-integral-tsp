// Search for certificates with two lifted vertices, for requested cases only. usage: generate_two_lift seed failfile < requested-keys > certificates.
// Input lines "g6 r qname". A search tool, not trusted. A case that is not solved goes to failfile ONLY and leaves no trace in the output stream.
// Output: "G g6" then lines "r q v0 p colours dsets"  (v0=-1: no lift; spare colour = 3; dset '-' or k in 0,1,2 for pairs 01,02,12)
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <iostream>
#include <algorithm>
#include <cstdint>
using namespace std;
static uint64_t S0;static inline uint64_t rnd(){S0^=S0<<13;S0^=S0>>7;S0^=S0<<17;return S0;}
static int n,m,EU[64],EV[64],inc[32][4];
static const char*QN[13]={"Z0","Z1","Z2","O00","O01","O10","O11","O20","O21","T111","T100","T010","T001"}; // T omitting port 0,1,2,3
static int nc,cls[64],dom[64],val[64];static unsigned long long adjc[64];static long nodes,NL;
static bool dfs(int left){ if(!left)return true; if(++nodes>NL)return false; int b=-1,bs=9;unsigned r=rnd()&1023;
  for(int k=0;k<nc;k++){int i=(k+r)%nc;if(val[i]<0){int s=__builtin_popcount(dom[i]);if(s<bs){bs=s;b=i;if(s<=1)break;}}}
  if(bs==0)return false; int o=rnd()&3;
  for(int k=0;k<4;k++){int c=(k+o)&3;if(!(dom[b]>>c&1))continue;val[b]=c;unsigned long long ch=0,A=adjc[b];bool ok=true;
    while(A){int j=__builtin_ctzll(A);A&=A-1;if(val[j]<0&&(dom[j]>>c&1)){dom[j]&=~(1<<c);ch|=1ull<<j;if(!dom[j])ok=false;}}
    if(ok&&dfs(left-1))return true; while(ch){int j=__builtin_ctzll(ch);ch&=ch-1;dom[j]|=1<<c;} val[b]=-1; if(nodes>NL)return false;}
  return false;}
static bool prep(int nl,const int*lv,const int*lp){ // build classes
  int p[64];for(int e=0;e<m;e++)p[e]=e;auto f=[&](int x){while(p[x]!=x)x=p[x];return x;};
  for(int i=0;i<nl;i++){int*I=inc[lv[i]];int a=0,b=1+lp[i],c=-1,d=-1;for(int k=1;k<4;k++)if(k!=b){if(c<0)c=k;else d=k;}p[f(I[a])]=f(I[b]);p[f(I[c])]=f(I[d]);}
  int id[64];memset(id,-1,sizeof id);nc=0;for(int e=0;e<m;e++){int r=f(e);if(id[r]<0)id[r]=nc++;cls[e]=id[r];}
  memset(adjc,0,sizeof adjc);
  for(int v=0;v<n;v++){int L=-1;for(int i=0;i<nl;i++)if(lv[i]==v)L=i;
    for(int a=0;a<4;a++)for(int b=a+1;b<4;b++){if(L>=0&&((a==0&&b==1+lp[L])||(a!=0&&b!=1+lp[L]&&a!=1+lp[L])))continue;int x=cls[inc[v][a]],y=cls[inc[v][b]];if(x==y)return false;adjc[x]|=1ull<<y;adjc[y]|=1ull<<x;}}
  return true;}
static int col[64];
static bool colour(){for(int t=0;t<4;t++){for(int i=0;i<nc;i++){dom[i]=15;val[i]=-1;}nodes=0;NL=400;if(dfs(nc)){for(int e=0;e<m;e++)col[e]=val[cls[e]];return true;}if(nodes<=NL)return false;}return false;}
static char cs[65],ds[65];
static bool conn(int s,int r){ // spare s, root r. fills cs, ds
  int mp[4],k=0;for(int c=0;c<4;c++)if(c!=s)mp[c]=k++;mp[s]=3;static const int P[3][2]={{0,1},{0,2},{1,2}};
  int lab[3][32],cnt[3];int sp[64],ns=0;for(int e=0;e<m;e++){cs[e]='0'+mp[col[e]];ds[e]='-';if(col[e]==s&&EU[e]!=r&&EV[e]!=r)sp[ns++]=e;}cs[m]=ds[m]=0;
  for(int q=0;q<3;q++){int*L=lab[q];for(int v=0;v<n;v++)L[v]=v;cnt[q]=n-1;
    for(int e=0;e<m;e++){int c=cs[e]-'0';if((c==P[q][0]||c==P[q][1])&&EU[e]!=r&&EV[e]!=r){int a=L[EU[e]],b=L[EV[e]];if(a!=b){cnt[q]--;for(int v=0;v<n;v++)if(L[v]==b)L[v]=a;}}}}
  int need=cnt[0]+cnt[1]+cnt[2]-3;if(need==0)return true;if(need>ns)return false;
  static const int PM[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
  for(int t=0;t<12;t++){int w=t<6?t:rnd()%6;int M[3][32],c[3]={cnt[0],cnt[1],cnt[2]};memcpy(M,lab,sizeof M);char d[65];memset(d,'-',m);d[m]=0;for(int i=ns-1;i>0;i--)swap(sp[i],sp[rnd()%(i+1)]);
    for(int z=0;z<3;z++){int q=PM[w][z];for(int i=0;i<ns&&c[q]>1;i++){int e=sp[i];if(d[e]!='-')continue;int a=M[q][EU[e]],b=M[q][EV[e]];if(a!=b){c[q]--;d[e]='0'+q;for(int v=0;v<n;v++)if(M[q][v]==b)M[q][v]=a;}}}
    if(c[0]==1&&c[1]==1&&c[2]==1){memcpy(ds,d,m+1);return true;}}
  return false;}
struct Ct{char c[65],d[65];};
static unsigned char got[32][13][33];static vector<Ct> store;static int idx[32][13][33][3];static bool done_[32][13];static int ndone;
static void put(int r,int q,int v0,int p){if(done_[r][q])return;int sl=v0<0?32:v0;if(got[r][q][sl]>>p&1)return;Ct x;strcpy(x.c,cs);strcpy(x.d,ds);idx[r][q][sl][p]=store.size();store.push_back(x);got[r][q][sl]|=1<<p;
  if(v0<0||__builtin_popcount(got[r][q][sl])>=2){done_[r][q]=true;ndone++;for(int j=0;j<3;j++)if(got[r][q][sl]>>j&1){Ct&y=store[idx[r][q][sl][j]];printf("%d %d %d %d %s %s\n",r,q,v0,v0<0?0:j,y.c,y.d);}}}
static void tryT(int v0,int p,unsigned liftcols){for(int s=0;s<4;s++){if(liftcols>>s&1)continue;for(int e=0;e<m;e++)if(col[e]==s)for(int z=0;z<2;z++){int r=z?EV[e]:EU[e];if(r==v0)continue;int t=0;while(inc[r][t]!=e)t++;int q=9+t;if(done_[r][q])continue;if(v0>=0&&(got[r][q][v0]>>p&1))continue;if(conn(s,r))put(r,q,v0,p);}}}
static void tryR(int r,int p,int v0,int p0){ // root r lifted along p
  int*I=inc[r];int x=col[I[0]];int o=1;while(o==1+p)o++;int y=col[I[o]];unsigned lc=0;if(v0>=0)for(int k=0;k<4;k++)lc|=1u<<col[inc[v0][k]];
  for(int s=0;s<4;s++){if(lc>>s&1)continue;int q=s==x?3+2*p+1:s==y?3+2*p:p;if(done_[r][q])continue;if(v0>=0&&(got[r][q][v0]>>p0&1))continue;if(conn(s,r))put(r,q,v0,p0);}}
// TWO-LIFT fallback: stdin lines "g6 r qname"; finds a pair (a,b) and certificates for enough of the 9 lift combinations to avoid every marking. usage: generate_two_lift seed failfile
int main(int ac,char**av){if(ac!=3){fprintf(stderr,"usage: generate_two_lift seed failfile\n");return 2;}S0=atoll(av[1])*0x9E3779B97F4A7C15ull+88172645463325252ull;FILE*ff=fopen(av[2],"w");if(!ff){perror(av[2]);return 2;}string g,qn;int r;long NG=0,NF=0;
  while(cin>>g>>r>>qn){NG++;int q=0;while(q<13&&qn!=QN[q])q++;if(q==13){fprintf(stderr,"bad root law %s\n",qn.c_str());return 2;}n=g[0]-63;m=0;int dg[32]={0};for(int v=1,i=0;v<n;v++)for(int u=0;u<v;u++,i++)if(((g[1+i/6]-63)>>(5-i%6))&1){EU[m]=u;EV[m]=v;inc[u][dg[u]++]=m;inc[v][dg[v]++]=m;m++;}
    bool ok=false;
    for(int tr=0;tr<600&&!ok;tr++){int a=rnd()%n,b=rnd()%n;if(a==r||b==r||a==b)continue;Ct C[9];int have=0;
      for(int k=0;k<9;k++){int pa=k/3,pb=k%3;int lv[3]={a,b,r},lp[3]={pa,pb,q<3?q:(q-3)/2};int nl=q<9?3:2;if(!prep(nl,lv,lp))continue;
        for(int t=0;t<15&&!(have>>k&1);t++){if(!colour())break;unsigned lc=0;for(int z=0;z<4;z++)lc|=1u<<col[inc[a][z]]|1u<<col[inc[b][z]];
          for(int s=0;s<4;s++){if(lc>>s&1)continue;if(q<9){int p=lp[2];int o=1;while(o==1+p)o++;int x=col[inc[r][0]],y=col[inc[r][o]];int qq=s==x?4+2*p:s==y?3+2*p:p;if(qq!=q)continue;}else if(col[inc[r][q-9]]!=s)continue;
            if(conn(s,r)){strcpy(C[k].c,cs);strcpy(C[k].d,ds);have|=1<<k;break;}}}}
      ok=true;for(int x=0;x<3&&ok;x++)for(int y=0;y<3&&ok;y++){bool f=false;for(int k=0;k<9;k++)if((have>>k&1)&&k/3!=x&&k%3!=y)f=true;if(!f)ok=false;}
      if(ok){printf("G %s\n",g.c_str());for(int k=0;k<9;k++)if(have>>k&1)printf("%d %d 0 0 %s %s\n",r,q,C[k].c,C[k].d);}}
    if(!ok){NF++;fprintf(ff,"%s %d %s\n",g.c_str(),r,qn.c_str());}}
  if(ferror(ff)||fclose(ff)||fflush(stdout)||ferror(stdout)){fprintf(stderr,"write error\n");return 2;}fprintf(stderr,"two-lift fallback cases %ld still uncovered %ld\n",NG,NF);}
