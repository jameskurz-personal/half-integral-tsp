// Atom filter. stdin: graph6 (one per line), arg1: n.
// For each graph checks from scratch: simple (g6), 4-regular, connected; min edge cut over all S with 2<=|S|<=n-2 (Gray code over subsets avoiding vertex n-1);
// counts automorphisms by backtracking and accumulates n!/|Aut| (labelled count). stdout: g6 of atoms (min nontrivial cut >= 6). stderr: totals.
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <cstdint>
typedef uint32_t u32; typedef unsigned __int128 u128;
static int n; static u32 adj[32];
static int ord_[32], par_[32]; static u32 early[32]; // early[k]: bitmask of positions j<k adjacent to ord[k]
static int im[32]; static uint64_t autc;
static void ext(int k,u32 used){
  if(k==n){autc++;return;}
  u32 req=0; for(u32 e=early[k];e;e&=e-1) req|=1u<<im[__builtin_ctz(e)];
  u32 cand = k? adj[im[par_[k]]]&~used : (1u<<n)-1;
  for(;cand;cand&=cand-1){int w=__builtin_ctz(cand); if((adj[w]&used)!=req) continue; im[k]=w; ext(k+1,used|1u<<w);}
}
static void bfsorder(){ int pos[32]; memset(pos,-1,sizeof pos); int c=0; ord_[c++]=0; pos[0]=0; 
  for(int h=0;h<c;h++) for(u32 a=adj[ord_[h]];a;a&=a-1){int w=__builtin_ctz(a); if(pos[w]<0){pos[w]=c;par_[c]=h;ord_[c++]=w;}}
  if(c!=n){fprintf(stderr,"DISCONNECTED\n");exit(2);}
  for(int k=0;k<n;k++){early[k]=0; for(u32 a=adj[ord_[k]];a;a&=a-1){int p=pos[__builtin_ctz(a)]; if(p<k) early[k]|=1u<<p;}}}
static int mincut(){ int best=99,cut=0,sz=0; u32 S=0; for(u32 i=1;i<(1u<<(n-1));i++){int v=__builtin_ctz(i); int in=__builtin_popcount(adj[v]&S); 
    if(S>>v&1){S&=~(1u<<v);sz--;cut-=4-2*in;} else {cut+=4-2*in;S|=1u<<v;sz++;}
    if(sz>=2&&sz<=n-2&&cut<best){best=cut;if(best<6)return best;}} return best;}
static void pr(const char*nm,u128 x){char b[64];int k=63;b[k]=0;do{b[--k]='0'+(int)(x%10);x/=10;}while(x);fprintf(stderr," %s %s",nm,b+k);}
int main(int c,char**a){ if(c!=2){fprintf(stderr,"usage: filter_atoms n\n");return 2;} n=atoi(a[1]); char s[256]; long q=0,at=0,non=0; u128 L=0,LA=0,fac=1; for(int i=2;i<=n;i++)fac*=i; uint64_t mx=0;
  while(fgets(s,sizeof s,stdin)){ s[strcspn(s,"\r\n")]=0; if(s[0]-63!=n||strlen(s)!=(size_t)(1+(n*(n-1)/2+5)/6)){fprintf(stderr,"bad g6 %s\n",s);return 2;}
    memset(adj,0,sizeof adj); int i=0; for(int v=1;v<n;v++)for(int u=0;u<v;u++,i++) if((s[1+i/6]-63)>>(5-i%6)&1){adj[u]|=1u<<v;adj[v]|=1u<<u;}
    for(int v=0;v<n;v++) if(__builtin_popcount(adj[v])!=4){fprintf(stderr,"not 4-regular %s\n",s);return 2;}
    bfsorder(); autc=0; ext(0,0); if(fac%autc){fprintf(stderr,"aut\n");return 2;} if(autc>mx)mx=autc; q++; L+=fac/autc;
    int m=mincut(); if(m>=6){at++;LA+=fac/autc;puts(s);} else if(m==4||m==2)non++; else {fprintf(stderr,"odd cut %d\n",m);return 2;} }
  fprintf(stderr,"n %d quartic %ld atoms %ld nonatoms %ld maxaut %llu",n,q,at,non,(unsigned long long)mx); pr("labelled_quartic",L); pr("labelled_atoms",LA); fputc('\n',stderr); return ferror(stdin)||fflush(stdout)||ferror(stdout)?2:0; }
