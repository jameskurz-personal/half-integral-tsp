// Certificate checker, written from the definition of a node law. In Z and T laws no vertex other than the root may be in the empty state.
// stdin: "G <g6>" lines, then certificate lines "<r> <qlabel> <x> <y> <colour string> <dset string>", "F ..." lines are IGNORED (missing cases are found here).
// A certificate = three equally likely outcomes k over colour pairs {0,1},{0,2},{1,2}: edge multiplicity 1 if its colour is in the pair, 2 if its dset char is k.
// The root law label in the file is NOT trusted: the realised root law is classified here. usage: check_certificates <laws: ZT|ZOT> <uncovered-file> <brute modulus> [<accepted-file>]
// Every graph that is read contributes each (root, root law) either to the count of covered cases or to <uncovered-file>. A graph that never appears on
// stdin cannot be noticed here, so the driver compares the "G" lines with the list of atoms. <accepted-file> lists the covered cases; the driver uses it for retries.
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <algorithm>
using namespace std; typedef uint32_t u32;
#ifndef NMAX
#define NMAX 16
#endif
static const int NM=NMAX; static int n,m; static int eu[2*NM],ev[2*NM],inc[NM][4]; static char g6[64]; static long line=0;
static void die(const char*w){printf("REJECT %s line %ld graph %s\n",w,line,g6);exit(1);}
static int lawid[4096]; // key: sorted triple of 4-bit states
static int key(int a,int b,int c){if(a>b)swap(a,b);if(b>c)swap(b,c);if(a>b)swap(a,b);return a<<8|b<<4|c;}
static void laws(){ memset(lawid,-1,sizeof lawid);
  for(int p=0;p<3;p++){int B=1|1<<(p+1); lawid[key(15,B,15^B)]=p; lawid[key(0,B,B)]=3+2*p; lawid[key(0,15^B,15^B)]=4+2*p;}
  for(int t=0;t<4;t++){int w[3],k=0;for(int x=0;x<4;x++)for(int y=x+1;y<4;y++)if(x!=t&&y!=t)w[k++]=1<<x|1<<y; lawid[key(w[0],w[1],w[2])]=9+t;} }
struct Cert{unsigned char ok[NM];};
static vector<Cert> C[NM][13]; static bool want[13]; static long nG,nC,nCase,nUnc,nSpec[14],nLab,nBrute,brute; static FILE*fu,*accepted;
static const char*QN[13]={"Z0","Z1","Z2","O00","O01","O10","O11","O20","O21","T111","T100","T010","T001"};
static void flush(){ if(!n)return; for(int r=0;r<n;r++)for(int q=0;q<13;q++){ if(!want[q]){C[r][q].clear();continue;} vector<Cert>&V=C[r][q]; bool good=!V.empty();
    int sp[NM],k=0; if(good){ for(int v=0;v<n;v++)if(v!=r){bool all=true;for(auto&c:V)if(c.ok[v]!=7)all=false;if(!all)sp[k++]=v;}
      if(k>13)die("too many special vertices"); long N=1;for(int i=0;i<k;i++)N*=3;
      // Search for a marking rejecting all certificates. For each
      // as-yet unrefuted certificate choose a vertex and a rejecting marking.
      // Already refuted certificates impose no further restrictions.
      int ass[NM]; fill(ass,ass+n,-1);
      auto rejects=[&](auto&& self,int t)->bool{
        if(t==(int)V.size())return true;
        for(int i=0;i<k;i++){int v=sp[i];if(ass[v]>=0&&!(V[t].ok[v]>>ass[v]&1))return self(self,t+1);}
        for(int i=0;i<k;i++){int v=sp[i];if(ass[v]<0){
          for(int p=0;p<3;p++)if(!(V[t].ok[v]>>p&1)){
            ass[v]=p;bool f=self(self,t+1);ass[v]=-1;if(f)return true;
          }
        }}
        return false;
      };
      good=!rejects(rejects,0);
      if(brute&&(nCase%brute)==0){ // audit: literally every marking of every vertex != r
        nBrute++; int vs[NM],kk=0;for(int v=0;v<n;v++)if(v!=r)vs[kk++]=v; long M=1;for(int i=0;i<kk;i++)M*=3; bool g2=true; int mu[NM]={0};
        for(long x=0;x<M&&g2;x++){bool any=false;for(auto&c:V){bool f=true;for(int i=0;i<kk;i++)if(!(c.ok[vs[i]]>>mu[i]&1)){f=false;break;}if(f){any=true;break;}} if(!any)g2=false; int j=0;while(j<kk&&++mu[j]==3)mu[j++]=0;}
        if(g2!=good)die("brute force disagrees with special-vertex logic"); } }
    if(good){nCase++;nSpec[k]++;if(accepted&&fprintf(accepted,"%s %d %s\n",g6,r,QN[q])<0)die("write accepted");} else {nUnc++;if(fprintf(fu,"%s %d %s\n",g6,r,QN[q])<0)die("write uncovered");}
    V.clear(); } }
static char buf[1024];
int main(int ac,char**av){ if(ac!=4&&ac!=5){fprintf(stderr,"usage: check_certificates laws uncovered-file modulus [accepted-file]\n");return 2;} laws(); for(int q=0;q<13;q++)want[q]=strchr(av[1],q<3?'Z':q<9?'O':'T')!=0; fu=fopen(av[2],"w"); if(!fu)die("uncovered file"); if(ac==5){accepted=fopen(av[4],"w");if(!accepted)die("accepted file");} brute=atol(av[3]); setvbuf(stdin,0,_IOFBF,1<<20);
  while(fgets(buf,sizeof buf,stdin)){ line++; size_t L=strcspn(buf,"\r\n"); if(buf[L]==0&&L+1<sizeof buf&&!feof(stdin))die("long line"); buf[L]=0;
    if(buf[0]=='F')continue;
    if(buf[0]=='G'){ flush(); nG++; strcpy(g6,buf+2); n=g6[0]-63; if(n<5||n>NM)die("n"); if(strlen(g6)!=(size_t)(1+(n*(n-1)/2+5)/6))die("g6"); m=0; int d[NM]={0},i=0;
      for(int v=1;v<n;v++)for(int u=0;u<v;u++,i++)if((g6[1+i/6]-63)>>(5-i%6)&1){ if(d[u]>3||d[v]>3)die("deg"); eu[m]=u;ev[m]=v;inc[u][d[u]++]=m;inc[v][d[v]++]=m;m++; }
      for(int v=0;v<n;v++)if(d[v]!=4)die("deg"); if(m!=2*n)die("m"); continue; }
    if(!n)die("no graph"); int r,ql,x,y; char co[80],ds[80]; char extra; if(sscanf(buf,"%d %d %d %d %79s %79s %c",&r,&ql,&x,&y,co,ds,&extra)!=6)die("fields");
    if(r<0||r>=n||(int)strlen(co)!=m||(int)strlen(ds)!=m)die("shape"); nC++;
    int odd[NM][3]; memset(odd,0,sizeof odd); bool O=false; int st[3]; int load[2*NM]; memset(load,0,sizeof load);
    for(int k=0;k<3;k++){ int c1=k==2?1:0,c2=k==0?1:2; int mult[2*NM]; u32 nb[NM]; memset(nb,0,sizeof nb);
      for(int e=0;e<m;e++){ int c=co[e]-'0'; if(c<0||c>3)die("colour"); if(ds[e]!='-')die("doubling");if(ds[e]!='-'&&(ds[e]<'0'||ds[e]>'2'))die("dset"); bool j=c==c1||c==c2, dd=ds[e]=='0'+k; if(j&&dd)die("J meets D");
        mult[e]=j?1:dd?2:0; load[e]+=mult[e]; bool atr=eu[e]==r||ev[e]==r; if(dd&&atr)die("D at root"); if(mult[e]&&!atr){nb[eu[e]]|=1u<<ev[e];nb[ev[e]]|=1u<<eu[e];} }
      for(int v=0;v<n;v++){ int w=0; for(int i=0;i<4;i++)w|=(mult[inc[v][i]]&1)<<i; int pc=__builtin_popcount(w); if(pc&1)die("odd degree"); if(v==r){st[k]=w;continue;} if(!w)O=true;
        for(int p=0;p<3;p++){int blk=1|1<<(p+1); odd[v][p]+=__builtin_popcount(w&blk)&1;} }
      u32 all=((1u<<n)-1)&~(1u<<r),seen=all&-all,fr=seen; while(fr){int v=__builtin_ctz(fr);fr&=fr-1;u32 nw=nb[v]&~seen;seen|=nw;fr|=nw;} if(seen!=all)die("disconnected"); }
    for(int e=0;e<m;e++)if(load[e]>2)die("load > 2/3");
    int q=lawid[key(st[0],st[1],st[2])]; if(q<0)die("root law not one of the 13"); if(q!=ql)nLab++;
    if(O&&(q<3||q>8))die("O state under a Z or T law");
    Cert c; memset(&c,0,sizeof c); for(int v=0;v<n;v++)if(v!=r){int mx=max(odd[v][0],max(odd[v][1],odd[v][2]));if(mx<=2)for(int p=0;p<3;p++)if(odd[v][p]==2)c.ok[v]|=1<<p;} C[r][q].push_back(c); }
  if(ferror(stdin))die("read error"); flush(); printf("check_certificates laws %s graphs %ld certs %ld cases_covered %ld uncovered %ld label_mismatch %ld brute_audited %ld special_hist",av[1],nG,nC,nCase,nUnc,nLab,nBrute); for(int i=0;i<14;i++)printf(" %ld",nSpec[i]); printf("\n"); if(ferror(fu)||fclose(fu))die("close uncovered"); if(accepted&&(ferror(accepted)||fclose(accepted)))die("close accepted"); if(fflush(stdout))return 1; }
