#include <cstdlib>
#include <iostream>
#include <set>
#include <string>
using namespace std;
int n,a[40],q; long long total;
set<string> seen;
void rec(int i,int p){
 if(i>n){
  if(n%p || (q==3 && abs(a[1]+a[n]-2)>1)) return;
  total+=p; string key;
  for(int d=1;d<=n/2;d++){
   int s=0, t=0;
   for(int j=1;j<=n;j++){
    int z=abs(a[j]-a[(j+d-1)%n+1]);
    s+=z;if(!z)t++;
   }
   key+=char(s+48); if(d==3)key+=char(t+48);
  }
  if(seen.insert(key).second){
    for(int j=1;j<=n;j++)cout<<a[j];
    for(char c:key)cout<<' '<<int(c-48);
    cout<<'\n';
  }
  return;
 }
 int b=a[i-p];
 for(int j=b;j<q;j++){
  if(i>1&&q==3&&abs(j+a[i-1]-2)>1)continue;
  a[i]=j;rec(i+1,j==b?p:i);
 }
}
int main(int argc,char**argv){if(argc!=3)return 2; n=atoi(argv[1]);q=atoi(argv[2]);if(n<4||n>20||q<2||q>3)return 2;rec(1,1);cout<<"total "<<total<<"\n";}
