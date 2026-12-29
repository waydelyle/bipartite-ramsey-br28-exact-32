// Cayley incidence search. Group elements x^i y^j with x^m=1, y^k=x^b, yx=x^a y.
#include <bit>
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
#include <numeric>
using namespace std;
using U=unsigned long long;
int n,t,d,m,k,a,b,prod[61][61],inv[61],S[61],tested;
U R[61];
bool hole(int i,int need,U covered){
 if(popcount(covered)>n-t)return false;
 if(!need)return true;
 for(;i<=n-need;i++)if(hole(i+1,need-1,covered|R[i]))return true;
 return false;
}
bool build(int pos,int lo,U diff){
 if(pos==d){
  // Sliding the seed by a group element gives an equivalent family. Skip
  // any set with a lexicographically earlier translated representation.
  for(int u=1;u<d;u++){
   int h[61];for(int i=0;i<d;i++)h[i]=prod[inv[S[u]]][S[i]];
   sort(h,h+d);if(lexicographical_compare(h,h+d,S,S+d))return false;
  }
  tested++;
  for(int i=0;i<n;i++){
   R[i]=0;for(int j=0;j<d;j++)R[i]|=1ULL<<prod[i][S[j]];
  }
  // Translate any proposed hole so that one of its rows is the identity.
  if(hole(1,t-1,R[0]))return false;
  cout<<" HIT m="<<m<<" k="<<k<<" a="<<a<<" b="<<b<<" S";
  for(int i=0;i<d;i++)cout<<" "<<S[i];
  ofstream out("w"+to_string(t)+"_"+to_string(n)+".txt");
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)out<<((R[i]>>j)&1);out<<'\n';}
  return true;
 }
 for(int s=lo;s<=n-d+pos;s++){
  U used=diff;bool ok=true;
  for(int j=0;j<pos;j++){
   int z=prod[s][inv[S[j]]];U p=1ULL<<z,q=1ULL<<inv[z];
   if(p==q || (used&(p|q))){ok=false;break;}
   used|=p|q;
  }
  S[pos]=s;
  if(ok&&build(pos+1,s+1,used))return true;
 }
 return false;
}
bool run(){
 for(m=n;m>=2;m--)if(n%m==0){
  k=n/m;
  for(a=1;a<m;a++){
   int ak=1;for(int j=0;j<k;j++)ak=ak*a%m;
   if(ak!=1)continue;
   for(b=0;b<(k==1?1:m);b++){
    if((a-1)*b%m)continue;
    for(int i=0;i<n;i++){
     int f=1;for(int j=0;j<i/m;j++)f=f*a%m;
     for(int j=0;j<n;j++){
      int l=i/m+j/m;
      prod[i][j]=l%k*m+(i%m+f*(j%m)+l/k*b)%m;
      if(!prod[i][j])inv[i]=j;
     }
    }
    if(build(1,1,0))return true;
   }
  }
 }
 return false;
}
int main(int argc,char**argv){
 if(argc!=4)return 2;
 n=stoi(argv[1]);t=stoi(argv[2]);d=stoi(argv[3]);
 if(n>60||t<2||t>n||d<2||d>n)return 2;
 cout<<"N="<<n<<" t="<<t<<" d="<<d;
 bool success=run(); if(!success)cout<<" MISS";
 cout<<" tested="<<tested<<endl;
}
