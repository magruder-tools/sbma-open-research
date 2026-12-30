// Bound overlap of two integer change distributions using paired moment constraints.
// Only extrema of aggregate counts leave memory. No microdata or linkage keys supplied.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <vector>
using namespace std;
constexpr int k=13;
using z=array<int,k>;
struct Limits {
  z lo,hi;
  Limits(){lo.fill(10000);hi.fill(-10000);}
  void add(const z& a){
    for(int i=0;i<k;i++){lo[i]=min(lo[i],a[i]);hi[i]=max(hi[i],a[i]);}
  }
};
using table=map<int,Limits>;
using Hist=array<int,10>;
using HistSet=vector<Hist>;
void generate(HistSet& h,Hist v,int i,int n,int s,int q,int low){
  if(n<1 || n*q<s*s || (s-q)%2!=0 || s<n*low)return;
  if(n==1){if(q==s*s){v[i]=s;h.push_back(v);}return;}
  for(int a=max(low,-int(sqrt(q)));a*n<=s;a++){
    v[i]=a;
    generate(h,v,i+1,n-1,s-a,q-a*a,a);
  }
}
int N;
Hist p,m;
inline int sq(int x){return x*x;}
void link(int i,int minimum,int bits,int q,int l,int h,const z& old,table& results){
  if(i==N){
    if(q>=l && q<=h)results[q].add(old);
    return;
  }
  // The rearrangement inequalities bound remaining sum of squared differences.
  int small=q,big=q,t=i;
  for(int mask=bits;mask;mask&=mask-1){
    int v=m[__builtin_ctz(mask)];
    small+=sq(p[t]-v);
    big+=sq(p[N-1-(t-i)]-v);
    t++;
  }
  if(small>h || big<l)return;
  int last=numeric_limits<int>::min();
  for(int mask=bits;mask;mask&=mask-1){
    int pos=__builtin_ctz(mask);
    int a=p[i],b=m[pos];
    if(b<minimum || b==last)continue;
    last=b;
    int d=b-a;
    if(q+d*d>h)continue;
    z next=old;
    z add={d>0,d==0,d<0,d>=2,d<=-2,d>=3,b>0,a>0,b<0,a<0,b>0&&a<=0,a>0&&b<=0,a>0&&b>0};
    for(int j=0;j<k;j++)next[j]+=add[j];
    link(i+1,i+1<N&&a==p[i+1]?b:-100000,bits^(1<<pos),q+d*d,l,h,next,results);
  }
}
int main(){
  int ps,pq,ms,mq,low,high;
  while(cin>>N>>ps>>pq>>ms>>mq>>low>>high){
    if(N<1||N>10||abs(ps)>100||abs(ms)>100||pq<0||mq<0||pq>500||mq>500||low<0||low>high||high>2500)return 1;
    HistSet ph,mh;
    generate(ph,{},0,N,ps,pq,-1000);generate(mh,{},0,N,ms,mq,-1000);
    if(ph.empty() || mh.empty())return 2;
    table results;
    for(auto& a:ph) for(auto& b:mh){
      p=a;m=b;link(0,-1000,(1<<N)-1,0,low,high,{},results);
    }
    if(results.empty())return 3;
    for(auto& [q,v]:results){
      cout<<q;for(int j=0;j<k;j++)cout<<" "<<v.lo[j]<<" "<<v.hi[j];cout<<"\n";
    }
  }
}
