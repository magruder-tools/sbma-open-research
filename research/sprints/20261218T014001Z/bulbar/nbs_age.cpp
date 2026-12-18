// W08d. Exact upper tail over unknown age by Norris category tables.
// Hashizume et al. 2017, PMC5742386, Figures 3B/C and 4D/F.
// Method and assumptions in rank.md.
// Build with c++ -O2 -std=c++17 nbs_age.cpp -o nbs_age
#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
using namespace std;
using I=long long;
I C[112][112]{};
I choose(int n,int k){return k<0||n<k ? 0:C[n][k];}
const int N[4]={31,26,28,26},H[4]={2,1,2,7};
int a[4],b[4];
I largest=0,compatible=0,ordered=0,alltiers=0;
void test() {
  // Double average ranks for the 4 score bins are 47,112,162,208.
  // Nine in A and three in B give 195 above the rank-sum minimum.
  // Up to 3 B, or one C plus up to 1 B, or one D alone are as extreme.
  I p[4]={1,0,0,0}, g[4][4];
  for(int i=0;i<4;++i){
    for(int u=0;u<=3;++u) g[i][u]=choose(b[i],u)*choose(a[i],H[i]-u);
    for(int j=3;j>=0;--j){
      I v=0;
      for(int k=0;k<=j;++k) v+=p[k]*g[i][j-k];
      p[j]=v;
    }
  }
  if(!p[3])return;
  ++compatible;
  I mass=p[0]+p[1]+p[2]+p[3];
  array<pair<I,int>,4> bonus;
  for(int i=0;i<4;++i){
    int cap=N[i]-a[i]-b[i];
    I zerob=choose(a[i],H[i]-1);
    I oneb=b[i]*choose(a[i],H[i]-2);
    for(int j=0;j<4;++j) if(j!=i){
      oneb=oneb*g[j][0]+zerob*g[j][1];
      zerob*=g[j][0];
    }
    mass+=cap*zerob;
    bonus[i]={oneb,cap};
  }
  // Each C instead of D permits one B. Greedy assignment maximizes mass.
  auto original=bonus;
  I base=mass;
  sort(bonus.rbegin(),bonus.rend());
  int left=31;
  for(auto [value,cap]:bonus){
    int use=min(left,cap);
    mass+=value*use;
    left-=use;
  }
  largest=max(largest,mass);
  // Post hoc sensitivity restriction. Older bins have at least as many
  // low scores proportionally, first for A and for A + B.
  for(int i=1;i<4;++i) {
    if(a[i]*N[i-1]<a[i-1]*N[i])return;
    if((a[i]+b[i])*N[i-1]<(a[i-1]+b[i-1])*N[i])return;
  }
  ordered=max(ordered,mass);
  if(mass<=alltiers)return;
  // Then also for A + B + C, so D prevalence cannot rise with age.
  int d[4];
  auto cap=[&](int i){return original[i].second;};
  for(d[0]=0;d[0]<=min(15,cap(0));++d[0])
    for(d[1]=0;d[1]<=min({15-d[0],cap(1),d[0]*N[1]/N[0]});++d[1])
      for(d[2]=0;d[2]<=min({15-d[0]-d[1],cap(2),d[1]*N[2]/N[1]});++d[2]){
        d[3]=15-d[0]-d[1]-d[2];
        if(d[3]>cap(3)||d[3]*N[2]>d[2]*N[3])continue;
        I m=base;
        for(int i=0;i<4;++i)m+=original[i].first*(cap(i)-d[i]);
        alltiers=max(alltiers,m);
      }
}
void b_loop(int i,int left){
  if(i==3){
    if(left<0||left>N[i]-a[i])return;
    b[i]=left; test();return;
  }
  for(int u=0;u<=min(left,N[i]-a[i]);++u){
    b[i]=u; b_loop(i+1,left-u);
  }
}
void a_loop(int i,int left){
  if(i==3){
    if(left<0||left>N[i])return;
    a[i]=left; b_loop(0,19);return;
  }
  for(int u=0;u<=min(left,N[i]);++u){
    a[i]=u; a_loop(i+1,left-u);
  }
}
int main(){
  for(int i=0;i<=31;++i){
    C[i][0]=1;
    for(int k=1;k<=i;++k)C[i][k]=C[i-1][k-1]+C[i-1][k];
  }
  I den=1;
  for(int i=0;i<4;++i)den*=choose(N[i],H[i]);
  a_loop(0,46);
  cout<<"Compatible allocations of lower two bands: "<<compatible<<"\n";
  cout<<"Upper conditional tail: "<<largest<<"/"<<den<<" = "
      <<setprecision(10)<<double(largest)/den<<"\n";
  cout<<"Monotone across age at lower two cutoffs: "<<double(ordered)/den<<"\n";
  cout<<"Monotone across age at all three cutoffs: "<<double(alltiers)/den<<"\n";
}
