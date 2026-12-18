// Descriptive checks restricted to publicly sequenced, inbred laboratory mouse references.
#include <zlib.h>
#include <cassert>
#include <string>
#include <vector>
#include <array>
#include <fstream>
#include <sstream>
#include <iostream>
#include <map>
#include <algorithm>
#include <unordered_map>
#include <cstdint>
using namespace std;
using U=uint64_t;
#ifndef WINDOW
#define WINDOW 31
#endif
static_assert(WINDOW>15 && WINDOW<=31 && WINDOW%2==1);
constexpr int L=WINDOW,B=(L-1)/2;
const U ALL=(1ULL<<(2*L))-1,FL=ALL^(3ULL<<(2*B));
int skip=0,cap=100000;
int nt(char c){
 switch(c){case 'A': return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;}
 return 4;
}
struct Site {
 string c,g,seq,other;
 int p,r,a;
 array<int,2> hit={};
 bool good=true;
 Site(string c,int p,string r,string a,string g,string s):c(c),g(g),seq(s),p(p),r(nt(r[0])),a(nt(a[0])){}
};
vector<Site> sites;
unordered_map<U,int> index31;
const unsigned BN=1<<22;
array<uint8_t,BN> present;
unsigned hashkey(U k){return unsigned((k*0x9E3779B97F4A7C15ULL)>>42);}
void addkey(U v,int id){
 U key=v&FL;
 auto p=index31.emplace(key,id);
 if(!p.second){
  sites[abs(id)-1].good=false;
  sites[abs(p.first->second)-1].good=false;
 }
 present[hashkey(key)]=1;
}
void load(const char* fn){
 ifstream f(fn);assert(f);
 string c,r,a,g,s;
 int p;
 while(f>>c>>p>>r>>a>>g>>s){
  assert(s.size()==31 && s[15]==r[0]);
  s=s.substr(15-B,L);
  sites.emplace_back(c,p,r,a,g,s);
  U x=0,y=0;int id=sites.size();
  for(char ch:s){U b=nt(ch);assert(b<4);x=x*4+b;y=(y>>2)|((3-b)<<(2*L-2));}
  addkey(x,id);addkey(y,-id);
 }
 assert(sites.size()>100);
}
template<class F> void windows(const string& s,F f){
 U v=0;int run=0;
 for(int i=0;i<(int)s.size();i++){
  int b=nt(s[i]);
  if(b==4){v=0;run=0;continue;}
  v=(v*4+b)&ALL;
  if(++run<L)continue;
  U k=v&FL;
  if(!present[hashkey(k)])continue;
  auto it=index31.find(k);if(it==index31.end())continue;
  int id=abs(it->second)-1;
  if(!sites[id].good)continue;
  int base=(v>>(2*B))&3;
  f(id,i-B,it->second<0 ? 3-base:base);
 }
}
bool line(gzFile f,string& s){
 char buf[32768];
 if(!gzgets(f,buf,sizeof(buf)))return false;
 s=buf;
 if(s.empty()||s.back()!='\n')return false;
 s.pop_back();
 if(!s.empty()&&s.back()=='\r')s.pop_back();
 return true;
}
void filter(const char* path,int j){
 gzFile f=gzopen(path,"rb");assert(f);
 string s,seq,gene;
 auto flush=[&](){
  windows(seq,[&](int id,int i,int base){
   Site& p=sites[id];
   if(j==1&&!p.other.size())p.other=gene;
   const auto& target=j==0?p.g:p.other;
   if(target!=gene || base!=(j==0?p.r:p.a))p.good=false;
   else ++p.hit[j];
  });
  seq="";
 };
 int n=0;
 while(line(f,s)){
  if(s[0]=='>'){
   if(n++)flush();
   size_t b=s.find(" gene:");assert(b!=string::npos);b+=6;
   gene=s.substr(b,s.find_first_of(". ",b)-b);
  } else seq+=s;
 }
 flush();assert(gzeof(f));gzclose(f);
 int valid=0;
 for(auto &p:sites){p.good=p.good&&p.hit[j];valid+=p.good;}
 cerr<<j<<" "<<n<<" reference transcripts. "<<valid<<" sites retained."<<endl;
}
using Counts=array<array<int,3>,4>;
void sample(string path,string label,ostream& out){
 gzFile f=gzopen(path.c_str(),"rb");assert(f);
 string h,s,t,q;
 vector<Counts> counts(sites.size());
 int reads=0,seen=0;
 while(line(f,h)&&line(f,s)&&line(f,t)&&line(f,q)){
  if(seen++<skip)continue;
  if(reads>=cap)break;
  assert(h[0]=='@'&&t[0]=='+'&&q.size()==s.size());
  reads++;
  windows(s,[&](int id,int i,int b){
   auto &p=sites[id];
   int cat=b==p.r?0:b==p.a?1:2;
   int ph=q[i]-33;
   int qmin=*min_element(q.begin()+i-B,q.begin()+i+B+1)-33;
   ++counts[id][0][cat];
   if(ph>=30)++counts[id][1][cat];
   if(ph>=30&&qmin>=20)++counts[id][2][cat];
   if(ph>=30&&qmin>=20&&i>=30&&i+30<(int)s.size())++counts[id][3][cat];
  });
 }
 gzclose(f);cerr<<label<<" "<<reads<<" records"<<endl;
 for(int i=0;i<(int)sites.size();i++){
  if(!sites[i].good)continue;
  auto &v=counts[i][0];
  if(v[0]+v[1]+v[2]==0)continue;
  out<<label<<'\t'<<i;
  for(auto &arr:counts[i])for(int x:arr)out<<'\t'<<x;
  out<<'\n';
 }
}
int main(int argc,char** argv){
 assert(argc==7||argc==9);
 if(argc==9){skip=stoi(argv[7]);cap=stoi(argv[8]);}
 load(argv[1]);filter(argv[2],0);filter(argv[3],1);
 ofstream a(argv[4]),b(argv[5]);assert(a&&b);
 for(int i=0;i<(int)sites.size();i++){
  auto &p=sites[i];if(p.good)
  a<<i<<'\t'<<p.c<<'\t'<<p.p<<'\t'<<p.g<<'\t'<<p.r<<'\t'<<p.a<<'\n';
 }
 a.close();
 ifstream inputs(argv[6]);assert(inputs);
 string label,path;
 while(inputs>>label>>path) sample(path,label,b);
}
