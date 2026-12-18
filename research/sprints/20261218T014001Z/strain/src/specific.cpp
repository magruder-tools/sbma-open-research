// Near copies of public mouse marker flanks. Read a primary mouse assembly on stdin.
// Each 31-base string (including its reverse complement) is indexed by both exact 15-base sides.
// Any 30-base flank with at most one substitution must match at least one of those two keys.
#include <algorithm>
#include <iostream>
#include <fstream>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>
#include <cassert>
#include <array>
#include <zlib.h>
using namespace std;
using U=uint64_t;
constexpr U all=(1ULL<<62)-1,lo=(1ULL<<30)-1,mask=all^(3ULL<<30);
struct marker {
 string c,g,s;
 int pos;
 U v;
 int genomic=0,tx=0,gnear=0,tnear=0,wrongg=0,wrongt=0;
};
vector<marker> marks;
unordered_multimap<unsigned,pair<int,U>> keys[2];
uint8_t seen[2][1<<23];
unsigned indexof(unsigned x){return ((x*0x9E3779B9u)>>9);}
int nt(char ch){
 switch(ch){
 case 'A':case 'a':return 0;
 case 'C':case 'c':return 1;
 case 'G':case 'g':return 2;
 case 'T':case 't':return 3;
 default:return 4;
 }
}
void make_index(){
 ifstream f("candidates.tsv");assert(f);
 string c,g,s,r,a;int pos;
 while(f>>c>>pos>>r>>a>>g>>s){
  U x=0,y=0;
  for(char ch:s){int b=nt(ch);assert(b<4);x=(x<<2)|b;y=(y>>2)|(U(3-b)<<60);}
  assert(s.size()==31&&s[15]==r[0]);
  marks.push_back(marker{c,g,s,pos,x});
  int id=(int)marks.size()-1;
  for(auto w:{x,y})for(int h:{0,1}){
   unsigned k=(w>>(32*h))&lo;
   keys[h].emplace(k,make_pair(id,w));
   seen[h][indexof(k)]=1;
  }
 }
 assert(marks.size()==57684);
}
void check(const string &target,bool genome,int pos,U v,int h,unsigned k){
 const auto range=keys[h].equal_range(k);
 for(auto p=range.first;p!=range.second;++p){
  auto &z=marks[p->second.first];U w=p->second.second;
  U dx=(v^w)&mask;
  if(!dx && h)continue;
  U one=(dx|(dx>>1))&0x5555555555555555ULL;
  if(one&(one-1))continue;
  bool right=genome?(target==z.c&&pos==z.pos&&w==z.v):target==z.g;
  if(!dx){
   if(!right||v!=w){if(genome)++z.wrongg;else ++z.wrongt;}
   else if(genome)++z.genomic;
   else ++z.tx;
  } else if(!right||v!=w){
   if(genome)++z.gnear;
   else ++z.tnear;
  }
 }
}
void verify(gzFile f,bool genome){
 assert(f);
 char buf[32768];string target;
 U v=0;int pos=0,run=0,n=0;long long bases=0;
 while(gzgets(f,buf,sizeof(buf))){
  if(buf[0]=='>'){
   string s=buf;
   if(genome)target=s.substr(1,s.find_first_of(" \t\n")-1);
   else{
    auto b=s.find('|');assert(b!=string::npos);++b;
    target=s.substr(b,s.find_first_of(".|",b)-b);
   }
   v=0;pos=0;run=0;++n;
   continue;
  }
  for(char* p=buf;*p&&*p!='\n'&&*p!='\r';p++){
   ++pos;++bases;
   int b=nt(*p);
   if(b>3){v=0;run=0;continue;}
   v=((v<<2)|b)&all;
   if(++run<31)continue;
   unsigned a=v&lo,c=v>>32;
   if(seen[0][indexof(a)])check(target,genome,pos-15,v,0,a);
   if(seen[1][indexof(c)])check(target,genome,pos-15,v,1,c);
  }
 }
 assert(gzeof(f));int status=gzclose(f);assert(status==Z_OK);
 cerr<<(genome?"Genome":"GENCODE")<<": "<<n<<" entries, "<<bases<<" bases\n";
}
int main(int argc,char**argv){
 assert(argc==2);make_index();
 verify(gzopen(argv[1],"rb"),false);
 verify(gzdopen(0,"rb"),true);
 cout<<"id\tgenomic\ttx\tgnear\ttnear\twrongg\twrongt\n";
 int i=0;
 for(auto &z:marks)cout<<i++<<'\t'<<z.genomic<<'\t'<<z.tx<<'\t'<<z.gnear<<'\t'<<z.tnear<<'\t'<<z.wrongg<<'\t'<<z.wrongt<<'\n';
}
