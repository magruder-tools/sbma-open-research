// M09a. Positional coverage of existing public mouse RNA libraries.
// Outputs aggregate coverage tables only. Compile as C++17 with zlib.
#include <algorithm>
#include <array>
#include <cassert>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <zlib.h>
using namespace std;
using Word=uint64_t;
#ifndef WIDTH
#define WIDTH 31
#endif
constexpr int k=WIDTH;
static_assert((k==31||k==25)&&k%2==1);
const Word flag=Word(1)<<63;
const Word invalid=~Word(0);
static char buff[1<<20];
string getz(gzFile fp){
 if(!gzgets(fp,buff,sizeof(buff)))return "";
 string s=buff;assert(s.size()<sizeof(buff)-1);
 while(!s.empty()&&isspace(s.back()))s.pop_back();
 return s;
}
vector<string> fields(const string& s,char sep){
 vector<string> out;istringstream z(s);string f;
 while(getline(z,f,sep))out.push_back(f);
 return out;
}
template<class Handler>
void scan(const string& seq,Handler handle){
 Word a=0,b=0;int n=0;const Word mask=(Word(1)<<(2*k))-1;
 for(size_t i=0;i<seq.size();++i){
  Word x;
  switch(toupper(seq[i])){
   case 'A':x=0;break;case 'C':x=1;break;case 'G':x=2;break;case 'T':x=3;break;
   default:n=0;a=b=0;continue;
  }
  a=((a<<2)|x)&mask;
  b=(b>>2)|((3-x)<<(2*k-2));
  if(++n>=k)handle(min(a,b),a>b,int(i)-k/2);
 }
}
constexpr array<int,3> widths={300,600,1000};
struct Hit{
 int gene=-1;
 int third=-1;
 int shortest=0;
 bool reverse=false;
 array<int,3> band={0,0,0};
};
struct Run{
 string acc,group;
 vector<Word> anchors;
 unsigned long long bases=0,gc=0,gphred30=0;
 size_t valid=0,distinct=0;
};
unordered_map<Word,Hit> hits;
vector<Run> runs;
void read_inputs(const string& folder,const string& manifest){
 ifstream file(manifest);assert(file);
 string line;
 getline(file,line);
 while(getline(file,line)){
  auto row=fields(line,',');assert(row.size()==7);
  string acc=row[0];
  assert(acc.rfind("SRR175822",0)==0||acc.rfind("SRR136945",0)==0||acc.rfind("SRR163550",0)==0);
  assert(row[2]==acc+"_prefix.gz");
  Run run;run.acc=acc;run.group=row[1];run.anchors.reserve(100000);
  gzFile fp=gzopen((folder+"/"+row[2]).c_str(),"rb");assert(fp);
  unordered_set<Word> seen;
  for(int j=0;j<100000;++j){
   string id=getz(fp),s=getz(fp),plus=getz(fp),q=getz(fp);
   assert(id.substr(0,acc.size()+1)=="@"+acc&&plus[0]=='+'&&s.size()==q.size());
   run.bases+=s.size();
   for(char c:s)run.gc+=c=='G'||c=='C';
   for(char c:q)run.gphred30+=int(c)>=63;
   Word value=invalid;
   if(s.size()>=k){
    auto part=s.substr((s.size()-k)/2,k);
    bool low=false;
    for(char c:string("ACGT"))if(count(part.begin(),part.end(),c)*5>k*4)low=true;
    if(!low)scan(part,[&](Word word,bool rev,int){
     value=word|(rev?flag:0);hits.try_emplace(word);seen.insert(word);++run.valid;
    });
   }
   run.anchors.push_back(value);
  }
  gzclose(fp);run.distinct=seen.size();runs.push_back(move(run));
 }
}
unordered_map<string,int> tx;
vector<string> names;
vector<vector<int>> lengths;
void index_mouse(const string& folder){
 map<string,int> ids;
 gzFile fp=gzopen((folder+"/mm10_refgene.gz").c_str(),"rb");assert(fp);
 while(!gzeof(fp)){
  string line=getz(fp);if(line.empty())continue;
  auto a=fields(line,'\t');assert(a.size()>=13);
  string name=a[12];
  if(!ids.count(name)){ids[name]=names.size();names.push_back(name);}
  int id=ids.at(name);
  auto p=tx.try_emplace(a[1],id);
  if(p.first->second!=id)p.first->second=-2;
 }
 assert(gzclose(fp)==Z_OK);
 lengths.resize(names.size());
 fp=gzopen((folder+"/mm10_mrna.fa.gz").c_str(),"rb");assert(fp);
 string name,seq;
 auto commit=[&]{
  if(seq.empty())return;
  int id=tx.count(name)&&name.rfind("NM_",0)==0?tx.at(name):-2;
  int n=seq.size();if(id>=0)lengths[id].push_back(n);
  scan(seq,[&](Word word,bool rev,int pos){
   auto iter=hits.find(word);if(iter==hits.end())return;
   Hit &h=iter->second;
   if(h.gene==-2)return;
   int part=((2*pos+1)*3)/(2*n);
   assert(part>=0&&part<=2);
   bool fresh=(h.gene==-1);
   if(fresh)h=Hit{id,part,n,rev};
   else if(id!=h.gene||h.reverse!=rev)h.gene=-2;
   else {
    h.shortest=min(n,h.shortest);
    if(h.third!=part)h.third=-2;
   }
   if(h.gene>=0&&k==31)for(int j=0;j<3;++j){
    int v=pos<widths[j]?0:(pos>=n-widths[j]?2:1);
    if(fresh)h.band[j]=v;
    else if(h.band[j]!=v)h.band[j]=-2;
   }
  });
 };
 while(!gzeof(fp)){
  string line=getz(fp);if(line.empty())continue;
  if(line[0]=='>'){commit();name=fields(line.substr(1),' ')[0];seq.clear();}
  else seq+=line;
 }
 commit();assert(gzclose(fp)==Z_OK);
 for(auto &v:lengths)sort(v.begin(),v.end());
}
using Tally=array<int,12>;
void emit(const string& dest){
 ofstream z(dest+"/positions.tsv"),qc(dest+"/readqc.tsv"),catalog(dest+"/txlength.tsv");
 assert(z&&qc&&catalog);
 z<<"run\tgroup\tgene\tposition\tfirst\tsecond\tfirst_reverse\tsecond_reverse\n";
 qc<<"run\tgroup\tbases\tGC\tQ30\tvalid\tdistinct\tunmapped\tambiguous\tshort\tmapped\treverse\n";
 catalog<<"gene\tshortest\tmedian\tlongest\ttranscripts\n";
 for(size_t i=0;i<names.size();++i){
  auto &v=lengths[i];if(v.empty())continue;
  catalog<<names[i]<<'\t'<<v.front()<<'\t'<<v[v.size()/2]<<'\t'<<v.back()<<'\t'<<v.size()<<'\n';
 }
 ofstream windows;
 if(k==31){
  windows.open(dest+"/windows.tsv");assert(windows);
  windows<<"run\tgroup\tgene\twidth\tleft\tright\n";
 }
 for(const auto& r:runs){
  map<int,array<int,6>> ends;
  map<int,Tally> counts;
  int none=0,amb=0,small=0,mapped=0,reverse=0;
  for(size_t i=0;i<r.anchors.size();++i){
   Word val=r.anchors[i];if(val==invalid)continue;
   auto h=hits.at(val&~flag);
   if(h.gene==-1){++none;continue;}
   if(k==31&&h.gene>=0)for(int j=0;j<3;++j){
    if(h.shortest>=2*widths[j]&&(h.band[j]==0||h.band[j]==2))ends[h.gene][j*2+h.band[j]/2]++;
   }
   if(h.gene==-2||h.third<0){++amb;continue;}
   if(h.shortest<1000){++small;continue;}
   bool rev=bool(val&flag)!=h.reverse;
   ++mapped;reverse+=rev;
   counts[h.gene][4*h.third+2*int(rev)+(i>=50000)]++;
  }
  assert(none+amb+small+mapped==int(r.valid));
  qc<<r.acc<<'\t'<<r.group<<'\t'<<r.bases<<'\t'<<r.gc<<'\t'<<r.gphred30<<'\t'
    <<r.valid<<'\t'<<r.distinct<<'\t'<<none<<'\t'<<amb<<'\t'<<small<<'\t'<<mapped<<'\t'<<reverse<<'\n';
  if(k==31)for(auto &p:ends)for(int j=0;j<3;++j){
   windows<<r.acc<<'\t'<<r.group<<'\t'<<names[p.first]<<'\t'<<widths[j]<<'\t'
       <<p.second[2*j]<<'\t'<<p.second[2*j+1]<<'\n';
  }
  for(auto &p:counts){
   for(int j=0;j<3;++j){
    z<<r.acc<<'\t'<<r.group<<'\t'<<names[p.first]<<'\t'<<j;
    for(int t=0;t<4;++t)z<<'\t'<<p.second[4*j+t];
    z<<'\n';
   }
  }
 }
}
int main(int argc,char**argv){
 assert(argc==5);
 hits.reserve(1400000);
 read_inputs(argv[1],argv[2]);read_inputs(argv[1],argv[3]);assert(runs.size()==24);
 index_mouse(argv[1]);emit(argv[4]);
}
