// M05. RNA identity check restricted to twelve mouse runs and constitutive markers.
// Required C++17 and zlib. No reads or molecular sequences are emitted.
#include <algorithm>
#include <cassert>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <unordered_map>
#include <zlib.h>
using namespace std;
using key=uint64_t;
const vector<string> genes={
 "Acta1","Ttn","Ckm","Myh1","Myh2","Myh4","Myh7","Neb","Atp2a1","Tnnt3","Myl1",
 "Xist","Ddx3y","Eif2s3y","Kdm5d","Uty",
 "Gapdh","Rplp0","Hprt","Eef1a1","Actb","Chgb","Snap25","Syp","Tubb3","Map2",
 "Elavl3","Rbfox3","Nefl","Gfap","Mbp","Aldh1l1","Slc17a7","Chga","Th",
 "Col1a1","Pdgfra","Pecam1","Ptprc","Adipoq","Alb","Ttr","Kdm1a","Prmt6"};
size_t n=genes.size();
static char buf[1<<20];
string getline_gz(gzFile fp){
 char* ans=gzgets(fp,buf,sizeof(buf));
 if(!ans)return "";
 string x=buf;
 assert(x.size()<sizeof(buf)-1);
 while(!x.empty()&&isspace(x.back()))x.pop_back();
 return x;
}
vector<string> split(const string& line,char delim){
 vector<string> a;istringstream s(line);string item;
 while(getline(s,item,delim))a.push_back(item);
 return a;
}
unordered_map<string,int> tx;
unordered_map<key,int> code;
template<class F> void kmers(const string& z,F handle){
 constexpr int K=31;
 constexpr key mask=(key(1)<<(2*K))-1;
 key forward=0,reverse=0;int pos=0;
 for(char c:z){
  key v=0;
  switch(toupper(c)){
   case 'A':v=0;break;case 'C':v=1;break;case 'G':v=2;break;case 'T':v=3;break;
   default:pos=0;forward=reverse=0;continue;
  }
  forward=((forward<<2)|v)&mask;
  reverse=(reverse>>2)|((3-v)<<(2*K-2));
  if(++pos>=K)handle(min(forward,reverse));
 }
}
void reference(const string& folder){
 gzFile fp=gzopen((folder+"/mm10_refgene.gz").c_str(),"rb");assert(fp);
 while(!gzeof(fp)){
  string line=getline_gz(fp);if(line.empty())continue;
  auto f=split(line,'\t');assert(f.size()>=13);
  int hit=find(genes.begin(),genes.end(),f[12])-genes.begin();
  auto res=tx.emplace(f[1],hit);
  if(!res.second && res.first->second!=hit)res.first->second=n;
 }
 assert(gzclose(fp)==Z_OK);
 // Two complete passes. Keep a k-mer only if it identifies one target gene
 // across the entire RefSeq RNA FASTA, including non-panel sequences.
 for(int pass=0;pass<2;pass++){
  fp=gzopen((folder+"/mm10_mrna.fa.gz").c_str(),"rb");assert(fp);
  string name,seq;
  auto commit=[&]{
   int idx=tx.count(name)?tx.at(name):int(n);
   if(pass==0&&idx==int(n))return;
   kmers(seq,[&](key val){
    if(pass==0)code.emplace(val,idx);
    else{
     auto p=code.find(val);
     if(p!=code.end()&&p->second!=idx)p->second=-1;
    }
   });
  };
  while(!gzeof(fp)){
   string line=getline_gz(fp);
   if(line.empty())continue;
   if(line[0]=='>'){commit();name=split(line.substr(1),' ')[0];seq.clear();}
   else seq+=line;
  }
  commit();assert(gzclose(fp)==Z_OK);
 }
}
int main(int argc,char**argv){
 assert(argc==3);
 string folder=argv[1],manifest=argv[2];
 reference(folder);
 ifstream details(manifest);assert(details);
 string line;
 getline(details,line);
 vector<int> available(n,0);
 for(const auto& e:code)if(e.second>=0)available[e.second]++;
 cout<<"run,group,reads,ambiguous,marker,unique_31mers,hits,strict_hits\n";
 int runs=0;
 while(getline(details,line)){
  auto a=split(line,',');assert(a.size()==7);
  assert(a[0].rfind("SRR175822",0)==0&&a[2]==a[0]+"_prefix.gz");
  gzFile fp=gzopen((folder+"/"+a[2]).c_str(),"rb");assert(fp);
  vector<int> cnt(n,0),strict(n,0);int reads=0,amb=0;
  for(;reads<100000;reads++){
   auto id=getline_gz(fp);auto seq=getline_gz(fp);
   auto plus=getline_gz(fp);auto qual=getline_gz(fp);
   assert(id.substr(0,a[0].size()+1)=="@"+a[0]);
   assert(!plus.empty()&&plus[0]=='+'&&seq.size()==qual.size()&&seq.size()==151);
   int who=-1,hits=0;
   kmers(seq,[&](key val){
    auto i=code.find(val);if(i==code.end()||i->second<0)return;
    if(who==-1)who=i->second;
    if(who!=i->second)who=-2;
    ++hits;
   });
   if(who==-2)amb++;
   if(who>=0&&hits>=3)cnt[who]++;
   if(who>=0&&hits>=62)strict[who]++;
  }
  gzclose(fp);
  for(size_t i=0;i<n;i++)
   cout<<a[0]<<','<<a[1]<<','<<reads<<','<<amb<<','<<genes[i]<<','<<available[i]<<','<<cnt[i]<<','<<strict[i]<<'\n';
  runs++;
 }
 assert(runs==12);
}
