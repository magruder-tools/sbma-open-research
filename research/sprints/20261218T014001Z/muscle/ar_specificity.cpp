// M05. Mask positions shared with mouse RNAs in two canonical human transcripts.
// Input is coding sequence from the exact two named GenBank records.
// Output is restricted to eligible positions, no read or reference sequences.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cctype>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>
#include <zlib.h>
using namespace std;
using key=uint64_t;
unsigned char candidate[1<<22];
unsigned index_for(key n){return (n^(n>>25)^(n>>43))&((1<<22)-1);}
template<class F> void kmers(const string& z,F handle){
 key f=0,r=0;int count=0;
 for(char base:z){
  key v;
  switch(toupper(base)){
   case 'A':v=0;break;case 'C':v=1;break;case 'G':v=2;break;case 'T':v=3;break;
   default:count=0;f=r=0;continue;
  }
  f=((f<<2)|v)&((key(1)<<62)-1);
  r=(r>>2)|((3-v)<<60);
  if(++count>=31)handle(min(f,r));
 }
}
int main(int argc,char**argv){
 assert(argc==2);
 string h,b;
 cin>>h>>b;
 assert(h.size()==2763 && b.size()==1296);
 unordered_set<key> keep;
 vector<vector<key>> words(2);
 for(int i=0;i<2;i++)kmers(i==0?h:b,[&](key k){candidate[index_for(k)]=1;keep.insert(k);words[i].push_back(k);});
 gzFile fp=gzopen((string(argv[1])+"/mm10_mrna.fa.gz").c_str(),"rb");assert(fp);
 char buf[9000];string seq;
 auto commit=[&]{
  kmers(seq,[&](key k){if(candidate[index_for(k)])keep.erase(k);});
  seq.clear();
 };
 while(gzgets(fp,buf,sizeof(buf))){
  string line(buf);
  if(line[0]=='>'){commit();continue;}
  while(!line.empty()&&isspace(line.back()))line.pop_back();
  seq+=line;
 }
 commit();assert(gzclose(fp)==Z_OK);
 for(int i=0;i<2;i++){
  assert(words[i].size()+30==(i==0?h:b).size());
  for(size_t j=0;j+44<words[i].size();j++){
   // Two non-overlapping 31-mers in an exact 75-nt segment both have
   // to be absent in every supplied mouse RNA, in either orientation.
   if(keep.count(words[i][j])&&keep.count(words[i][j+44]))cout<<i<<" "<<j<<"\n";
  }
 }
}
