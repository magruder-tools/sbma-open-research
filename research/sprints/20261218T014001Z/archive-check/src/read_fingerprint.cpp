// Independent technical cross-check of public mouse muscle RNA sample identity.
// Read three fixed 31-base windows. Require unique assignment across GENCODE M25 genes.
// Output is a diagnostic count table per gene, never a differential-expression input.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <zlib.h>
using namespace std;
using u64=uint64_t;
constexpr int K=31;
constexpr u64 mask31=(u64(1)<<(2*K))-1;
int code(char c){
    switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;
    case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return -1;}
}
void advance31(u64 &f,u64 &r,int n){f=((f<<2)|n)&mask31;r=(r>>2)|(u64(3-n)<<(2*K-2));}
u64 canonical(const string &s,int i){
    u64 f=0,r=0;
    for(int j=i;j<i+K;j++){int n=code(s[j]);if(n<0)return ~u64(0);advance31(f,r,n);}
    return min(f,r);
}
struct Read{int lib;array<u64,3> key;};
int main(int argc,char**argv){
    ios_base::sync_with_stdio(false);cin.tie(nullptr);
    if(argc!=2 && argc!=3){cerr<<"Usage: program gencode.vM25.transcripts.fa.gz [short]\n";return 1;}
    bool shortread=(argc==3);
    int i,max_lib=0;string s;
    vector<Read> reads;reads.reserve(1600000);
    unordered_map<u64,int> hit;hit.reserve(4700000);
    while(cin>>i>>s){
        if(s.size()<(shortread?101:131) || i<0){cerr<<"Input read rejected\n";return 2;}
        Read q{i,{canonical(s,shortread?4:20),canonical(s,shortread?35:60),canonical(s,shortread?66:100)}};
        reads.push_back(q);max_lib=max(max_lib,i);
        for(auto v:q.key)if(v!=~u64(0))hit.emplace(v,0);
    }
    cerr<<reads.size()<<" read records and "<<hit.size()<<" distinct windows\n";
    vector<string> gid={"unknown"},name={"unknown"};unordered_map<string,int> rank;
    gzFile ref=gzopen(argv[1],"rb");
    if(!ref){cerr<<"Check transcript reference\n";return 3;}
    char line[32768];int gene=0,count=0,seqs=0;u64 f=0,r=0;
    while(gzgets(ref,line,sizeof(line))){
        if(line[0]=='>'){
            stringstream fields(line+1);string token,key,symbol;
            for(int j=0;j<6;j++){
                getline(fields,token,'|');
                if(j==1)key=token.substr(0,token.find('.'));
                if(j==5)symbol=token;
            }
            if(key.empty()||symbol.empty()){cerr<<"Check GENCODE header\n";return 4;}
            auto t=rank.emplace(key,(int)gid.size());
            if(t.second){gid.push_back(key);name.push_back(symbol);}
            gene=t.first->second;count=0;f=r=0;seqs++;continue;
        }
        for(int j=0;line[j] && line[j]!='\n' && line[j]!='\r';j++){
            int n=code(line[j]);
            if(n<0){count=0;f=r=0;continue;}
            advance31(f,r,n);if(++count<K)continue;
            auto t=hit.find(min(f,r));
            if(t!=hit.end()){
                int &v=t->second;
                if(v==0)v=gene;else if(v!=gene)v=-1;
            }
        }
    }
    if(!gzeof(ref)){cerr<<"Truncated reference\n";return 5;}
    gzclose(ref);
    cerr<<seqs<<" transcripts and "<<gid.size()-1<<" distinct genes\n";
    vector<vector<int>> sum(gid.size(),vector<int>(max_lib+1));
    vector<int> discarded(max_lib+1);
    for(const auto &q:reads){
        int val=0;
        for(auto key:q.key){
            if(key==~u64(0))continue;
            int z=hit.at(key);if(z<=0)continue;
            if(val==0)val=z;else if(val!=z){val=-1;break;}
        }
        if(val>=0)sum[val][q.lib]++;else discarded[q.lib]++;
    }
    cout<<"gene_id\tgene";
    for(int j=0;j<=max_lib;j++)cout<<"\t"<<j;
    cout<<"\n";
    for(size_t j=0;j<gid.size();j++){
        cout<<gid[j]<<"\t"<<name[j];for(int v:sum[j])cout<<"\t"<<v;cout<<"\n";
    }
    cout<<"conflict\tconflict";for(int v:discarded)cout<<"\t"<<v;cout<<"\n";
    return 0;
}
