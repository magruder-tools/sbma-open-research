// Genome and near-match challenge of the mouse RNA panel. C++17, zlib.
// The local output identifies reference placements for catalog filtering.
// No genome sequence or per-read information is written.
#define main original_main
#include "tally.cpp"
#undef main
#include <unordered_map>

struct Entry{int site; bool reverse; int errors;};

int main(int argc,char**argv){
    if(argc!=4) throw runtime_error("uniqueness panel genome.fa.gz local_hits.tsv");
    const auto panel=readpanel(argv[1]);
    unordered_map<Key,vector<Entry>> near;
    const Key len=(1u<<22)-1;
    vector<bool> mask(len+1);
    auto tag=[&](Key k){return (k^(k>>22)^(k>>44))&len;};
    for(size_t i=0;i<panel.size();++i){
        for(int rev=0;rev<2;++rev){
            Key k=panel[i].flank;
            if(rev){
                Key r=0;
                for(int b=0;b<31;b++){
                    r=(r<<2)|((k&3)^3);
                    k>>=2;
                }
                k=r&~MID;
            }
            auto add=[&](Key word,int n){
                near[word].push_back({int(i),rev==1,n});
                mask[tag(word)]=true;
            };
            add(k,0);
            for(int b=0;b<31;++b) if(b!=15)
                for(Key x=1;x<4;++x) add(k^(x<<(b*2)),1);
        }
    }
    ofstream out(argv[3]);
    out<<"index\tcontig\tposition1\treverse\terrors\texpected_center\n";
    Input in(argv[2]);
    string line,contig;
    int pos=0,good=0,records=0;
    Key f=0;
    uint64_t nt=0;
    while(in.get(line)){
        if(!line.empty()&&line[0]=='>'){
            contig=line.substr(1,line.find(' ')-1);
            pos=good=0;
            f=0;
            records++;
            continue;
        }
        nt+=line.size();
        for(unsigned char b:line){
            pos++;
            int x=code[b];
            if(x>3){good=0;f=0;continue;}
            f=((f<<2)|x)&LOW;
            if(++good<31)continue;
            Key k=f&~MID;
            if(!mask[tag(k)])continue;
            auto it=near.find(k);
            if(it==near.end())continue;
            for(auto e:it->second){
                int center=((f>>30)&3)^(e.reverse?3:0);
                out<<e.site<<'\t'<<contig<<'\t'<<pos-15<<'\t'<<e.reverse<<'\t'
                   <<e.errors<<'\t'<<(center==panel[e.site].ref)<<'\n';
            }
        }
    }
    in.finish(false);
    if(!out)throw runtime_error("write failed");
    cerr<<records<<" records, "<<nt<<" bases examined"<<endl;
    return 0;
}
