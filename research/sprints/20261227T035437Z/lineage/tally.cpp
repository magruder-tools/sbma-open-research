// Read provenance QC for archived laboratory mouse RNA. C++17 and zlib.
// Discovery intermediates stay local. Input is R1 or single-end FASTQ.
// g++ -O3 -std=c++17 -Wall -Wextra tally.cpp -lz -o tally
#include <zlib.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

using Key = uint64_t;
constexpr Key MID = 3ULL << 30;
constexpr Key LOW = (1ULL << 62)-1;
constexpr int WIDTH = 31;
constexpr int HALF = 15;
constexpr char DNA[] = "ACGT";
const array<int,256> code = []{
    array<int,256> a; a.fill(4);
    for(int i=0;i<4;i++) a[(int)DNA[i]]=i;
    return a;
}();

struct Input {
    gzFile g;
    string file;
    char line[8192];
    Input(const string &name): g(gzopen(name.c_str(),"rb")), file(name) {
        if(!g) throw runtime_error("Cannot read "+name);
        gzbuffer(g,1<<18);
    }
    bool get(string& s){
        if(!gzgets(g,line,sizeof line)) return false;
        size_t n = strlen(line);
        if(n>=sizeof(line)-1) throw runtime_error("Long input line");
        if(!n || line[n-1]!='\n') return false;
        s.assign(line,n-1);
        return true;
    }
    void finish(bool prefix){
        int n;
        string msg=gzerror(g,&n);
        if(n!=Z_OK && n!=Z_STREAM_END && !(prefix && n==Z_BUF_ERROR))
            throw runtime_error("Decompression "+file+" "+msg);
    }
    ~Input(){gzclose(g);}
};

// Orient by flanks alone. Ties are strand ambiguous and discarded.
// The callback sees the 31-mer in that orientation, offset of the center
// from the left of the input record, and whether it was reverse-complemented.
template<class F> void windows(const string& seq,const string *qual,F emit){
    Key f=0,r=0;
    int good=0;
    for(int j=0;j<(int)seq.size();++j){
        int x=code[(unsigned char)seq[j]];
        if(x>3 || (qual && (*qual)[j]<53)){
            f=r=0; good=0;
            continue;
        }
        f=((f<<2)|x)&LOW;
        r=(r>>2)|(Key(x^3)<<60);
        if(++good<WIDTH || (qual && (*qual)[j-HALF]<63)) continue;
        Key a=f&~MID, b=r&~MID;
        if(a!=b) emit(a<b?f:r,j-HALF,b<a);
    }
}
template<class F> int fastq(const string& path,int limit,F emit){
    Input in(path);
    string name,seq,plus,qual;
    int n=0;
    while((!limit||n<limit) && in.get(name) && in.get(seq)
          && in.get(plus) && in.get(qual)){
        if(name.empty() || name[0]!='@' || plus.empty() || plus[0]!='+'
           || seq.size()!=qual.size()) throw runtime_error("Invalid FASTQ "+path);
        ++n;
        windows(seq,&qual,[&](Key z,int offset,bool rev){
            emit(z,offset,rev,(int)seq.size());
        });
    }
    in.finish(true);
    cerr<<path<<" complete reads used "<<n<<endl;
    if(!n) throw runtime_error("No records "+path);
    return n;
}

vector<Key> recurrent(const string& path, int limit){
    vector<Key> all;
    all.reserve(121000000);
    fastq(path,limit,[&](Key z,int,bool,int){all.push_back(z);});
    sort(all.begin(),all.end());
    size_t w=0;
    for(size_t i=0,j;i<all.size();i=j){
        for(j=i+1;j<all.size() && all[i]==all[j];j++) {}
        if(j>=i+3) all[w++]=all[i];
    }
    all.resize(w);
    all.shrink_to_fit();
    cerr<<"Recurrent words "<<w<<endl;
    return all;
}

// Compact table, one zero-based index per distinct flank pair.
struct Lookup {
    const vector<Key>& keys;
    vector<uint32_t> ref;
    size_t mask=0;
    size_t start(Key k) const{
        // Fold the high and low halves so both flanks affect the initial bucket.
        return ((k^(k>>31))*0x9E3779B97F4A7C15ULL) & mask;
    }
    Lookup(const vector<Key>& k):keys(k){
        size_t n=4;
        while(n<2*k.size()) n*=2;
        mask=n-1; ref.assign(n,0);
        for(size_t i=0;i<k.size();++i){
            size_t h=start(k[i]);
            while(ref[h]) h=(h+1)&mask;
            ref[h]=(uint32_t)i+1;
        }
    }
    int find(Key k) const{
        size_t h=start(k);
        while(ref[h]){
            size_t i=ref[h]-1;
            if(keys[i]==k) return (int)i;
            h=(h+1)&mask;
        }
        return -1;
    }
};

string field(const string &s,const string &name){
    auto p=s.find(" "+name+":");
    if(p==string::npos) return "-";
    p+=name.size()+2;
    return s.substr(p,s.find(' ',p)-p);
}
struct Transcript{
    string name,gene,symbol,chr;
    Transcript(const string& header){
        name=header.substr(1,header.find(' ')-1);
        gene=field(header,"gene");
        symbol=field(header,"gene_symbol");
        chr=field(header,"chromosome");
        auto c=chr.find(':');
        if(c==string::npos) chr="-";
        else chr=chr.substr(c+1,chr.find(':',c+1)-c-1);
    }
    bool ok() const{
        if(gene=="-"||symbol=="-"||chr.empty()||chr.size()>2) return false;
        if(chr.find_first_not_of("0123456789")!=string::npos) return false;
        int n=stoi(chr);
        return n>=1&&n<=19;
    }
};
struct Hit {
    int transcript=-1,center=-1,base=-1;
    bool rev=false;
};
struct Marker{
    Key flank;
    string gene,chr,transcript;
    int ref,altmask,center;
    bool rev;
};

vector<Marker> cDNA(const string& path,const vector<Key>& keys,const vector<int>& candidates,
                    const vector<Marker> *previous){
    Lookup index(keys);
    vector<Hit> hits(keys.size());
    vector<Transcript> all;
    Input in(path);
    string line,s;
    auto process=[&]{
        if(s.empty()) return;
        int t=(int)all.size()-1;
        assert(t>=0);
        windows(s,nullptr,[&](Key word,int center,bool rev){
            int j=index.find(word&~MID);
            if(j<0) return;
            Hit& h=hits[j];
            if(h.transcript==-2) return;
            int base=(word>>30)&3;
            if(h.transcript<0) h={t,center,base,rev};
            // Reject alternative central bases and any second gene, even
            // when one of the matches would be ineligible on its own.
            else if(all[h.transcript].gene!=all[t].gene || h.base!=base
               || h.rev!=rev || all[h.transcript].chr!=all[t].chr
               || all[h.transcript].symbol!=all[t].symbol) h.transcript=-2;
        });
        s.clear();
    };
    while(in.get(line)){
        if(!line.empty()&&line[0]=='>'){
            process(); all.emplace_back(line);
        } else s+=line;
    }
    process();
    in.finish(false);
    vector<Marker> out;
    for(size_t j=0;j<hits.size();++j){
        auto &h=hits[j];
        if(h.transcript<0) continue;
        auto &tr=all[h.transcript];
        if(!tr.ok()) continue;
        int alt=candidates[j]&~(1<<h.base);
        if(!alt) continue;
        if(previous){
            const Marker &m=(*previous)[j];
            if(tr.symbol==m.gene && tr.chr==m.chr && h.base==m.ref
                && h.rev==m.rev) out.push_back(m);
        } else out.push_back({keys[j],tr.symbol,tr.chr,tr.name,h.base,alt,h.center,h.rev});
    }
    cerr<<path<<" transcripts "<<all.size()<<" eligible "<<out.size()<<endl;
    return out;
}

vector<Marker> discover(const string& folder, bool reverse=false){
    auto file=[&](string id){return folder+"/"+id+".partial.gz";};
    vector<Marker> m;
    {
        int n=reverse?0:1000000;
        vector<Key> one=recurrent(file(reverse?"SRR6829626":"SRR17582220"),n);
        vector<Key> two=recurrent(file(reverse?"SRR6829632":"SRR17582219"),n);
        vector<pair<Key,int>> raw;
        for(size_t i=0,j=0;i<one.size() && j<two.size();){
            if(one[i]<two[j]) ++i;
            else if(one[i]>two[j]) ++j;
            else {
                raw.emplace_back(one[i]&~MID,(one[i]>>30)&3);
                ++i; ++j;
            }
        }
        sort(raw.begin(),raw.end());
        vector<Key> keys;
        vector<int> alt;
        for(auto [k,b]:raw){
            if(keys.empty()||keys.back()!=k){keys.push_back(k); alt.push_back(0);}
            alt.back()|=1<<b;
        }
        cerr<<"Shared flanks "<<keys.size()<<endl;
        m=cDNA(folder+"/Mus_musculus.GRCm38.cdna.all.fa.gz",keys,alt,nullptr);
    }
    vector<Key> keys;
    vector<int> alt;
    for(auto &x:m){keys.push_back(x.flank); alt.push_back(x.altmask);}
    return cDNA(folder+"/Mus_musculus_aj.A_J_v1.cdna.all.fa.gz",keys,alt,&m);
}

// Local panel format deliberately excludes the flanking strings from all
// published tables. The panel can be regenerated from the accession list.
void panel(const vector<Marker>& records,const string& path){
    ofstream f(path);
    f<<"key\tgene\tchr\ttranscript\tref\taltmask\tcenter0\treverse\n";
    for(const auto &m:records)
        f<<m.flank<<'\t'<<m.gene<<'\t'<<m.chr<<'\t'<<m.transcript<<'\t'
         <<m.ref<<'\t'<<m.altmask<<'\t'<<m.center<<'\t'<<m.rev<<'\n';
    if(!f) throw runtime_error("Cannot write panel");
}
vector<Marker> readpanel(const string& path){
    ifstream f(path);
    string header;
    getline(f,header);
    Marker m;
    vector<Marker> out;
    while(f>>m.flank>>m.gene>>m.chr>>m.transcript>>m.ref>>m.altmask>>m.center>>m.rev)
        out.push_back(m);
    if(!f.eof()||out.empty()) throw runtime_error("Check panel");
    return out;
}
struct Counts{
    int n=0,first=-1,multi=0,inner=0,forward=0;
    void add(int off,int len,bool rev){
        if(first<0) first=off;
        if(off!=first) multi=1;
        n++;
        if(off>=20 && len-1-off>=20) ++inner;
        if(!rev) ++forward;
    }
};
void count(const vector<Marker>& m,const string& path,int limit,const string& outfile){
    vector<Key> keys;
    for(auto &x:m) keys.push_back(x.flank);
    Lookup index(keys);
    vector<array<Counts,4>> bins(m.size());
    int n=fastq(path,limit,[&](Key z,int off,bool rev,int len){
        int i=index.find(z&~MID);
        if(i<0) return;
        bins[i][(z>>30)&3].add(off,len,rev);
    });
    ofstream f(outfile);
    f<<"index\talt\tnread\tref\tother\thits\tmulti_offset\tinner\tinner_all\tforward\n";
    for(size_t j=0;j<m.size();++j){
        int tot=0,inner=0;
        for(auto &b:bins[j]){tot+=b.n; inner+=b.inner;}
        int ref=bins[j][m[j].ref].n;
        for(int a=0;a<4;++a) if(m[j].altmask&(1<<a)){
            auto &b=bins[j][a];
            f<<j<<'\t'<<a<<'\t'<<n<<'\t'<<ref<<'\t'<<tot-ref-b.n<<'\t'
             <<b.n<<'\t'<<b.multi<<'\t'<<b.inner<<'\t'<<inner<<'\t'<<b.forward<<'\n';
        }
    }
    if(!f) throw runtime_error("Cannot write counts");
}

int main(int argc,char** argv){
    if(argc==4&&string(argv[1])=="discover") panel(discover(argv[2]),argv[3]);
    else if(argc==4&&string(argv[1])=="reverse") panel(discover(argv[2],true),argv[3]);
    else if(argc==6&&string(argv[1])=="count")
        count(readpanel(argv[2]),argv[3],stoi(argv[4]),argv[5]);
    else throw runtime_error("discover or reverse folder panel | count panel fastq.gz max_reads_0_for_all out.tsv");
    return 0;
}
