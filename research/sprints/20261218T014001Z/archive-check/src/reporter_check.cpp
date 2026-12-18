// Aggregate read-only check for expression markers mentioned in the source paper.
// Excludes human AR 31-base windows also present in any GENCODE M25 transcript.
// This is not a measurement of repeat size, target engagement or reagent identity.
#define main fingerprint_main
#include "read_fingerprint.cpp"
#undef main
#include <fstream>
#include <set>
#include <unordered_set>
string fasta(const char* fname){
    ifstream f(fname);
    string seq,line;
    while(getline(f,line))if(!line.empty() && line[0]!='>')seq+=line;
    if(seq.empty())throw runtime_error("missing reference");
    return seq;
}
string translate(const string &s,int frame){
    // Standard coding table, alphabet A C G T
    static const string clean="KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    string out;
    for(int i=frame;i+2<(int)s.size();i+=3){
        int a=code(s[i]),b=code(s[i+1]),c=code(s[i+2]);
        out+=min({a,b,c})<0?'*':clean[16*a+4*b+c];
    }
    return out;
}
string revcomp(const string &s){
    string r;
    r.reserve(s.size());
    const string comp="TGCA";
    for(auto it=s.rbegin();it!=s.rend();++it){int k=code(*it);r+=(k<0?'N':comp[k]);}
    return r;
}
unordered_set<u64> windows(const string &s){
    unordered_set<u64> v;
    for(int i=0;i+K<=(int)s.size();i++){
        auto key=canonical(s,i);
        set<char> distinct(s.begin()+i,s.begin()+i+K);
        if(key!=~u64(0) && distinct.size()==4)v.insert(key);
    }
    return v;
}
int main(int argc,char**argv){
    ios_base::sync_with_stdio(false);cin.tie(nullptr);
    if(argc!=5)return 1;
    string human=fasta(argv[1]),protein=fasta(argv[2]),gfp=fasta(argv[3]);
    if(translate(human,0)!=protein+"*")throw runtime_error("human AR reference mismatch");
    unordered_set<u64> h=windows(human),m;
    gzFile ref=gzopen(argv[4],"rb");if(!ref)return 2;
    char line[32768];bool mouse=false;int n=0;
    string seq;
    auto consume=[&](){
        u64 ff=0,rr=0;int count=0;
        if(mouse){auto km=windows(seq);m.insert(km.begin(),km.end());n++;}
        for(char c:seq){
            int b=code(c);if(b<0){count=0;ff=rr=0;continue;}
            advance31(ff,rr,b);
            if(++count>=K)h.erase(min(ff,rr));
        }
        seq.clear();
    };
    while(gzgets(ref,line,sizeof(line))){
        if(line[0]=='>'){consume();mouse=string(line).find("|ENSMUSG00000046532.")!=string::npos;}
        else{for(int j=0;line[j] && line[j]!='\n' && line[j]!='\r';j++)seq+=line[j];}
    }
    consume();
    if(!gzeof(ref))return 3;
    gzclose(ref);
    for(auto k:windows(human))m.erase(k);
    if(n==0)return 4;
    cerr<<"Unique human windows "<<h.size()<<", mouse windows "<<m.size()<<", mouse transcripts "<<n<<"\n";
    // Candidate six-amino-acid seeds followed by exact 12- and 18-amino-acid checks.
    unordered_map<u64,vector<int>> seeds;
    constexpr u64 seed_mask=(u64(1)<<30)-1;
    for(int i=0;i+12<=(int)gfp.size();i++){
        u64 key=0;for(int j=0;j<6;j++)key=(key<<5)|(gfp[i+j]-'A');
        seeds[key].push_back(i);
    }
    auto report=[&](const string& p){
        int best=0;u64 key=0;
        for(int i=0;i<(int)p.size()-6;i++){
            key=((key<<5)|(p[i]=='*'?31:p[i]-'A'))&seed_mask;
            if(i<5)continue;
            auto it=seeds.find(key);
            if(it==seeds.end())continue;
            for(int k:it->second){
                int len=0;
                while(i-5+len<(int)p.size() && k+len<(int)gfp.size() && p[i-5+len]==gfp[k+len])len++;
                best=max(best,len);
            }
        }
        return best;
    };
    string s;int i;
    unordered_set<u64> nterm=windows(human.substr(0,1500)),cterm=windows(human.substr(1500));
    map<int,array<int,11>> out;
    while(cin>>i>>s){
        auto &z=out[i];z[0]++;
        int nh=0,nm=0,prev_h=-K,prev_m=-K,valid=0,nhn=0,nhc=0;
        u64 ff=0,rr=0;
        for(int j=0;j<(int)s.size();j++){
            int c=code(s[j]);if(c<0){valid=0;ff=rr=0;continue;}
            advance31(ff,rr,c);if(++valid<K)continue;
            u64 v=min(ff,rr);
            if(j-prev_h>=K && h.count(v)){
                nh++;prev_h=j;
                nhn+=nterm.count(v);nhc+=cterm.count(v);
            }
            if(j-prev_m>=K && m.count(v)){nm++;prev_m=j;}
        }
        z[1]+=nh>=1;z[2]+=nh>=2;z[3]+=nm>=1;z[4]+=nm>=2;
        string rev=revcomp(s);
        int g=0;
        for(int frame=0;frame<3;frame++)g=max({g,report(translate(s,frame)),report(translate(rev,frame))});
        z[5]+=g>=12;z[6]+=g>=18;
        z[7]+=nhn>=2;z[8]+=nhc>=2;z[9]+=nh>=2 && nm>=2;z[10]+=g>=30;
    }
    cout<<"i\treads\thuman_AR_1\thuman_AR_2\tmouse_Ar_1\tmouse_Ar_2\tGFP_12aa\tGFP_18aa\thuman_Nterm_2\thuman_Cterm_2\tboth_species_2\tGFP_30aa\n";
    for(auto &row:out){cout<<row.first;for(int v:row.second)cout<<"\t"<<v;cout<<"\n";}
    return 0;
}
