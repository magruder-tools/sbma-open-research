// Public mouse library identity control only. No read-level output.
#include <iostream>
#include <fstream>
#include <cassert>
#include <algorithm>
#include <array>
#include <map>
#include <set>
#include <string>
#include <vector>
#include <zlib.h>
using namespace std;
string pos,neg;
array<vector<pair<int,int>>,65536> pref;
using Matches=array<int,2>;
int nuc[256];
void setup(const char* file){
    for(int& v:nuc)v=-1;
    for(int i=0;i<4;i++)nuc[(int)string("ACGT")[i]]=i;
    ifstream f(file);
    string l;
    while(getline(f,l))if(!l.empty()&&l[0]!='>')pos+=l;
    assert(pos.size()==343);
    neg=pos;reverse(neg.begin(),neg.end());
    for(int m=0;m<2;m++){
        const string& s=m?neg:pos;
        for(int i=0;i+10<=int(s.size());i++){
            unsigned x=0;for(int k=0;k<4;k++)x=31*x+s[i+k];
            pref[x&65535].push_back({m,i});
        }
    }
}
Matches scan(const string &s){
    static const string table="KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    Matches best{0,0};
    int n=s.size();
    for(int dir=0;dir<2;dir++){
        for(int frame=0;frame<3;frame++){
            string aa;aa.reserve(n/3+2);
            for(int j=frame;j+2<n;j+=3){
                int c=0;
                for(int k=j;k<j+3;k++){
                    int a=nuc[(unsigned char)s[dir?n-k-1:k]];
                    if(a<0){c=-1;break;}
                    c=4*c+(dir?3-a:a);
                }
                aa+=c<0?'*':table[c];
            }
            for(int i=0;i+10<=int(aa.size());i++){
                unsigned x=0;
                for(int k=0;k<4;k++)x=31*x+aa[i+k];
                for(auto [m,j]:pref[x&65535]){
                    const auto& ref=m?neg:pos;
                    int k=0;
                    while(i+k<int(aa.size())&&j+k<int(ref.size())&&ref[j+k]==aa[i+k])k++;
                    best[m]=max(best[m],k);
                }
            }
        }
    }
    return best;
}
void report(int id,int block,int n,map<int,Matches>& agg){
    for(auto [k,v]:agg)
        cout<<id<<','<<block<<','<<n<<','<<k<<','<<v[0]<<','<<v[1]<<'\n';
    cout.flush();agg.clear();
}
void add(map<int,Matches>& a,const string& s){
    auto best=scan(s);
    for(int k:{10,12,14})for(int m=0;m<2;m++)a[k][m]+=best[m]>=k;
}
int main(int argc,char**argv){
    assert(argc==11);
    setup(argv[1]);
    cout<<"MLVQ_or_reference,block,records,min_aa,marker_hits,reversed_hits\n";
    map<int,Matches> agg;
    char buf[8192];
    // Reference diagnostic examines every transcript on both strands.
    gzFile ref=gzopen(argv[2],"rb");assert(ref);
    string seq;
    int nt=0;
    while(gzgets(ref,buf,sizeof buf)){
        if(buf[0]=='>'){
            if(!seq.empty()){add(agg,seq);++nt;seq.clear();}
        }else seq+=string(buf).substr(0,string(buf).find_first_of("\r\n"));
    }
    if(!seq.empty()){add(agg,seq);++nt;}
    assert(gzeof(ref)&&nt==142604);gzclose(ref);
    report(0,0,nt,agg);
    for(int m=0;m<8;m++){
        gzFile f=gzopen(argv[3+m],"rb");assert(f);
        for(int b=1;b<=2;b++){
            for(int i=0;i<900000;i++){
                bool ok=gzgets(f,buf,sizeof buf)&&buf[0]=='@'&&gzgets(f,buf,sizeof buf);
                assert(ok);
                string s(buf);
                assert(s.size()==51);s.resize(50);
                add(agg,s);
                ok=gzgets(f,buf,sizeof buf)&&buf[0]=='+'&&gzgets(f,buf,sizeof buf);
                assert(ok);
            }
            report(m+45,b,900000,agg);
        }
        gzclose(f);
    }
}
