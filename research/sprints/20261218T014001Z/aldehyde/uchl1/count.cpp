// P59d. Independent Matrix Market text reader for these 10x gene matrices.
// Build: c++ -std=c++17 -O2 count.cpp -o count
// Pass the decompressed feature table as argv[1], decompressed matrix on stdin.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

static void check(bool ok) {
    if (!ok) throw runtime_error("Unexpected Matrix Market or feature file");
}

#include <fstream>
int main(int argc, char** argv) {
    check(argc == 2);
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    string line, id, gene, type;
    ifstream table(argv[1]);
    vector<int> mt(1);
    while (getline(table,line)) {
        istringstream s(line);
        check(bool(getline(s,id,'\t')) && bool(getline(s,gene,'\t')) && bool(getline(s,type)));
        mt.push_back(gene.rfind("mt-",0) == 0);
    }
    check(count(mt.begin(),mt.end(),1) == 13);
    check(bool(getline(cin,line)) && line.rfind("%%MatrixMarket matrix coordinate integer general",0)==0);
    while (cin.peek()=='%') getline(cin,line);
    int nr,nc,nnz;
    check(bool(cin >> nr >> nc >> nnz));
    check(nr+1==int(mt.size()) && nc>=1 && nc<10000 && nnz>0);
    vector<int> genes(nc+1),one(nr+1),val(nr+1),last(nr+1);
    vector<int64_t> umi(nc+1),mito(nc+1);
    int m=0;
    for (int i=0;i<nnz;i++) {
        int g,c,x;
        check(bool(cin >> g >> c >> x));
        check(1<=g && g<=nr && c>=m && c>0 && c<=nc && x>0 && c!=last[g]);
        m=c;
        last[g]=c;
        genes[c]++;
        umi[c]+=x;
        if (mt[g]) mito[c]+=x;
        if (one[g]==0) {one[g]=c; val[g]=x;} else one[g]=-1;
    }
    check(m==nc && !(cin >> line));
    cout<<nc;
    for (int drop=0;drop<=1;drop++) {
        if (drop) for (int g=1;g<=nr;g++) if (one[g]>0) {
            int c=one[g];
            genes[c]--;
            umi[c]-=val[g];
            if (mt[g]) mito[c]-=val[g];
        }
        int ok=0,cap=0;
        for (int c=1;c<=nc;c++) {
            check(umi[c]>0);
            if (10*mito[c]>umi[c]) continue;
            ok++;
            if (genes[c]>=300 && genes[c]<=4000) cap++;
        }
        cout<<" "<<ok<<" "<<cap;
    }
    cout<<"\n";
}
