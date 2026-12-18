// Independent exact, full-pair check in GSE193539. Direct counting of the rectangle in each tile.
// Output only aggregate per-run-pair counts. The data are public laboratory mouse libraries.
#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <string>
#include <bitset>
#include <map>
#include <unordered_map>
#include <array>
#include <iomanip>
#include <cassert>
#include <zlib.h>
using namespace std;
struct Spot{int run,tile,x,y;};
struct Seen{Spot a,b;int n=0;};
struct Pos{vector<int>x,y;};
map<pair<int,int>,Pos> pos;
vector<string> names;
vector<char> groups;
bool quality(const char* x){
    int c[4]={};
    int h=0;
    bitset<4096> words;
    for(int i=0;i<151;i++){
        int b;
        switch(x[i]){case 'A': b=0;break;case 'C':b=1;break;case 'G':b=2;break;case 'T':b=3;break;default: return false;}
        if(++c[b]>67)return false;
        h=((h<<2)+b)&4095;
        if(i>=5)words.set(h);
    }
    return words.count()>=60;
}
void line(gzFile f,char* b){
    if(!gzgets(f,b,512)){cerr<<"unexpected FASTQ end\n";exit(2);}
}
void scan(string fn,int id,int start,unordered_map<string,Seen>& m){
    gzFile a=gzopen((fn+"_1").c_str(),"rb"),b=gzopen((fn+"_2").c_str(),"rb");assert(a&&b);
    char h[512],g[512],x[512],y[512],buf[512];
    for(int i=1;i<=start+100000;i++){
        line(a,h);line(a,x);line(a,buf);line(a,buf);
        line(b,g);line(b,y);line(b,buf);line(b,buf);
        if(i<=start)continue;
        Spot p;p.run=id;
        string header=string(h),second=string(g);
        string pre="@"+names[id]+"."+to_string(i)+" A01083:33:HMY5CDRXX:1:";
        assert(header.find(pre)==0&&second.find(pre)==0&&header.size()==second.size());
        assert(header.substr(0,header.size()-2)==second.substr(0,second.size()-2));
        assert(sscanf(h+pre.size(),"%d:%d:%d",&p.tile,&p.x,&p.y)==3);
        auto &r=pos[{id,p.tile}];r.x.push_back(p.x);r.y.push_back(p.y);
        assert(x[151]=='\n'&&y[151]=='\n');
        if(!quality(x)||!quality(y))continue;
        // The screens depend only on sequence, so removing before frequency tabulation is equivalent.
        string key=string(x,151)+string(y,151);
        auto &z=m[key];
        if(z.n==0)z.a=p;else if(z.n==1)z.b=p;
        ++z.n;
    }
    gzclose(a);gzclose(b);
}
struct Tally{
    long n=0,same=0;
    long close[5]={};
    double e500=0,e2500=0;
};
pair<double,double> countnear(Spot a,int run){
    auto &p=pos.at({run,a.tile});
    int small=0,large=0;
    for(size_t i=0;i<p.x.size();i++){
        int v=max(abs(p.x[i]-a.x),abs(p.y[i]-a.y));
        small+=(v<=500);large+=(v<=2500);
    }
    int skip=(run==a.run);
    double n=double(p.x.size())-skip;
    return {(small-skip)/n,(large-skip)/n};
}
int main(int argc,char**argv){
    assert(argc==3);
    ifstream f(argv[1]);assert(f);
    string r,file;char letter;
    unordered_map<string,Seen> m;
    m.reserve(1300000);
    int start=stoi(argv[2]);
    while(f>>r>>letter>>file){
        names.push_back(r);groups.push_back(letter);
        scan(file,names.size()-1,start,m);
    }
    assert(names.size()==12);
    map<pair<int,int>,Tally> result;
    for(auto &it:m){
        if(it.second.n!=2)continue;
        Spot a=it.second.a,b=it.second.b;
        int i=a.run,j=b.run;
        if(make_pair(groups[i],names[i])>make_pair(groups[j],names[j]))swap(i,j);
        auto &v=result[{i,j}];v.n++;
        if(a.tile!=b.tile)continue;
        ++v.same;
        int d=max(abs(a.x-b.x),abs(a.y-b.y)),t=0;
        for(int cutoff:{100,500,1000,2500,5000})v.close[t++]+=d<=cutoff;
        if(i!=j){
            auto l=countnear(a,b.run),u=countnear(b,a.run);
            v.e500+=(l.first+u.first)/2;
            v.e2500+=(l.second+u.second)/2;
        }
    }
    cout<<setprecision(14)<<"first,second,pairs,same,near100,near500,near1000,near2500,near5000,exp500,exp2500\n";
    for(auto &[key,v]:result){
        cout<<names[key.first]<<','<<names[key.second]<<','<<v.n<<','<<v.same;
        for(auto c:v.close)cout<<','<<c;
        cout<<','<<v.e500<<','<<v.e2500<<'\n';
    }
}
