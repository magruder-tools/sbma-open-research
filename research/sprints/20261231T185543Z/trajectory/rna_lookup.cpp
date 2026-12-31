// Optional fixed-length transcript reference cross-check for marker_reads.py.
// Report exact matches by position and integer ID, with no reads or sequences exported.
#include <array>
#include <unordered_map>
#include <cstdint>
#include <cstring>
using namespace std;
static constexpr unsigned K=31, P=22;
static constexpr uint64_t mask=(uint64_t(1)<<(2*K))-1;
struct Words {
    array<unsigned char,256> code;
    array<unsigned char,1<<P> possible;
    unordered_map<uint64_t, int> full;
    Words(){
        code.fill(4);
        code['A']=0;code['C']=1;code['G']=2;code['T']=3;
        possible.fill(0);
        full.reserve(420000);
    }
    int key(const char *s,int id){
        uint64_t a=0;
        for(unsigned j=0;j<K;j++){
            unsigned f=code[static_cast<unsigned char>(s[j])];
            if(f==4)return -1;
            a=(a<<2)|f;
        }
        possible[a&((1<<P)-1)]=1;
        return full.emplace(a,id).second?1:0;
    }
    int hits(const char *s,int n,int *pairs){
        uint64_t a=0;
        unsigned used=0;
        int c=0;
        for(int i=0;i<n;i++){
            unsigned v=code[static_cast<unsigned char>(s[i])];
            if(v==4){used=0;a=0;continue;}
            a=((a<<2)|v)&mask;
            if(++used>=K&&possible[a&((1<<P)-1)]){
                auto it=full.find(a);
                if(it!=full.end()){
                    pairs[c++]=i;
                    pairs[c++]=it->second;
                }
            }
        }
        return c;
    }
};
extern "C" {
    Words *create_index(){return new Words();}
    void drop_index(Words *p){delete p;}
    int add_marker(Words *p,const char *s,int id){return p->key(s,id);}
    int count_markers(Words*p,const char *s,int n,int *a){return p->hits(s,n,a);}
}
