// In-memory prefilter for exact short seeds from an annotated reference.
// The caller confirms every candidate using complete alignment to the reference anchor.
#include <cstdint>
#include <cstring>
extern "C" void candidates(const unsigned char* seq, int n, int length,
                            const unsigned char* present, unsigned char* result){
    unsigned char code[256];
    std::memset(code,4,256);
    code['A']=0;code['C']=1;code['G']=2;code['T']=3;
    for(int i=0;i<n;i++,seq+=length){
        unsigned k=0;int good=0;
        result[i]=0;
        for(int j=0;j<length;j++){
            int b=code[seq[j]];
            if(b>3){k=0;good=0;continue;}
            k=((k<<2)|b)&1048575u;
            if(++good>=10 && present[k]){result[i]=1;break;}
        }
    }
}
