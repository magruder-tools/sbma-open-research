// Conditional demonstration for Kim Fig 1. A score is a sum of rank distances
// over inversions, equal to half the sum of squared rank displacements.
// Read n and then a square matrix of relative losses, columns are loss labels,
// rows are baselines ordered from smallest to largest. Never emit linked rows.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <cmath>
using namespace std;
constexpr int cap=13;
int n,insert_at;
double ratio[cap][cap];
int assign_col[cap];
unsigned char add[cap][cap][cap][cap];
array<uint64_t, 456> h{};
template<int I> inline void visit(unsigned free_set,int score) {
    if constexpr(I==cap) {h[score]++;return;}
    else {
        if(I==n){h[score]++;return;}
        unsigned todo=free_set;
        while(todo){
            unsigned bit=todo&(-todo);
            todo^=bit;
            int j=__builtin_ctz(bit);
            if(ratio[I][j]>1)continue;
            int s=score;
            for(int k=0;k<I;++k)s+=add[I][j][k][assign_col[k]];
            assign_col[I]=j;
            visit<I+1>(free_set^bit,s);
        }
    }
}
int main(){
    if(!(cin>>n>>insert_at) || n>cap || n<2 || insert_at<0 || insert_at>n)return 1;
    // insert_at=0 leaves the original ranks. Other values fix one nonpositive
    // loss after insert_at positive baselines (only rank order is used).
    const int size=n+(insert_at>0);
    for(int i=0;i<n;++i)for(int j=0;j<n;++j)
        if(!(cin>>ratio[i][j]) || !isfinite(ratio[i][j]) || ratio[i][j]<=0)return 2;
    for(int i=0;i<n;++i)for(int j=0;j<n;++j)
        for(int k=0;k<i;++k)for(int l=0;l<n;++l){
            if(l!=j && abs(ratio[i][j]-ratio[k][l])<1e-12)return 3;
            add[i][j][k][l]=ratio[k][l]>ratio[i][j]?i-k+int(k<insert_at && insert_at<=i):0;
        }
    visit<0>((1u<<n)-1,insert_at*(insert_at+1)/2);
    for(int s=0;s<=size*(size*size-1)/6;++s)cout<<s<<" "<<h[s]<<"\n";
}
