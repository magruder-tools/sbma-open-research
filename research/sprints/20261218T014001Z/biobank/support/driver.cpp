// Aggregate integer score fixtures only. No sequence or alignment files.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <stack>
#include <unordered_set>
#include <vector>
using std::vector;
using std::unordered_set;

struct StrAlign {
    enum class Type {kSpanning,kFlanking,kInRepeat,kOutside};
    Type category;
    int touched, points;
    int score() const {return points;}
    Type type() const {return category;}
    int numMotifs() const {return touched;}
    int numIndels() const {return 0;}
};

struct AlignMatrix {
    int n, partial;
    int numReads() const {return 2*n;}
    StrAlign getAlign(int j, int k) const {
        if (j%2) return {StrAlign::Type::kOutside,0,375};
        const int removed = j==0 ? 3*std::max(19-k,0)+partial*(k<20)
                                 : 3*std::max(18-k,0);
        return {StrAlign::Type::kFlanking, std::min(k,j==0?20:18), 375-5*removed};
    }
    StrAlign getBestAlign(int j) const {return getAlign(j,20);}
    void remove(int) {std::abort();}
};

struct RepeatGenotype {
    int motif, k, lo, hi;
    RepeatGenotype(int m, vector<int> a): motif(m),k(a.at(0)),lo(k),hi(k) {assert(a.size()==1);}
    int repeatUnitLen() const {return motif;}
    int shortAlleleSizeInUnits() const {return k;}
    void setShortAlleleSizeInUnitsCi(int a,int b) {lo=std::min(k,a); hi=std::max(k,b);}
};
double getLogSum(double a, double b) {
    return std::max(a,b)+std::log1p(std::exp(-std::abs(a-b)));
}
// CHECKED SECTIONS

int main() {
    using T=StrAlign::Type;
    for (int p=1;p<=3;++p) for (int n : {70,80,100,125,150,175,250}) {
        AlignMatrix mat{n,p};
        const auto span = countAligns(T::kSpanning,mat);
        const auto flank = countAligns(T::kFlanking,mat);
        const auto irr = countAligns(T::kInRepeat,mat);
        filter(mat);
        assert(span.begin()==span.end() && irr.begin()==irr.end() && flank.countOf(20)==1 && flank.countOf(18)==n-1);
        const auto candidates = getAlleleCandidates(75,3,mat);
        assert(candidates.size()==1 && *candidates.begin()==20);
        FragLogliks model(3,75,300,&mat);
        OneAlleleGenotyper caller(3,getTopFragLogliks(model,candidates),&model);
        const auto result=caller.genotype(candidates);
        auto source=determineSupportType(span,flank,result.k);
        std::cout << n << ' ' << p << ' ' << result.k << ' ' << result.lo << ' ' << result.hi
                  << ' ' << source
                  << ' ' << countConsistentReads(flank,result.k)
                  << ' ' << countConsistentReads(irr,result.k) << '\n';
        if (p==1 && n==100) assert(result.k==19 && source==ReadType::kRepeat);
        if (p==1 && n==70) assert(result.k==20 && source==ReadType::kFlanking);
    }
}
