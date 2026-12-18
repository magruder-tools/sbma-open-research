// A synthetic evidence probe for the public GangSTR v2.5 statistical classes.
// Input consists entirely of class-level integers. No genomic files are used.
#include "src/likelihood_maximizer.h"
#include <cfenv>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>
using namespace std;

// Optional numerical sensitivity only. The primary build links the tag's mathops.cpp.
#ifdef EXACT_SUM
double fast_log_sum_exp(double x, double y) {
    return max(x,y)+log1p(exp(-abs(x-y)));
}
#endif

static void check(bool ok) { if (!ok) throw runtime_error("caller operation failed"); }

static SampleProfile gaussian(int size, int mu, int sd, int cov) {
    SampleProfile p{};
    p.coverage = cov;
    p.dist_mean = mu;
    p.dist_sdev = sd;
    for (int j=0; j<size; ++j) {
        p.dist_pdf.push_back(gsl_ran_gaussian_pdf(j-mu,sd));
        p.dist_cdf.push_back(gsl_cdf_gaussian_P(j-mu,sd));
    }
    p.dist_cdf.back() = 1;
    return p;
}

int main(int argc, char** argv) {
    check(argc==2);
    ofstream prof(argv[1]);
    check(bool(prof));
    prof<<setprecision(15)<<"test\trepeats\tother\tnegative_log_likelihood\tdelta_from_best\n";
    cout<<setprecision(15);
    cout<<"test\tlower\tupper\tN\ta\tb\tDP\tenclosing\tFRR\tNLL\tQ\tQ_resummed\tH\trow_delta\tdummy_delta\tinvalid_or_divzero\tci1_low\tci1_high\tci2_low\tci2_high\n";
    string row;
    while (getline(cin,row)) {
        if (row.empty() || row.at(0)=='#') continue;
        istringstream in(row);
        string id,sex,chrom,kind;
        int mu,sd,cov,ref,ploidy,rdmode,usecov,upper,boots;
        check(bool(in>>id>>sex>>chrom>>ploidy>>rdmode>>usecov>>mu>>sd>>cov>>ref>>upper>>boots));
        const int r=75, m=3;
        Options o;
        o.genome_wide=false;
        o.use_cov=usecov;
        o.use_off=false;
        o.read_prob_mode=rdmode;
        o.ploidy=ploidy;
        SampleProfile p=gaussian(o.dist_distribution_size,mu,sd,cov);
        LikelihoodMaximizer lm(o,p,r,sex);
        int data,n;
        while (in>>kind>>data>>n) for (int i=0; i<n; i++) {
            if (kind=="E") lm.AddEnclosingData(data);
            else if (kind=="F") lm.AddFRRData(data);
            else if (kind=="S") lm.AddSpanningData(data);
            else if (kind=="B") lm.AddFlankingData(data);
            else throw runtime_error("unknown evidence type");
        }
        STRLocusInfo info{-1,o.stutter_up,o.stutter_down,o.stutter_p};
        lm.SetLocusParams(info,cov,r,m,ref,chrom);
        check(lm.InferGridSize());
        int low,high,a,b;
        lm.GetGridSize(&low,&high);
        if (upper) high=upper;
        lm.SetGridSize(low,high);
        double nll,Q;
        feclearexcept(FE_ALL_EXCEPT);
        check(lm.OptimizeLikelihood(false,o.ploidy,0,0,&a,&b,&nll));
        check(lm.GetQScore(a,b,&Q));
        bool ex=fetestexcept(FE_DIVBYZERO|FE_INVALID)!=0;
        check(a>0 && isfinite(nll) && isfinite(Q));
        // Independent re-sum of the actual score grid. Does not alter the caller.
        long double sum=0,hap=0;
        double delta=0,delta0=0;
        vector<double> score(high+1,numeric_limits<double>::infinity());
        vector<int> other(high+1,0);
        for (int i=low; i<=high; i++) {
            double base,zero;
            check(lm.GetGenotypeNegLogLikelihood(i,low,false,&base));
            if (b==0) {
                check(lm.GetGenotypeNegLogLikelihood(i,0,false,&zero));
                delta0=max(delta0,abs(base-zero));
                hap+=exp(nll-zero);
                score[i]=zero;
            }
            for (int j=low; j<=high; j++) {
                double v;
                check(lm.GetGenotypeNegLogLikelihood(i,j,false,&v));
                check(isfinite(v));
                sum+=exp(nll-v);
                delta=max(delta,abs(base-v));
                if (b!=0 && i<=j && v<score[j]) { score[j]=v; other[j]=i; }
            }
        }
        for (int j=low; j<=high; ++j)
            prof<<id<<'\t'<<j<<'\t'<<other[j]<<'\t'<<score[j]<<'\t'<<score[j]-nll<<'\n';
        double lo1=-1,hi1=-1,lo2=-1,hi2=-1,s1,s2;
        if (boots) {
            Locus loc;
            check(lm.GetConfidenceInterval(a,b,loc,&lo1,&hi1,&lo2,&hi2,&s1,&s2));
        }
        cout<<id<<'\t'<<low<<'\t'<<high<<'\t'<<high-low+1<<'\t'<<a<<'\t'<<b
            <<'\t'<<lm.GetReadPoolSize()<<'\t'<<lm.GetEnclosingDataSize()<<'\t'<<lm.GetFRRDataSize()
            <<'\t'<<nll<<'\t'<<Q<<'\t'<<(a==b?1:2)/sum<<'\t'<<(b==0?1/hap:-1)
            <<'\t'<<delta<<'\t'<<(b==0?delta0:-1)<<'\t'<<ex
            <<'\t'<<lo1<<'\t'<<hi1<<'\t'<<lo2<<'\t'<<hi2<<'\n';
    }
}
