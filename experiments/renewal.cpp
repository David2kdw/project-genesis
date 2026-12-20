// Generate positive-count transitions for several one-mark policies at once.
// Each worker owns all output rows for a set of starting counts.
// There is no approximation by diffusion or by independent sign marginals.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace {
struct Interval { int lo, hi; };

Interval mass(int n, double p, double cutoff, double* a) {
    const int mode = std::min(n,static_cast<int>((n+1)*p));
    int lo = mode, hi = mode;
    a[mode]=1.;
    double s = 1.;
    if (p>0.) {
        const double r = (1-p)/p;
        while (lo>0) {
            const double w = a[lo]*lo*r/(n-lo+1);
            if (w<=cutoff) break;
            a[--lo] = w;
            s += w;
        }
    }
    if (p<1.) {
        const double r = p/(1-p);
        while (hi<n) {
            const double w = a[hi]*(n-hi)*r/(hi+1);
            if (w<=cutoff) break;
            a[++hi] = w;
            s += w;
        }
    }
    for (int i=lo;i<=hi;++i) a[i] /= s;
    return {lo,hi};
}
}

// Each of 2*cases rows of params has (match, intercept, output term, uniform term).
extern "C" int renewals(int k, double high, double low, int cases,
                         const double* params, double cutoff, double* output) {
    if(k<1 || k>8192 || cases<1 || cases>20 || !(high>low && low>0.0)
       || cutoff<0. || cutoff>1e-10) return 1;
    const std::int64_t length = 2*k;
    const std::int64_t states = length*length;
    for(int i=0; i<2*cases; ++i)
        if (!(params[4*i]>=0. && params[4*i]<=1.)) return 2;
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic,8)
    #endif
    for (int n=1;n<=k;++n) {
        std::vector<double> fill(k+1), action((n+1)*2*cases);
        std::vector<double*> rows(2*cases);
        std::vector<Interval> bounds(2*cases);
        for (int i=0; i<2*cases; ++i) {
            rows[i] = output+states*(i/2)+length*(n-1+k*(i%2));
            std::fill(rows[i],rows[i]+length,0.);
            bounds[i]=mass(n,params[4*i],cutoff,action.data()+i*(n+1));
        }
        for(int a=0;a<=n;++a) {
            const double total = high*a+low*(n-a);
            auto range=mass(k,-std::expm1(-total/k),cutoff,fill.data());
            const double weighted = high*a/total;
            const double uniform = static_cast<double>(a)/n;
            for(int i=0; i<2*cases; ++i) {
                if (a<bounds[i].lo || a>bounds[i].hi) continue;
                const double w=action[i*(n+1)+a];
                double* row = rows[i];
                const double good = params[4*i+1]+params[4*i+2]*weighted+params[4*i+3]*uniform;
                double x=w*good, y=w*(1-good);
                for(int j=std::max(1,range.lo);j<=range.hi;++j) {
                    row[j-1] += x*fill[j];
                    row[j+k-1] += y*fill[j];
                }
            }
        }
    }
    return 0;
}
