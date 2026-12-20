// Deterministic transfer for a clipped half normal. All times are whole updates.
// Accumulate the clustered and independent terminal predictions on the same grid.
#include <cmath>
#include <vector>
#include <algorithm>

namespace {
double survival(double x) { return x>40. ? 1. : -std::expm1(-x); }
}

extern "C" int terminal_clock(const double* params, int q, const double* bias,
                              int last, double* out) {
    const double a=params[0], theta=params[1], Bstar=params[2], B=params[3],
                 K=params[4], c=params[5];
    if (!(a>0 && a<1 && theta>0 && 0<B && B<Bstar && K>0 && c>0 && c<=1.)) return 1;
    const bool truncate_high=(c*K*theta>40.);
    std::vector<int> tails(last+1,0);
    std::fill(out,out+2*(last+1),0.);
    for (int l=0;l<q;++l) {
        double n=theta, m=theta, s=bias[l], w=0.;
        for (int i=0;i<=last;++i) {
            const double y=K*n;
            const double b=B*(1.+s*w/3.);
            if (!(n>=0. && n<=1. && s>=0. && s<1.+1.e-12)) return 2;
            // Two successive positive high states stay above theta on this slice.
            if (truncate_high && n>=theta && m>=theta && b>Bstar+1.e-12) {
                ++tails[i];
                break;
            }
            // Both below the subcritical barrier. The omitted tail is pointwise tiny.
            if (y<1.e-22 && a+4.*B*std::max(m,n)/3.<1.) break;
            out[2*i]+=survival(c*y);
            out[2*i+1]+=survival(y);
            const double x=n*(a+b*m);
            const double f=B*m/(3.*(a+B*m));
            const double next=-std::expm1(-(2.*x+std::expm1(-x)));
            const double sign=(s+f*w)/(1.+f*s*w);
            m=n; n=next; w=s; s=std::min(sign,1.);
        }
    }
    int full=0;
    for (int i=0;i<=last;++i) {
        full+=tails[i];
        for (int j=0;j<2;++j) out[2*i+j]=(out[2*i+j]+full)/q;
    }
    return 0;
}
