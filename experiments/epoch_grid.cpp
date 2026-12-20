// D2f. Integrate both levels under a translation-invariant location prior.
// All-missing levels are integrated separately. Strict double arithmetic.
#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <vector>

namespace {
using Vec = std::vector<double>;
constexpr double pi = 3.1415926535897932384626;

int read_one(const double* y, const double* confidence, int m,
             double s, double step, double phase, double margin, double* out) {
    const double sd = std::sqrt(s);
    double mid = 0.;
    for (int k=0; k<m; ++k) {
        if (!std::isfinite(y[k]) || !(std::abs(confidence[k])<=1.)) return 2;
        mid += y[k];
    }
    mid /= m;
    Vec w(m);
    double sum2 = 0., old = 1., current = 1.;
    for (int k=0; k<m; ++k) {
        w[k] = (y[k]-mid)/sd;
        sum2 += w[k]*w[k];
        old *= .5*(1+confidence[k]);
        current *= .5*(1-confidence[k]);
    }
    const auto range = std::minmax_element(w.begin(),w.end());
    const double lo = std::floor((*range.first-margin)/step-phase);
    const double hi = std::ceil((*range.second+margin)/step-phase);
    if (!std::isfinite(lo) || !std::isfinite(hi) || hi-lo>4095. || hi<=lo) return 3;
    const int n = static_cast<int>(hi-lo)+1;
    Vec pos(n), full0(n,1.), full1(n,1.), prior(2*n), part(n);
    Vec a(n*m),b(n*m);
    for (int i=0; i<2*n; ++i) {
        const double x = (i-n)*step;
        prior[i] = std::exp(-.25*s*x*x);
    }
    for (int i=0; i<n; ++i) {
        const double x = pos[i] = (lo+i+phase)*step;
        for (int k=0; k<m; ++k) {
            const double d = x-w[k];
            const double density = .5*std::exp(-.5*d*d);
            full0[i] *= a[k*n+i] = (1-confidence[k])*density;
            full1[i] *= b[k*n+i] = (1+confidence[k])*density;
        }
    }
    // The two homogeneous allocations have exact mean zero on this scale.
    const double z = 2*pi*std::sqrt(2./(m*s))*std::exp(-.5*sum2);
    long double t0 = (old+current)*z;
    long double t1 = 0.;
    long double t2 = z*((old+current)/m+2*old/s);
    for (int i=0; i<n; ++i) {
        std::fill(part.begin(),part.end(),1.);
        for (int k=0; k<m; ++k) {
            const double u = a[k*n+i];
            const double* v = &b[k*n];
            for (int j=0; j<n; ++j)
                part[j] *= u+v[j];
        }
        double row = 0.;
        for (int j=0; j<n; ++j) {
            // Every exact remainder is nonnegative.
            row += prior[j+n-i]*std::max(0.,(part[j]-full0[i])-full1[j]);
        }
        row *= step*step;
        t0 += row;
        t1 += pos[i]*row;
        t2 += pos[i]*pos[i]*row;
    }
    if (!(t0>1.e-240L && std::isfinite(t0))) return 4;
    const long double mean = t1/t0, var = t2/t0-mean*mean;
    out[0] = mid+sd*mean;
    out[1] = var*s;
    out[2] = n;
    if (!std::isfinite(out[0]) || !(out[1]>0 && std::isfinite(out[1]))) return 5;
    return 0;
}
}

extern "C" int epoch_grid(int cases, int m, const double* values, const double* h,
                          double s, double precision, double phase, double margin, double* out) {
    if (m<1 || m>64 || cases<1 || cases>1000000 || !(s>=1.e-5 && s<=10.)
        || !(precision>=1 && precision<=5) || !(phase>=0 && phase<1)
        || !(margin>=8 && margin<=20)) return 1;
    const double step = 1./(precision*std::sqrt(m+s));
    try {
        for (int i=0; i<cases; ++i) {
            int r = read_one(values+i*m,h+i*m,m,s,step,phase,margin,out+i*3);
            if (r) return r;
        }
    } catch (const std::bad_alloc&) {return 6;}
    return 0;
}
