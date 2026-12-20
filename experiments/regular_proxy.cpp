// Approximation. The complete grouped sampler is in regular.cpp.
#include <numpy/random/distributions.h>
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {
using I=std::int64_t;
constexpr double kappa=11./12.;
inline double unit(double x) { return std::clamp(x,0.,1.); }
}

extern "C" int regular_approx(void* generator,int positive,I K,const double* par,
                              int worlds,int nt,const I* times,double* out) {
    if(!generator || worlds<=0 || K<=0 || nt<1) return 1;
    auto* rng=reinterpret_cast<bitgen_t*>(generator);
    const double a=par[0],b=par[1],q=par[2],same=par[3],gain=par[4];
    for(int m=0;m<worlds;m++) {
        double x=.35,y=.35;
        double s[9]{},r[9]{};
        int at=0;
        for(I t=1;t<=times[nt-1];t++) {
            if(x>0.) {
                const double e=kappa*y,g=a+b*e,L=x*g;
                const double f=-std::expm1(-L),miss=1.-f;
                const double var=g+gain*(q+(same-q)*e)-g*g;
                const double V=x*var-b*b*x*x*kappa*kappa*y*(1.-y);
                const double U=miss*miss*V+miss*(f-miss*L);
                if(U<0. || !(f>0.)) return 2;
                double visible=kappa;
                if(positive) {
                    double H=x*var/36.-b*b*x*x*y/(36.*36.*36.);
                    double D=H/(L*L)+(1.-f/L)/(36.*f);
                    double sd=18.*std::sqrt(D/K);
                    for(int j=0;j<9;j++) {
                        const double z=s[j];
                        double v=kappa+z*r[j]/36.;
                        visible+=z*r[j]/(36.*9.);
                        double mean=z+b*y*(1.-z*z)*r[j]/(36.*(a+b*y*v));
                        double draw=sd*std::sqrt(1.-z*z)*random_standard_normal(rng);
                        s[j]=std::clamp(mean+draw,-1.,1.);
                        r[j]=z;
                    }
                }
                double mean=-std::expm1(-x*(a+b*y*visible));
                y=x;
                x=unit(mean+std::sqrt(U/K)*random_standard_normal(rng));
                if(!std::isfinite(x)) return 3;
            } else t=times[at];
            if(t==times[at]) {
                *out++=x;
                ++at;
            }
        }
        if(at!=nt) return 4;
    }
    return 0;
}
