// Positivity-preserving splitting for the two-type diffusion.
// The only stochastic substep is the exact critical Feller transition.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numpy/random/distributions.h>

namespace {
struct Pair { double p,n; };

void mix(Pair& x,double weight) {
    double p = (1-weight)*x.p+weight*x.n;
    x.n = (1-weight)*x.n+weight*x.p;
    x.p = p;
}

void self(Pair& x, double c) {
    x.p /= 1+c*x.p;
    x.n /= 1+c*x.n;
}

void cross(Pair& x, double c) {
    // dp=dn=-c*p*n over unit time. The difference is invariant.
    const bool p_bigger = x.p>=x.n;
    double& hi = p_bigger ? x.p : x.n;
    double& lo = p_bigger ? x.n : x.p;
    double gap = hi-lo;
    if (lo==0) return;
    if (gap==0) {
        lo /= 1+c*lo;
    } else {
        double loss = -std::expm1(-c*gap);
        lo *= (1-loss)/(1+lo*loss/gap);
    }
    hi = lo+gap;
}

struct Flow {
    double weight, within, across;
    Flow(double c,double b,double eta,double dt)
        : weight(-.5*std::expm1(-.25*eta*dt)),
          within(.25*(c-b)*dt), across(.5*(c+b)*dt) {}
    void half(Pair& x) const {
        mix(x,weight);
        self(x,within);
        cross(x,across);
        self(x,within);
        mix(x,weight);
    }
};

double branch(bitgen_t* g,double mass,double scale) {
    if (mass==0) return 0;
    double mean = mass/scale;
    if (!(mean>=0 && mean<1.e18)) return std::numeric_limits<double>::quiet_NaN();
    auto number = random_poisson(g,mean);
    return number>0 ? random_standard_gamma(g,static_cast<double>(number))*scale : 0.;
}

// q exp(q) E1(q), tabulated at equally spaced log2 q with 512 bins per octave.
double slope(double q,const double* table) {
    if (!(q>0)) return 0.;
    double z = std::log2(q);
    if (z>=48) return 1.;
    if (z<=-48) return q*(-std::log(q)-.57721566490153286);
    double t = 512*(z+48);
    auto k = static_cast<int>(t);
    if (k>=49152) return table[49152];
    return table[k]+(t-k)*(table[k+1]-table[k]);
}

// b times the occupation integrand for the excess above the balanced lifetime.
double cost(Pair x,double c,double b,double variance,const double* table) {
    double y = x.p+x.n;
    if (y==0.) return 0.;
    double ratio = (x.p-x.n)/y;
    return (b/c)*ratio*ratio*slope(c*y*y/variance,table);
}
} // namespace

extern "C" int simulate_exchange(bitgen_t* gen,int trials,const double* params,
        const double* table,int n_checks,const double* checks,double* summary,double* trace) {
    double c=params[0],b=params[1],v=params[2],eta=params[3];
    double t0=params[4],max_step=params[5],growth=params[6];
    Flow main(c,b,eta,max_step);
    for (int i=0;i<trials;++i) {
        double t=t0;
        Pair x{params[7],params[8]};
        double acc=params[9], prior=cost(x,c,b,v,table);
        int steps=0,k=0;
        while (x.p+x.n>0.) {
            if (++steps>50000000) return 1;
            double dt=t0>0. ? std::min(max_step,growth*t) : max_step;
            // Land exactly on observation times, avoiding a spurious tiny step.
            bool checkpoint=k<n_checks && checks[k]-t<=dt*(1+1.e-9);
            if (checkpoint) dt=checks[k]-t;
            if (!(dt>0 && t+dt>t)) return 2;
            const Flow& f=dt==max_step ? main : Flow(c,b,eta,dt);
            f.half(x);
            double mass=x.p+x.n,scale=.5*v*dt;
            x.p=branch(gen,x.p,scale);
            x.n=branch(gen,x.n,scale);
            if (!(x.p>=0 && x.n>=0 && std::isfinite(x.p+x.n))) return 3;
            f.half(x);
            if (!(x.p>=0 && x.n>=0 && std::isfinite(x.p+x.n))) return 4;
            double now=cost(x,c,b,v,table);
            acc += .5*dt*(prior+now);
            prior=now;
            if (checkpoint) {
                int index=2*(i*n_checks+k);
                trace[index]=x.p;
                trace[index+1]=x.n;
            }
            if (x.p+x.n==0.) {
                // Conditional extinction within a noise substep. CDF through s
                // for the total before conditioning is exp(-2*mass/(v*s)).
                double rate=mass/scale;
                summary[5*i]=t;
                summary[5*i+1]=t+dt;
                summary[5*i+2]=t+dt*rate/(rate+random_standard_exponential(gen));
                summary[5*i+3]=acc;
                summary[5*i+4]=steps;
                break;
            }
            t=checkpoint ? checks[k++] : t+dt;
        }
    }
    return 0;
}

extern "C" int split_test(bitgen_t* gen,int trials,const double* params,
                           const double* table,double* out) {
    Flow f(params[0],params[1],params[3],params[5]);
    Pair x{params[7],params[8]};
    f.half(x);
    for (int i=0;i<trials;++i) {
        out[i*5]=x.p; out[i*5+1]=x.n;
        out[i*5+2]=branch(gen,x.p,.5*params[2]*params[5]);
        out[i*5+3]=branch(gen,x.n,.5*params[2]*params[5]);
        out[i*5+4]=slope(std::exp2(-60.+120.*i/trials),table);
    }
    return 0;
}
