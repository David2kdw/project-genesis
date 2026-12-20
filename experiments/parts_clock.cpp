// H4g. Spatial generator on atan(X), and an independent linear oscillator.
// Both start at the scalar center. Time is in diffusion units.
#include <algorithm>
#include <cmath>
#include <exception>
#include <vector>
#include <numpy/random/distributions.h>

namespace {
struct Cost {
    double offset,slope,rate;
    Cost(const double* p):offset(p[0]),slope(p[1]),rate(p[2]) {}
    double operator()(double t) const {
        return offset+slope*(rate ? -std::expm1(-rate*t)/rate : t);
    }
};

struct Grid {
    int n;
    std::vector<double> base,shift,variance,lo,hi,pivot;
    explicit Grid(int m):
        n(2*m),base(n),shift(n),variance(n),lo(n),hi(n),pivot(n) {
        const double h=std::acos(-1.)/n;
        // Ascending sites -pi/2+h to pi/2. The lower endpoint is absorbing.
        for(int i=0;i<n;i++) {
            double a=(i-m+1)*h,s=std::sin(a),c=std::cos(a);
            base[i]=(-s*s-s*c*c*c)/h;
            shift[i]=c*c/h;
            variance[i]=.5*c*c*c*c/(h*h);
        }
        variance[n-1]=shift[n-1]=0.;
        base[n-1]=-1./h;
    }

    // Exponential fitting on the compact spatial mesh. Form I - delta Q^T
    // and store the Thomas factorization, with incoming rates as off-diagonals.
    void factor(double cost,double delta) {
        for(int i=0;i<n;i++) {
            double mu=base[i]-cost*shift[i],d=variance[i];
            double down,up;
            if(d==0. || std::abs(mu)>48.*d) {
                down=std::max(0.,-mu);
                up=std::max(0.,mu);
            } else {
                down=mu==0. ? d : mu/std::expm1(mu/d);
                up=down*std::exp(mu/d);
            }
            if(i==n-1) up=0.;
            if(i) hi[i-1]=delta*down;
            if(i<n-1) lo[i+1]=delta*up;
            pivot[i]=1.+delta*(up+down);
        }
        pivot[0]=1./pivot[0];
        for(int i=1;i<n;i++) {
            lo[i]*=pivot[i-1];
            pivot[i]=1./(pivot[i]-lo[i]*hi[i-1]);
        }
    }

    void solve(std::vector<double>& y) const {
        for(int i=1;i<n;i++) y[i]+=lo[i]*y[i-1];
        y[n-1]*=pivot[n-1];
        for(int i=n-2;i>=0;i--) y[i]=(y[i]+hi[i]*y[i+1])*pivot[i];
    }
};
}

extern "C" int grid_clock(const double* v,int m,int freq,int steps,double* out,double* diag) {
    if(m<10 || freq<4 || steps<=0) return 1;
    try {
        Cost cost(v);
        Grid g(m);
        const double dt=1./freq,alpha=1.-std::sqrt(.5);
        std::vector<double> x(g.n),y(g.n);
        x[m-1]=1.;
        double low=0.,up=0.,drop=0.;
        out[0]=1.;
        for(int t=0;t<steps;t++) {
            // Two Rannacher steps (backward Euler half-steps), then
            // L-stable second-order SDIRK at midpoint-frozen rates.
            if(t<2) {
                g.factor(cost((t+.5)*dt),.5*dt);
                g.solve(x);
                g.solve(x);
            } else {
                if(t==2 || v[1]!=0.) g.factor(cost((t+.5)*dt),alpha*dt);
                y=x;
                g.solve(y);
                for(int i=0;i<g.n;i++) x[i]+=(y[i]-x[i])*((1.-alpha)/alpha);
                g.solve(x);
            }
            double total=0.;
            for(double a:x) {
                if(!std::isfinite(a)) return 2;
                low=std::min(a,low);
                total+=a;
            }
            up=std::max(up,total-out[t]);
            drop=std::max(drop,out[t]-total);
            out[t+1]=total;
            if(total<1.e-13) {
                std::fill(out+t+2,out+steps+1,0.);
                diag[3]=t+1;
                break;
            }
            diag[3]=t+1;
        }
        diag[0]=low;
        diag[1]=up;
        diag[2]=drop;
        return 0;
    } catch(const std::exception&) {
        return 3;
    }
}

namespace {
// Splitting step, with first zero interpolated on each linear half-step.
struct Path {
    double y=1.,v=0.,hit=-1.;
    void step(double t,double dt,double force,double noise) {
        if(hit>=0.) return;
        double m=y+.5*dt*v;
        if(m<=0.) {hit=t-y/v;return;}
        v+=m*(noise-dt*force);
        y=m+.5*dt*v;
        if(y<=0.) hit=t+.5*dt-m/v;
    }
};
}

extern "C" int oscillator_clock(void* state,const double* v,int n,int freq,int steps,double* out) {
    if(!state || n<1 || freq<4 || steps<2 || steps%2) return 1;
    try {
        auto g=reinterpret_cast<bitgen_t*>(state);
        const double dt=1./freq,sd=std::sqrt(dt);
        std::vector<double> f(steps),q(steps/2);
        Cost cost(v);
        for(int j=0;j<steps;j++) f[j]=cost((j+.5)*dt);
        for(int j=0;j<steps/2;j++) q[j]=cost((2*j+1)*dt);
        for(int i=0;i<n;i++) {
            Path fine,coarse;
            for(int j=0;j<steps;j+=2) {
                double x=sd*random_standard_normal(g);
                double y=sd*random_standard_normal(g);
                fine.step(j*dt,dt,f[j],x);
                fine.step((j+1)*dt,dt,f[j+1],y);
                coarse.step(j*dt,2*dt,q[j/2],x+y);
                if(fine.hit>=0. && coarse.hit>=0.) break;
            }
            *out++=fine.hit;
            *out++=coarse.hit;
        }
        return 0;
    } catch(const std::exception&) {
        return 2;
    }
}
