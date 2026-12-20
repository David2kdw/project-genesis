// H4. The only changing state is the current and previous total.
// Controls do not affect transitions or consume additional random numbers.
#include "blind.hpp"
#include <exception>

namespace {
using namespace blind;

struct Prior {
    Law blank,marked;
    double eta;
    Prior(const double* p):blank(p),marked(p+3),eta(p[6]) {}
};

struct Transition {
    count encounter,tickets,first,retry,extra;
    Transition(Draw& r,const Prior& law,count K,count x,count y) {
        encounter=r.hyper(K,y,x);
        tickets=law.blank.draw(r,x-encounter);
        tickets+=law.marked.draw(r,encounter);
        Seats w(r,tickets,K,law.eta);
        first=w.first;
        retry=w.repeat;
        extra=w.second;
    }
    count size() const {return first+extra;}
};

struct Control {
    count K;
    double a,B,eta,theta,beta,slope,weight;
    double log_miss,log_retry;
    int bins;
    const double* lookup;
    Control(count K,const double* v,int bins,const double* t):
        K(K),a(v[1]+2*v[2]),B(v[4]+2*v[5]-a),eta(v[6]),theta(v[7]),beta(v[8]),
        slope(v[9]),weight(v[10]),log_miss(std::log1p(-1./K)),
        log_retry(std::log1p(-eta/K)),bins(bins),lookup(t) {}

    double factor(count x,count y,int index=0) const {
        double u=(((x-K*theta)+beta*(y-K*theta))*slope);
        double j=.5*bins*(1.+u/(1.+std::abs(u)));
        int i=std::clamp(static_cast<int>(j),0,bins-1);
        const double* table=lookup+index*(bins+1);
        double entry=table[i]+(j-i)*(table[i+1]-table[i]);
        return weight*entry/(1.+u*u);
    }
    double noise(count x,count y,const Transition& q) const {
        double mean=x*(a+B*(static_cast<double>(y)/K));
        double load=mean/K;
        double a0=std::exp(-load);
        double expected_first=-K*std::expm1(q.tickets*log_miss);
        if(!eta)
            return (a0*(q.tickets-mean)+(q.first-expected_first));
        double expected_extra=-(K-q.first)*std::expm1((q.tickets-q.first)*log_retry);
        double v=std::exp(-eta*(load-1.+a0));
        double sf=a0*v*(1.+eta*(1.-a0));
        double df=v*(1.-eta*a0);
        return (sf*(q.tickets-mean)+df*(q.first-expected_first)
                              +(q.extra-expected_extra));
    }
};
} // namespace

extern "C" int saddle_run(void* g,count K,const double* p,int n,count x0,count y0,
                           count cut,count cap,int bins,const double* lookup,
                           count* events,double* out,count* first,int discount) {
    if(!g || K<2 || n<=0 || x0<=cut || y0<0 || x0>K || y0>K || cut<0 ||
       cap<1 || bins<2) return 1;
    try {
        Prior law(p);
        Control c(K,p,bins,lookup);
        Draw rng{reinterpret_cast<bitgen_t*>(g)};
        for(int i=0;i<n;++i) {
            count x=x0,y=y0,date=0,hit=0,level=0,previous=0;
            double control=0.,u=0.,v=0.,du=1.,dv=1.;
            do {
                Transition z(rng,law,K,x,y);
                if(!date) {
                    *first++=z.encounter;
                    *first++=z.tickets;
                    *first++=z.first;
                    *first++=z.retry;
                    *first++=z.extra;
                }
                ++date;
                if(!hit) {
                    double noise=c.noise(x,y,z);
                    control+=c.factor(x,y)*noise;
                    if(discount) {
                        // Last three parameters are per-step discounts and 1/time unit.
                        du*=p[11];
                        dv*=p[12];
                        u+=du*c.factor(x,y,1)*noise*p[13];
                        v+=dv*c.factor(x,y,2)*noise*p[13];
                    }
                    if(z.size()<=cut) {
                        hit=date;
                        level=z.size();
                        previous=x;
                    }
                }
                y=x;
                x=z.size();
                if(x<0 || x>K || x>z.tickets || z.tickets>2*y) return 2;
            } while(x && date<cap);
            if(x) return 3; // fail this batch rather than treating cap as an event
            *events++=hit;
            *events++=date;
            *events++=level;
            *events++=previous;
            *out++=control;
            if(discount) {
                *out++=u;
                *out++=v;
            }
        }
        return 0;
    } catch(const std::exception&) {
        return 4;
    }
}
