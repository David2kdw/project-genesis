// A predictable coefficient times centered ticket and occupancy draws, H4i.
#pragma once
#include "blind.hpp"

namespace partscv {
using namespace blind;

struct Score {
    count K;
    const double *p,*grid;
    int bins,steps;
    double eta,miss,retry,a,b;
    Score(count k,const double* q,const double* info,const double* table)
       :K(k),p(info),grid(table),bins(int(p[0])),steps(int(p[1])),
        eta(q[6]),miss(std::log1p(-1./k)),retry(std::log1p(-eta/k)),
        a(q[1]+2*q[2]),b(q[4]+2*q[5]-a) {}

    // info: bins, time steps, frequency, theta, beta, count scale, time units.
    // Table of d/d(angle) E[remaining time in normalized units].
    double weight(count x,count y,count t) const {
        double u=((x-K*p[3])+p[4]*(y-K*p[3]))*p[5];
        double j=bins*(.5+std::atan(u)/std::acos(-1.));
        int i=std::clamp(int(j),0,bins-1);
        double s=std::min(double(steps),t*p[2]/p[6]);
        int r=std::clamp(int(s),0,steps-1);
        const double* v=grid+r*(bins+1)+i;
        double y0=v[0]+(j-i)*(v[1]-v[0]);
        double y1=v[bins+1]+(j-i)*(v[bins+2]-v[bins+1]);
        return p[6]*p[5]*(y0+(s-r)*(y1-y0))/(1.+u*u);
    }

    double term(count x,count y,count t,double effective,count viable,const Seats& s) const {
        // effective = expected usable assignments (or scaled equivalents)
        double mean=x*a+b*effective;
        double z=mean/K,e=std::exp(-z);
        double df=s.first+K*std::expm1(viable*miss);
        double innov=e*(viable-mean)+df;
        if(eta) {
            double f=std::exp(-eta*(z-1.+e));
            double extra=s.second+(K-s.first)*std::expm1((viable-s.first)*retry);
            innov=e*f*(1.+eta*(1.-e))*(viable-mean)+f*(1.-eta*e)*df+extra;
        }
        return weight(x,y,t)*innov;
    }
};
}
