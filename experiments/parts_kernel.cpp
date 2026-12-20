// H4g. Current users read all but their own part. Linear in the number of parts.
// No independence approximation for old-label overlap or the placement draw.
#include "parts_control.hpp"
#include <vector>
#include <exception>

namespace {
using namespace blind;

struct Work {
    int h;
    std::vector<count> shown,viable;
    explicit Work(int n):h(n),shown(h),viable(h) {}

    void contacts(Draw& r,count K,const count* x,const count* old,count M,
                  count* matched=nullptr) {
        // First choose mark hits within every current row. Rows not assigned
        // to current users are implicit. There are M marked positions.
        count slots=K,left=M;
        for(int i=0;i<h;i++) {
            count v=r.hyper(slots,left,x[i]);
            shown[i]=v;
            slots-=x[i];
            left-=v;
            if(matched) matched[i]=v;
        }
        // Reveal only the diagonal of the residual random matching.
        // A,B: remaining row/column stubs. L: still matched to each other.
        count A=M,B=M,L=M;
        for(int i=0;i<h;i++) {
            count u=shown[i],v=old[i];
            if(u && v && L) {
                count a=r.hyper(A,u,L),b=r.hyper(B,v,L);
                count d=r.hyper(L,a,b);
                shown[i]-=d;
                L-=a+b-d;
            } else if(L && u) {
                L-=r.hyper(A,u,L);
            } else if(L && v) {
                L-=r.hyper(B,v,L);
            }
            A-=u;
            B-=v;
            if(L<0 || L>A || L>B || shown[i]<0 || shown[i]>x[i])
                throw std::exception();
        }
    }

    void totals(Draw& r,const Law& blank,const Law& marked,const count* x) {
        for(int i=0;i<h;i++) {
            count v=blank.draw(r,x[i]-shown[i]);
            viable[i]=v+marked.draw(r,shown[i]);
        }
    }
};

void summary(count* o,int h,const count* a,const count* b,count X,count M) {
    count alive=0,ss=0,sm=0,mm=0,peak=0;
    for(int j=0;j<h;j++) {
        alive+=a[j]>0;
        ss+=a[j]*a[j];
        sm+=a[j]*b[j];
        mm+=b[j]*b[j];
        peak=std::max(peak,a[j]);
    }
    o[0]=X;o[1]=M;o[2]=alive;o[3]=ss;o[4]=sm;o[5]=mm;o[6]=peak;
}
}

// Exposed solely to audit the actual sampler against independent tiny laws.
extern "C" int parts_step(void* state,count K,const double* p,int h,int n,
                          const count* x,const count* m,count* o) {
    if(!state || K<2 || K>(1<<27) || n<1 || h<2) return 1;
    using namespace blind;
    try {
        Work a(h);
        Draw r{reinterpret_cast<bitgen_t*>(state)};
        Law blank(p),marked(p+3);
        count M=sum(m,h);
        for(int i=0;i<n;i++) {
            a.contacts(r,K,x,m,M,o);
            o+=h;
            std::copy_n(a.shown.data(),h,o);
            o+=h;
            a.totals(r,blank,marked,x);
            std::copy_n(a.viable.data(),h,o);
            o+=h;
            count V=sum(a.viable.data(),h);
            Seats s(r,V,K,p[6]);
            sample(r,h,V,s.total(),a.viable.data(),o);
            o+=h;
        }
        return 0;
    } catch(const std::exception&) {
        return 2;
    }
}

extern "C" int parts_run(void* state,count K,const double* p,int h,int n,
                         count start,count low,count cap,int nt,const count* obs,
                         count* hits,count* sample_at,count* first,
                         int use_score,const double* info,const double* table,double* controls) {
    if(!state || K<2 || K>(1<<27) || n<1 || h<2 || h>K || start<=low ||
       start>K || nt<1 || obs[nt-1]>cap) return 1;
    using namespace blind;
    try {
        Work a(h);
        Draw r{reinterpret_cast<bitgen_t*>(state)};
        Law blank(p),marked(p+3);
        std::vector<count> x(h),m(h);
        partscv::Score score(K,p,info,table);
        for(int i=0;i<n;i++) {
            int index=0;
            double ctrl=0.;
            count X=start,M=start,time=0,hit=0;
            for(int j=0;j<h;j++) x[j]=m[j]=start/h+(j<start%h);
            do {
                ++time;
                if(time>cap) return 3;
                a.contacts(r,K,x.data(),m.data(),M);
                a.totals(r,blank,marked,x.data());
                count V=sum(a.viable.data(),h);
                Seats s(r,V,K,p[6]);
                if(time==1) {
                    *first++=sum(a.shown.data(),h);
                    *first++=V;
                    *first++=s.first;
                    *first++=s.repeat;
                    *first++=s.second;
                }
                if(use_score && !hit) {
                    count cross=X*M;
                    for(int j=0;j<h;j++) cross-=x[j]*m[j];
                    ctrl+=score.term(X,M,time-1,double(cross)/K,V,s);
                }
                // Reuse old layer storage for the next occupants.
                sample(r,h,V,s.total(),a.viable.data(),m.data());
                x.swap(m);
                M=X;
                X=s.total();
                if(X>K || X>V || V>2*M || X<0) return 4;
                if(!hit && X<=low) hit=time;
                if(index<nt && obs[index]==time) {
                    summary(sample_at,h,x.data(),m.data(),X,M);
                    sample_at+=7;
                    ++index;
                }
            } while(X);
            std::fill_n(sample_at,(nt-index)*7,0);
            sample_at+=(nt-index)*7;
            *hits++=hit;
            *hits++=time;
            if(use_score) *controls++=ctrl;
        }
        return 0;
    } catch(const std::exception&) {
        return 2;
    }
}
