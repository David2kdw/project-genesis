// H3d. Exact joint placement for two special access matrices. Only groups
// with identical off-block access can be aggregated by this construction.
#include "blind.hpp"
#include "relabel.hpp"
#include "regular_contacts.hpp"
#include <array>
#include <exception>

namespace {
using namespace blind;
using namespace regular_contacts;

template<int h>
int run(Draw& rng,count K,const double* par,int worlds,const count* initial,int nt,
        const count* t,count* out,count* labels,count* passages,int arm,count* audit) {
    Law blank(par),marked(par+3);
    for(int i=0;i<worlds;i++) {
        Labels x,old,z;
        std::copy_n(initial,k,x.begin());
        std::copy_n(initial+k,k,old.begin());
        count X=sum(x.data(),k),M=sum(old.data(),k);
        int at=0;
        count reassigned=0,area=0;
        passages[0]=20*X<3*K ? 0:-1;
        passages[1]=X ? -1:0;
        for(count date=1;date<=t[nt-1];++date) {
            count hit=0,read=0,total=0,accepted=0;
            if(X) {
                Contacts<h> v(rng,K,x,old);
                read=v.shown;
                hit=v.pairs;
                if(read>hit || hit>std::min(X,M)) return 2;
                for(int j=0;j<k;j++) {
                    if(v.seen[j]>x[j] || v.seen[j]<0) return 3;
                    z[j]=blank.draw(rng,x[j]-v.seen[j])+marked.draw(rng,v.seen[j]);
                }
                total=sum(z.data(),k);
                accepted=occupied(rng,total,K);
                old=x;
                sample(rng,k,total,accepted,z.data(),x.data());
                if(sum(x.data(),k)!=accepted || accepted>K || accepted>total ||
                   total>2*X) return 4;
            } else {
                old.fill(0);
                if(!M) date=t[at];
            }
            if(20*accepted<3*K && passages[0]<0) passages[0]=date;
            if(!accepted && passages[1]<0) passages[1]=date;
            if constexpr(h==4) {
                if(arm) reassigned+=relabel::redistribute(rng,arm,x,accepted);
                if(arm && (sum(x.data(),36)!=accepted ||
                   *std::min_element(x.begin(),x.end())<0)) return 7;
            }
            area+=accepted;
            if(date==t[at]) {
                *audit++=reassigned;
                *audit++=area;
                *out++=date;
                *out++=M;
                *out++=X;
                *out++=hit;
                *out++=read;
                *out++=total;
                *out++=accepted;
                std::copy_n(x.data(),k,labels);
                std::copy_n(old.data(),k,labels+k);
                labels+=2*k;
                ++at;
            }
            M=X;
            X=accepted;
        }
        if(at!=nt) return 5;
        passages+=2;
    }
    return 0;
}
} // namespace

extern "C" int regular_run(void* g,int h,count K,const double* par,int worlds,
                           const count* initial,int nt,const count* t,count* out,
                           count* labels,count* passages,int arm,count* audit) {
    if(arm<0 || arm>relabel::flat || (arm && h!=4) || !g || nt<1 || worlds<1 || (h!=3 && h!=4)) return 1;
    try {
        Draw rng{reinterpret_cast<bitgen_t*>(g)};
        if(h==3) return run<3>(rng,K,par,worlds,initial,nt,t,out,labels,passages,arm,audit);
        return run<4>(rng,K,par,worlds,initial,nt,t,out,labels,passages,arm,audit);
    } catch(const std::exception&) {
        return 6;
    }
}

extern "C" int reassign_labels(void* g,int arm,const count* input,int n,count* out) {
    if(!g || arm<0 || arm>relabel::flat || n<=0) return 1;
    Draw rng{reinterpret_cast<bitgen_t*>(g)};
    for(int i=0;i<n;++i) {
        Labels x;
        std::copy_n(input,k,x.begin());
        input+=k;
        relabel::redistribute(rng,arm,x,sum(x.data(),k));
        std::copy_n(x.data(),k,out);
        out+=k;
    }
    return 0;
}
