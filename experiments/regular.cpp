// H3d. Exact joint placement for two special access matrices. Only groups
// with identical off-block access can be aggregated by this construction.
#include "blind.hpp"
#include <array>
#include <exception>

namespace {
using namespace blind;
constexpr int k=36;
using Labels=std::array<count,k>;

template<int h>
struct Contacts {
    static constexpr int groups=k/h;
    count shown=0,pairs=0;
    Labels seen{};
    Contacts(Draw& r,count K,const Labels& x,const Labels& old) {
        std::array<count,groups> marks{},match{};
        for(int j=0;j<groups;j++) marks[j]=sum(old.data()+j*h,h);
        count free=K;
        for(int i=0;i<groups;i++) {
            auto now=x.data()+i*h;
            auto given=old.data()+i*h;
            auto read=seen.data()+i*h;
            count n=sum(now,h);
            if(!n) continue;
            // Integrate out all labels in other groups. The implicit
            // remainder is the matched row's number of blanks.
            assign(r,groups,free,n,marks.data(),match.data());
            free-=n;
            count hit=sum(match.data(),groups);
            count inside=match[i];
            pairs+=hit;
            sample(r,h,n,hit-inside,now,read);
            if constexpr(h==4) {
                // Only the paired partner inside the group remains visible.
                // Draw the recipients of internal hits from the unfilled row.
                if(inside) {
                    count left[h],users[h],supply[h],split[h];
                    for(int z=0;z<h;z++) {
                        left[z]=now[z]-read[z];
                        supply[z]=given[z];
                    }
                    sample(r,h,n-hit+inside,inside,left,users);
                    // Conditional on all block totals, the old labels in
                    // the diagonal cell are a uniform sample from that block.
                    count slots=sum(given,h);
                    for(int z=0;z<h;z++) if(users[z]) {
                        assign(r,h,slots,users[z],supply,split);
                        slots-=users[z];
                        read[z]+=split[z^1];
                    }
                }
            }
        }
        shown=sum(seen.data(),k);
    }
};

template<int h>
int run(Draw& rng,count K,const double* par,int worlds,const count* initial,int nt,
        const count* t,count* out,count* labels,count* passages) {
    Law blank(par),marked(par+3);
    for(int i=0;i<worlds;i++) {
        Labels x,old,z;
        std::copy_n(initial,k,x.begin());
        std::copy_n(initial+k,k,old.begin());
        count X=sum(x.data(),k),M=sum(old.data(),k);
        int at=0;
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
            if(date==t[at]) {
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
                           count* labels,count* passages) {
    if(!g || nt<1 || worlds<1 || (h!=3 && h!=4)) return 1;
    try {
        Draw rng{reinterpret_cast<bitgen_t*>(g)};
        if(h==3) return run<3>(rng,K,par,worlds,initial,nt,t,out,labels,passages);
        return run<4>(rng,K,par,worlds,initial,nt,t,out,labels,passages);
    } catch(const std::exception&) {
        return 6;
    }
}
