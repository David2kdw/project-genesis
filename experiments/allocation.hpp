// Exact distributional occupancy sampling used by F and G.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numpy/random/distributions.h>

namespace allocation {
using count = std::int64_t;
struct Draw {
    bitgen_t* gen;
    binomial_t cache{};
    count bin(count n,double p) {
        if (n<=0 || p<=0.) return 0;
        if (p>=1.) return n;
        return random_binomial(gen,p,n,&cache);
    }
    count hyper(count total,count good,count draws) {
        if (draws==0 || good==0) return 0;
        if (total==good) return draws;
        if (total==draws) return good;
        return random_hypergeometric(gen,good,total-good,draws);
    }
};

inline count direct_hits(Draw &d,count pool,count open) {
    count wins=0;
    for(count i=0;i<pool && wins<open;++i) {
        if(d.gen->next_double(d.gen->state)*open>=wins) ++wins;
    }
    return wins;
}

inline count sparse_hits(Draw &d,count pool,count open) {
    if(pool==0 || open==0) return 0;
    if(12*pool>=open) return direct_hits(d,pool,open);
    // Given i earlier proposals and b duplicates, the next proposal repeats
    // with probability (i-b)/open. Mark candidates with probability pool/open,
    // skipping over noncandidates, then thin by (i-b)/pool.
    double flag=static_cast<double>(pool)/open;
    count loss=0;
    for(count i=random_geometric(d.gen,flag)-1;i<pool;i+=random_geometric(d.gen,flag)) {
        if(d.gen->next_double(d.gen->state)*pool<i-loss) ++loss;
    }
    return pool-loss;
}


// Poissonized allocation followed by an exact conditional remainder.
// No list of length open and no truncation of the random multiplicities.
inline count occupied(Draw &d,count pool,count open) {
    count filled=0;
    while(pool>0 && open>0) {
        if(pool<72 || open<64 || (12*pool<open && pool*pool<5*open))
            return filled+sparse_hits(d,pool,open);
        double r=std::min(1.,(pool-.55*std::sqrt(static_cast<double>(pool)))/open);
        // t[i] = Pr(Poisson(r)>i) / Pr(Poisson(r)=i). Backward series,
        // used only through i=9. At r<=1 the discarded numeric remainder
        // is smaller than 10! / 34!. This is evaluation to double precision,
        // not a cap on the multiplicities that may be sampled.
        double t[10], val=0.;
        for (int i=32;i>=0;--i) {
            val=r*(1.+val)/(i+1);
            if (i<10) t[i]=val;
        }
        count total=0, hits=0;
        do {
            total=0;
            count current=open;
            for(count i=0;current>0 && total<=pool;++i) {
                double ratio;
                if(i<10) ratio=t[i];
                else {
                    ratio=0.;
                    double term=1.;
                    for(count j=i+1;term>1.e-19*ratio;++j) {
                        term*=r/j;
                        ratio+=term;
                    }
                }
                current=d.bin(current,ratio/(1.+ratio));
                if(!i) hits=current;
                total+=current;
            }
        } while(total==0 || total>pool);
        filled+=hits;
        if(open==hits) break;
        pool=d.bin(pool-total,static_cast<double>(open-hits)/open);
        open-=hits;
    }
    return filled;
}
} // namespace allocation
