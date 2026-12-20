// F3 exact census transition for two offsets, no explicit K-length arrays.
// Link to the same NumPy distributions and PCG64 state as the Python batch.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <numpy/random/distributions.h>

namespace {
using count = std::int64_t;
using Census = std::array<count,12>;  // [w,r,previous] in C order, 2 is blank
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

count mass(const Census& c,int start=0,int end=12) {
    count n=0;
    for(int a=start;a<end;++a) n+=c[a];
    return n;
}

Census start(Draw& draw,count capacity) {
    Census x{};
    count plus=draw.bin(capacity,.5);
    x[2]=draw.bin(plus,.5);
    x[5]=plus-x[2];
    x[8]=draw.bin(capacity-plus,.5);
    x[11]=capacity-plus-x[8];
    return x;
}

void copy_signs(Draw& d,Census& out,int parent,int k,count n,double mu) {
    if (n==0) return;
    count w=d.bin(n,mu), r=d.bin(n-w,mu), both=d.bin(w,mu);
    out[3*parent+k]+=n-w-r;
    out[3*(parent^1)+k]+=r;
    out[3*(parent^2)+k]+=w-both;
    out[3*(parent^3)+k]+=both;
}

int place(Draw &d,count open,count pool,count (&destinations)[3],
          count (&spare)[4],Census &offers) {
    // Pad the shorter side with dummy entries. A fourth (loss) destination
    // and fifth (vacancy) source need no explicit memory.
    count universe=std::max(open,pool);
    for (int i=0;i<4;++i) {
        count left=spare[i], total=universe;
        for (int k=0;k<3 && left>0;++k) {
            const count available=destinations[k];
            if (available<0 || total<available || total<left) return -1;
            count assigned=d.hyper(total,available,left);
            if (assigned<0 || assigned>std::min(left,available)) return -2;
            destinations[k]-=assigned;
            offers[3*i+k]+=assigned;
            total-=available;
            left-=assigned;
        }
        universe-=spare[i];
    }
    return 0;
}

count direct_hits(Draw &d,count pool,count open) {
    count wins=0;
    for(count i=0;i<pool && wins<open;++i) {
        if(d.gen->next_double(d.gen->state)*open>=wins) ++wins;
    }
    return wins;
}

count sparse_hits(Draw &d,count pool,count open) {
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
count occupied(Draw &d,count pool,count open) {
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

// Each row of chances holds the chance of two viable tickets followed
// by that of one conditional on not having two. These are the parameters
// for a sequential binomial factorization of the three-way distribution.
count step(Draw& d,const double* chances,double local,double mu,
           count capacity,Census& x,bool shuffle=false,bool collision=false,bool fast=false) {
    count destinations[3]={0,0,capacity}, spare[4]={0,0,0,0};
    count pool=0,reserved=0;
    Census offers{};
    for (int i=0;i<4;++i) {
        count agents=0, good=0, doublets=0;
        for (int k=0;k<3;++k) {
            const count n=x[3*i+k];
            if (!n) continue;
            const int q=((i%2)*3+k)*2;
            count two=d.bin(n,chances[q]);
            good+=two+d.bin(n-two,chances[q+1]);
            doublets+=two;
            agents+=n;
        }
        const int w=i/2;
        const count home=d.bin(good,local);
        reserved+=home;
        destinations[w]+=agents-home;
        destinations[2]-=agents;
        spare[i]=good+doublets-home;
        pool+=spare[i];
        offers[3*i+w]=home;
    }
    count open=capacity-reserved;
    if(collision && pool) {
        // Count distinct positions hit by iid offers. Conditional on this
        // number, exchangeability gives a uniform winning subset of tickets,
        // a uniform destination subset and a uniform pairing.
        count wins=fast?occupied(d,pool,open):direct_hits(d,pool,open);
        count draws=wins,total=pool;
        for(auto &amount:spare) {
            count won=d.hyper(total,amount,draws);
            if(won<0 || won>amount || won>draws) return -4;
            draws-=won;
            total-=amount;
            amount=won;
        }
        if(draws) return -5;
        pool=wins;
    }
    if(place(d,open,pool,destinations,spare,offers)) return -1;
    if(shuffle) {
        for(auto &amount:destinations) amount=0;
        for(auto &amount:spare) amount=0;
        for (int i=0;i<4;++i)
            for (int k=0;k<3;++k) {
                destinations[k]+=offers[3*i+k];
                spare[i]+=offers[3*i+k];
            }
        count n=mass(offers);
        offers.fill(0);
        if(place(d,n,n,destinations,spare,offers)) return -2;
    }
    Census next{};
    for (int i=0;i<4;++i)
        for (int k=0;k<3;++k)
            copy_signs(d,next,i,k,offers[3*i+k],mu);
    x=next;
    count n=mass(x);
    if (n!=std::min(capacity,pool+reserved)) return -3;
    return n;
}

bool valid(count cap, const double* prob,double local,double mu) {
    if (cap<1 || cap>(1LL<<27) || !(local>=0. && local<=1.) ||
        !(mu>=0. && mu<=1.)) return false;
    for(int i=0;i<12;++i) if(!(0.<=prob[i] && prob[i]<=1.)) return false;
    return true;
}
}

extern "C" int transition(bitgen_t* gen,count cap,const double* prob,double local,
                          double mu,count trials,count* matrix) {
    if(!valid(cap,prob,local,mu) || trials<1) return 1;
    Draw d{gen};
    for (count w=0;w<trials;++w) {
        Census x{};
        std::copy_n(matrix+12*w,12,x.begin());
        for (auto a:x) if (a<0 || a>cap) return 2;
        if(mass(x)>cap || step(d,prob,local,mu,cap,x)<0) return 3;
        std::copy(x.begin(),x.end(),matrix+12*w);
    }
    return 0;
}

// Output t, N, first entry, chosen sign, first empty, first loss of full
// capacity after entry, first loss of entry criterion, returns, two alternative
// first entries, endpoint criterion. Optional records also include the preceding
// number active and number of offset-zero writers for public pair controls.
extern "C" int histories(bitgen_t* gen,count cap,const double* prob,double local,
                         double mu,count trials,int horizon,const double* thresholds,
                         int stop,int number,const count* times,int offset,count* summary,
                         count* snapshots) {
    if(!valid(cap,prob,local,mu) || horizon<1 || trials<1 || number<0 ||
       offset<0 || (stop && (number || offset))) return 1;
    for(int j=0;j<number;++j)
        if(times[j]<1 || times[j]>horizon || (j && times[j]<=times[j-1])) return 2;
    const int stride=number+(offset>0);
    Draw d{gen};
    for(count w=0;w<trials;++w) {
        auto* row=summary+11*w;
        std::fill_n(row,11,0);
        Census x=start(d,cap);
        int pos=0;
        count n=cap;
        bool last=false;
        for (int t=1;t<=horizon;++t) {
            const count before=n, writers=mass(x,0,6);
            n=step(d,prob,local,mu,cap,x);
            if (n<0) return 3;
            row[0]=t; row[1]=n;
            const count agreement=std::max(x[0],x[10]);
            auto hit = [&](int j) {
                return (n>=cap*thresholds[2*j] && agreement>=cap*thresholds[2*j+1]);
            };
            bool current=hit(0);
            if (row[2]) {
                if(n<cap && !row[5]) row[5]=t;
                if(!current && !row[6]) row[6]=t;
                if(!last && current) ++row[7];
            } else if (current) {
                row[2]=t; row[3]=(x[0]>x[10])?1:-1;
            }
            if(!row[8] && hit(1)) row[8]=t;
            if(!row[9] && hit(2)) row[9]=t;
            row[10]=current;
            last=current;
            auto record = [&](int j) {
                auto* out=snapshots+14*(w*stride+j);
                std::copy(x.begin(),x.end(),out);
                out[12]=before;
                out[13]=writers;
            };
            if(pos<number && times[pos]==t) record(pos++);
            if(offset && row[2] && t==row[2]+offset) record(number);
            if(!n) {
                row[4]=t;
                // Remaining records are initialized to zero by the caller.
                break;
            }
            if(current && stop) break;
        }
    }
    return 0;
}

// Conditional continuations from supplied counts. Checkpoints include zero.
extern "C" int continue_paths(bitgen_t* gen,count cap,const double* prob,double local,
                              double mu,count trials,const count* matrix,
                              int number,const count* times,int shuffle,int collision,
                              count* output) {
    if(!valid(cap,prob,local,mu) || trials<1 || number<1) return 1;
    for(int j=0;j<number;++j)
        if(times[j]<0 || (j && times[j]<=times[j-1])) return 2;
    Draw d{gen};
    for (count w=0;w<trials;++w) {
        Census x{};
        std::copy_n(matrix+12*w,12,x.begin());
        for(auto a:x) if(a<0 || a>cap) return 3;
        count n=mass(x), clock=0;
        if(n>cap) return 4;
        for(int j=0;j<number;++j) {
            while(n && clock<times[j]) {
                n=step(d,prob,local,mu,cap,x,shuffle!=0,collision!=0);
                if(n<0) return 5;
                ++clock;
            }
            std::copy(x.begin(),x.end(),output+12*(w*number+j));
        }
    }
    return 0;
}

extern "C" int allocation_test(bitgen_t* gen,count trials,count pool,count open,count* result) {
    if(trials<1 || pool<0 || pool>(1LL<<28) || open<0 || open>(1LL<<27)) return 1;
    Draw d{gen};
    for(count w=0;w<trials;++w) {
        result[w]=occupied(d,pool,open);
        if(result[w]<0 || result[w]>std::min(pool,open)) return 2;
    }
    return 0;
}

extern "C" int lifetime(bitgen_t* gen,count cap,const double* prob,double local,
                         double mu,count trials,const count* matrix,int number,
                         const count* times,count* duration,count* output) {
    if(!valid(cap,prob,local,mu) || trials<1 || number<0) return 1;
    for(int j=0;j<number;++j)
        if(times[j]<0 || (j && times[j]<=times[j-1])) return 2;
    Draw d{gen};
    for(count w=0;w<trials;++w) {
        Census x{};
        std::copy_n(matrix+12*w,12,x.begin());
        for(auto a:x) if(a<0 || a>cap) return 3;
        count n=mass(x),clock=0;
        if(n>cap) return 4;
        int pos=0;
        while(n) {
            if(pos<number && times[pos]==clock) {
                std::copy(x.begin(),x.end(),output+12*(w*number+pos));
                ++pos;
            }
            n=step(d,prob,local,mu,cap,x,false,true,true);
            if(n<0) return 5;
            if(++clock>(1LL<<34)) return 6; // fail the job rather than record censoring
        }
        duration[w]=clock;
        // Any missing endpoints are zero, allocated by caller.
    }
    return 0;
}
