// F3 exact census transition for two offsets, no explicit K-length arrays.
// Link to the same NumPy distributions and PCG64 state as the Python batch.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <numpy/random/distributions.h>

#include "allocation.hpp"

namespace {
using allocation::count;
using allocation::Draw;
using allocation::direct_hits;
using allocation::occupied;
using Census = std::array<count,12>;  // [w,r,previous] in C order, 2 is blank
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
