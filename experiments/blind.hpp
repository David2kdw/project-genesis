// One-visit service with at most one additional blind visit by each loser.
// All integers are counts including provenance. Uniform ticket draws with
// replacement have no preferred owner or destination.
#pragma once
#include "allocation.hpp"

namespace blind {
using allocation::count;
using allocation::Draw;
using allocation::occupied;

struct Law {
    double two,one;
    explicit Law(const double* a):two(a[2]),one(a[1]/(1.-two)) {}
    count draw(Draw &d,count n) const {
        count pairs=d.bin(n,two);
        return 2*pairs+d.bin(n-pairs,one);
    }
};

struct Seats {
    count first,repeat,second;
    Seats(Draw &d,count tickets,count K,double eta) {
        first=occupied(d,tickets,K);
        repeat=d.bin(tickets-first,eta);
        count left=K-first;
        second=occupied(d,d.bin(repeat,static_cast<double>(left)/K),left);
    }
    count total() const { return first+second; }
};

inline count sum(const count *a,int k) {
    count ans=0;
    for(int i=0;i<k;i++) ans+=a[i];
    return ans;
}

// Condition on the number assigned to the current type. Sequentially
// sample its old mark counts from the remaining columns, including an
// implicit final column for blanks. Reduce all corresponding capacities.
inline void assign(Draw &d,int k,count seats,count users,count* old,count* out) {
    for(int j=0;j<k;j++) {
        count got=d.hyper(seats,old[j],users);
        out[j]=got;
        seats-=old[j];
        old[j]-=got;
        users-=got;
    }
}

inline void sample(Draw &d,int k,count tickets,count seats,
                   const count* pool,count* next) {
    for(int j=0;j<k-1;j++) {
        count got=d.hyper(tickets,pool[j],seats);
        next[j]=got;
        tickets-=pool[j];
        seats-=got;
    }
    next[k-1]=seats;
}
} // namespace blind
