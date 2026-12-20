// Structural controls for square graph histories. Change seated labels
// before next date. All random residuals are sampled with integer counts.
#pragma once
#include "blind.hpp"
#include <array>

namespace relabel {
using blind::count;
using blind::sum;
using blind::Draw;
using Vector=std::array<count,36>;
enum Arm {natural,floor, members,blocks,balanced,flat};

inline count divide(Draw& r,count n,count a,count total) {
    if(!total) return 0;   // n is zero here
    count p=n*a;
    return p/total+r.hyper(total,p%total,1);
}

inline count redistribute(Draw& r,int arm,Vector& seats,count total) {
    if(!total || arm==natural) return 0;
    Vector copy=seats;
    if(arm>=blocks) {
        count occupied=0;
        for(int j=0;j<36;j+=4) if(sum(seats.data()+j,4)) ++occupied;
        const count q=total/occupied;
        count extra=total%occupied;
        for(int j=0;j<36;j+=4) {
            count a=seats[j]+seats[j+1],b=seats[j+2]+seats[j+3];
            if(!(a+b)) continue;
            count left=r.hyper(occupied,extra,1);
            --occupied;
            extra-=left;
            count n=q+left;
            count pos=arm==flat ? divide(r,n,1,2):divide(r,n,a,a+b);
            if(arm==blocks) {
                seats[j]=divide(r,pos,seats[j],a);
                seats[j+2]=divide(r,n-pos,seats[j+2],b);
            } else {
                seats[j]=divide(r,pos,1,2);
                seats[j+2]=divide(r,n-pos,1,2);
            }
            seats[j+1]=pos-seats[j];
            seats[j+3]=n-pos-seats[j+2];
        }
    } else for(int j=0;j<36;j+=2) {
        count n=seats[j]+seats[j+1];
        if(arm==members) seats[j]=divide(r,n,1,2);
        else if(n>=2) seats[j]=std::clamp(seats[j],count(1),n-1);
        seats[j+1]=n-seats[j];
    }
    count changed=0;
    for(int j=0;j<36;j++) changed+=std::max(count(0),copy[j]-seats[j]);
    return changed;
}
} // namespace relabel
