#pragma once
#include "blind.hpp"
#include <array>

namespace regular_contacts {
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
} // namespace regular_contacts
