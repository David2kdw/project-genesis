// H3c. Exchangeable operation law for every label. No change of roles.
#include "provider.hpp"

namespace {
enum Policy {across,richness,uneven,both,uniform,redistribute,open_all};
constexpr int observations=15;
struct Access {
    double same=0.,other=1.;
    bool clipped=false,negative=false;
};
Access uncover(int arm,count k,count r,count product,count dot) {
    Access v;
    if(product==0) return v;
    v.negative=dot*r<product;
    if(arm==richness) {
        count top=(k-r)*product,den=k*r*dot;
        v.clipped=top>den;
        v.same=std::min(1.,static_cast<double>(top)/den);
    } else if(arm==both || arm==uneven) {
        count h=arm==both ? k:r;
        if(dot*h>=product) v.same=static_cast<double>(dot*h-product)/(dot*h);
        else v.other=static_cast<double>((h-1)*product)/(h*(product-dot));
    } else if(arm==uniform) v.same=v.other=1.-1./k;
    else if(arm==open_all) v.same=1.;
    return v;
}

count even_out(Draw& rng,vector<count>& x,count labels,count total) {
    if(labels<=1) return 0;
    count moved=0,rem=total%labels,base=total/labels;
    for(count& n:x) if(n) {
        count extra=rng.hyper(labels,rem,1);
        --labels;
        rem-=extra;
        count next=base+extra;
        if(next>n) moved+=next-n;
        n=next;
    }
    return moved;
}

void hit(count* h,count t,count K,count active,count labels) {
    bool ok[4]={labels<=13,labels<=12,20*active<3*K,active==0};
    for(int i=0;i<4;i++) if(h[i]<0 && ok[i]) h[i]=t;
}
} // namespace

extern "C" int diversity_filter(int arm,count k,count r,count prod,count dot,double* out) {
    if(k<1 || r<1 || r>k || prod<dot || dot<=0 || arm<0 || arm>open_all) return 1;
    auto v=uncover(arm,k,r,prod,dot);
    out[0]=v.same;
    out[1]=v.other;
    out[2]=v.clipped;
    out[3]=v.negative;
    return 0;
}

extern "C" int diversity_run(void* random,int k,count K,int worlds,int arm,const double* params,
                             count start,int nt,const count* times,const count* input,
                             count* last,double* out,count* events) {
    if(!random || k<1 || k>128 || K<=0 || K>(1<<20) || arm<0 || arm>open_all ||
       start<0 || !nt || times[0]<start || worlds<=0) return 1;
    try {
        Draw rng{reinterpret_cast<bitgen_t*>(random)};
        vector<count> labels(3*k);  // all aligned on the same interpretation
        vector<double> mask(k*k,0.);
        World w(rng,k,K,labels.data(),mask.data(),false,params);
        double self=-1.,other=-1.;
        for(int i=0;i<worlds;++i) {
            w.reset(input,input+k);
            input+=2*k;
            count x=sum(w.x.data(),k),y=sum(w.old.data(),k);
            count s=std::count_if(w.x.begin(),w.x.end(),[](count n){return n>0;});
            count r=std::count_if(w.old.begin(),w.old.end(),[](count n){return n>0;});
            count area=0,own=0,lost=0,clip=0,neg=0,moved=0,pairs=0,visible=0;
            double average=0.,A=0.,D=0.;
            int at=0;
            std::fill_n(events,4,-1);
            for(count date=start;date<=times[nt-1];++date) {
                if(date>start) {
                    if(x) {
                        count dot=0;
                        for(int j=0;j<k;j++) {
                            if(w.x[j] && !w.old[j]) return 2;
                            dot+=w.x[j]*w.old[j];
                        }
                        count prod=x*y;
                        if(dot<=0 || r<s || dot>prod || x>K || y>K) return 3;
                        Access v=uncover(arm,k,r,prod,dot);
                        if(v.same!=self || v.other!=other) {
                            if(other!=v.other) std::fill(mask.begin(),mask.end(),v.other);
                            self=v.same;
                            other=v.other;
                            for(int j=0;j<k;++j) mask[j*k+j]=self;
                        }
                        neg+=v.negative;
                        clip+=v.clipped;
                        average+=(dot*self+(prod-dot)*other)/K;
                        A+=(static_cast<double>(prod)/r-static_cast<double>(prod)/k)/K;
                        D+=(dot-static_cast<double>(prod)/r)/K;
                        if(w.renewal()) return 4;
                        own+=w.compatible-w.foreign;
                        lost+=w.cross-w.foreign;
                        pairs+=w.opportunities;
                        visible+=w.compatible;
                        y=x;
                        r=s;
                        x=w.winners;
                        s=std::count_if(w.x.begin(),w.x.end(),[](count n){return n>0;});
                        if(arm==redistribute) moved+=even_out(rng,w.x,s,x);
                        if(s>r || sum(w.x.data(),k)!=x || sum(w.old.data(),k)!=y ||
                           w.unlike || w.X!=y || w.cum_visible!=visible) return 5;
                    } else {
                        y=0; r=0;
                        std::fill(w.old.begin(),w.old.end(),0);
                        date=times[at];
                    }
                    area+=x;
                }
                hit(events,date,K,x,s);
                if(date==times[at]) {
                    count sq=0;
                    for(auto u:w.x) sq+=u*u;
                    double hhi=x ? static_cast<double>(sq)/(x*x):0.;
                    double row[observations]={double(date),double(x),double(s),hhi,double(area),
                        double(own),double(lost),double(clip),double(neg),double(moved),
                        double(pairs),double(visible),average,A,D};
                    std::copy_n(row,observations,out);
                    out+=observations;
                    ++at;
                }
            }
            if(at!=nt) return 6;
            std::copy_n(w.x.data(),k,last);
            std::copy_n(w.old.data(),k,last+k);
            last+=2*k;
            events+=4;
        }
    } catch(const std::exception&) {
        return 7;
    }
    return 0;
}
