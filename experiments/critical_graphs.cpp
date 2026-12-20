// H4b. Two pairs of fixed regular graphs. Event and scheduled snapshots
// refer to the state *after* updating. No labels are restored.
#include "regular_contacts.hpp"
#include <exception>
#include <array>
#include <cmath>

namespace {
using namespace blind;
constexpr int events=6;
template<int k> using Vector=std::array<count,k>;

// Direct hypergeometric table for the two six-label controls.
template<int graph,int k>
Vector<k> visible(Draw& d,count K,const Vector<k>& x,const Vector<k>& m) {
    if constexpr(graph<2) {
        return regular_contacts::Contacts<graph+3>(d,K,x,m).seen;
    } else {
        Vector<k> copy=m,read{},take;
        for(int i=0;i<k;i++) if(x[i]) {
            assign(d,k,K,x[i],copy.data(),take.data());
            K-=x[i];
            for(int j=0;j<k;j++) {
                bool across=(i/3!=j/3);
                bool show=(graph==2 ? across : (across ? (i%3==j%3) : (i!=j)));
                if(show) read[i]+=take[j];
            }
        }
        return read;
    }
}

template<int graph,int k>
double amplitude(const Vector<k>& x,count now) {
    if constexpr(graph==3) {
        return static_cast<double>(std::abs(2*sum(x.data(),3)-now))/now;
    } else {
        count total=0;
        for(int i=0;i<k;i+=4) {
            count v=x[i]+x[i+1]-x[i+2]-x[i+3];
            total+=v*v;
        }
        return 3.*std::sqrt(static_cast<double>(total))/now;
    }
}

template<int graph,int k>
double exposure(const Vector<k>& x,const Vector<k>& y,count now,count old) {
    count shown=0;
    if constexpr(graph==3) {
        for(int i=0;i<k;i++) shown+=x[i]*(sum(y.data()+(i/3)*3,3)-y[i]+y[(i+3)%6]);
    } else {
        for(int i=0;i<k;i+=4) {
            count a=sum(x.data()+i,4),b=sum(y.data()+i,4);
            shown+=a*(old-b);
            for(int j=i;j<i+4;++j) shown+=x[j]*y[j^1];
        }
    }
    return static_cast<double>(shown)/(now*old);
}

template<int graph,int k>
int run(Draw& d,count K,const double* params,int n,const count* init,
        int nt,const count* times,count cut,count hurdle,count cap,
        count* out,count* dates,count* snaps,count* first) {
    constexpr bool grow=graph%2;
    Law blank(params),read(params+3);
    double eta=params[6],level=params[7];
    for(int i=0;i<n;++i) {
        Vector<k> x,m,pool;
        std::copy_n(init,k,x.begin());
        std::copy_n(init+k,k,m.begin());
        count X=sum(x.data(),k),M=sum(m.data(),k);
        int at=0;
        count date=0;
        std::fill_n(dates,events,-1);
        std::fill_n(snaps,events*2*k,0);
        do {
            ++date;
            if(date>cap) return 2;
            auto seen=visible<graph,k>(d,K,x,m);
            count tickets=0;
            for(int j=0;j<k;j++) {
                if(seen[j]<0 || seen[j]>x[j]) return 3;
                count f=blank.draw(d,x[j]-seen[j]);
                pool[j]=f+read.draw(d,seen[j]);
                tickets+=pool[j];
            }
            Seats seats(d,tickets,K,eta);
            if(date==1) {
                *first++=sum(seen.data(),k);
                *first++=tickets;
                *first++=seats.first;
                *first++=seats.repeat;
                *first++=seats.second;
            }
            m=x;
            M=X;
            X=seats.total();
            sample(d,k,tickets,X,pool.data(),x.data());
            if(sum(x.data(),k)!=X || X>K || X>tickets || tickets>2*M) return 4;
            auto snap=[&](count* dest) {
                std::copy(x.begin(),x.end(),dest);
                std::copy(m.begin(),m.end(),dest+k);
            };
            auto hit=[&](int j) {
                if(dates[j]<0) {
                    dates[j]=date;
                    snap(snaps+j*2*k);
                }
            };
            if(X<=cut) hit(0);
            if(!X) hit(1);
            if constexpr(grow) {
                if(X && (dates[2]<0 || dates[3]<0 || dates[4]<0)) {
                    double s=amplitude<graph,k>(x,X);
                    for(int j=0;j<3;j++) if(s>=params[8+j]) hit(2+j);
                }
                if(dates[5]<0 && X>=hurdle && M>=hurdle &&
                   exposure<graph,k>(x,m,X,M)>=level) {
                    count v=0;
                    for(int j=0;j<k;j++) v+=std::abs(x[j]*M-m[j]*X);
                    double w=static_cast<double>(v)/(X*M);
                    if(exposure<graph,k>(x,x,X,X)-.5*w*w>=level) hit(5);
                }
            }
            if(at<nt && date==times[at]) {
                snap(out+at*2*k);
                ++at;
            }
        } while(X>0 && (!grow || at<nt));
        std::fill(out+at*2*k,out+nt*2*k,0);
        out+=nt*2*k;
        dates+=events;
        snaps+=events*2*k;
    }
    return 0;
}
} // namespace

extern "C" int critical_run(void* g,int graph,count K,const double* params,int n,const count* init,
                           int nt,const count* times,count cut,count hurdle,count cap,
                           count* out,count* dates,count* snaps,count* first) {
    if(!g || n<=0 || nt<=0 || K<2 || K>(1<<27) || cut<0 || cap<times[nt-1]) return 1;
    try {
        Draw d{reinterpret_cast<bitgen_t*>(g)};
        #define GO(q,k) run<q,k>(d,K,params,n,init,nt,times,cut,hurdle,cap,out,dates,snaps,first)
        switch(graph) {
            case 0: return GO(0,36);
            case 1: return GO(1,36);
            case 2: return GO(2,6);
            case 3: return GO(3,6);
            default: return 1;
        }
        #undef GO
    } catch(const std::exception&) {
        return 5;
    }
}
