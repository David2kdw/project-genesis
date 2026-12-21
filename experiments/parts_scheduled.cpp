// H4i. Replace the composition-dependent mark effect by a predictable schedule.
#include "parts_control.hpp"
#include <exception>
extern "C" int scheduled_run(void* state,allocation::count K,const double* p,int n,
                    allocation::count start,allocation::count low,allocation::count cap,
                    const double* info,const double* table,double* controls,
                    allocation::count* hits,allocation::count* first) {
    using namespace blind;
    if(!state || K<2 || K>999999999 || start>K || start<=low || low<0 || cap<1 || n<=0)
        return 1;
    try {
        partscv::Score score(K,p,info,table);
        Law blank(p);
        Draw r{reinterpret_cast<bitgen_t*>(state)};
        for(int i=0;i<n;i++) {
            count x=start,y=start,t=0,hit=0;
            double ctrl=0.;
            while(x) {
                if(t>=cap) return 3;
                double gain=1.+info[7]*std::expm1(-t*info[8]);
                if(gain<0. || gain>1.) return 4;
                double a[3];
                for(int j=0;j<3;j++) a[j]=(1.-gain)*p[j]+gain*p[j+3];
                Law marked(a);
                count shown=r.hyper(K,y,x);
                count v=blank.draw(r,x-shown);
                v+=marked.draw(r,shown);
                Seats s(r,v,K,p[6]);
                if(!t) {
                    *first++=shown; *first++=v; *first++=s.first;
                    *first++=s.repeat; *first++=s.second;
                }
                if(!hit) ctrl+=score.term(x,y,t,gain*double(x*y)/K,v,s);
                ++t;
                y=x; x=s.total();
                if(!hit && x<=low) hit=t;
            }
            *hits++=hit; *hits++=t; *controls++=ctrl;
        }
        return 0;
    } catch(const std::exception&) {
        return 2;
    }
}
