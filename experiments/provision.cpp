#include "provider.hpp"

extern "C" int provision_run(void* g,int k,count K,int worlds,const count* labels,
                             const double* access,int scramble,const double* params,
                             const count* current,const count* previous,
                             int nt,const count* times,double* out,count* by_label) {
    if(!g || k<1 || nt<1 || worlds<1) return 4;
    try {
        Draw rng{reinterpret_cast<bitgen_t*>(g)};
        World world(rng,k,K,labels,access,scramble!=0,params);
        for(int i=0;i<worlds;i++) {
            world.reset(current,previous);
            int at=0;
            for(count t=1;t<=times[nt-1];t++) {
                int err=world.renewal();
                if(err) return err;
                // Both observed input layers, all labels and marks now blank.
                // Preserve scheduled dates, final zero counts and cumulative values.
                if(!world.X && !world.M) t=times[at];
                if(t==times[at]) {
                    world.record(t,out,by_label);
                    out+=width;
                    by_label+=k;
                    ++at;
                }
            }
            if(at!=nt) return 5;
        }
    } catch(const std::exception&) {
        return 6;
    }
    return 0;
}
