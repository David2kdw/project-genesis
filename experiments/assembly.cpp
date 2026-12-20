#include "assembly_world.hpp"

extern "C" const char* assembly_columns() { return names; }
extern "C" int assembly_width() { return NC; }

// Each path has rows for every reached count threshold, fixed-time censuses,
// then the last observed census at extinction, the largest threshold or the
// deadline. Unvisited rows stay zero with time -1, set in the caller.
extern "C" int simulate_assembly(bitgen_t* g,int d,count K,int collision,
        const double* param,const double* prob,int nrows,const count* initial,
        int worlds,count deadline,int levels,const count* thresholds,int fixed,
        const count* times,int halt,int pause,double* result) {
    try {
        Config config(d,K,collision,param,prob);
        Draw draw{g};
        World w(draw,config);
        double row[NC]{};
        if (d<2 || d>64 || levels<0 || fixed<0 || nrows<0 || K<=0) return 1;
        for(int i=0;i<worlds;++i) {
            int step=0,check=0;
            w.initialize(nrows,initial);
            for(count t=0;t<=deadline;++t) {
                w.plan();
                count n=w.record(t,row);
                while(step<levels && n>=thresholds[step]) {
                    std::copy_n(row,NC,result+(step++)*NC);
                }
                if(check<fixed && times[check]==t) {
                    std::copy_n(row,NC,result+(levels+check++)*NC);
                }
                if(t==deadline || row[1]==0 || (halt && levels && step==levels
                        && (halt==1 || check==fixed))) {
                    std::copy_n(row,NC,result+(levels+fixed)*NC);
                    break;
                }
                w.after=step>0;
                w.freeze=w.after && pause;
                w.replace();
            }
            result+=(levels+fixed+1)*NC;
        }
    } catch(const std::logic_error&) {
        return 2;
    } catch(const std::exception&) {
        return 3;
    }
    return 0;
}
