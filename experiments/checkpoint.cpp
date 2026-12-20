// H3b. Export a G trajectory's two latest census layers before a disturbance.
#include "assembly_world.hpp"

extern "C" int snapshot(bitgen_t* gen,int d,count K,const double* par,const double* prob,
                        count freeze,count T,int nt,const count* times,int worlds,
                        int maxrows,count* lengths,count* data,double* path) {
    if(!gen || d<2 || d>64 || K<=0 || freeze<0 || freeze>=T || maxrows<1) return 1;
    try {
        Config rule(d,K,false,par,prob);
        if(rule.loss!=0.) return 2;
        Draw draw{gen};
        World w(draw,rule);
        count init[4]{-1,-1,0,K};
        for(int i=0;i<worlds;i++) {
            w.initialize(1,init);
            int at=0;
            for(count t=0;t<T;++t) {
                w.plan();
                if(at<nt && t==times[at]) {
                    w.record(t,path);
                    path+=NC;
                    ++at;
                }
                w.freeze=t>=freeze;
                w.replace();
            }
            if(at!=nt) return 3;
            // After replacement a is the census at T. b is that at T-1
            // with the index of the uninterrupted descendant assigned to next.
            // No origin can have been born after the freeze date.
            const auto& prior=w.b;
            const auto& now=w.a;
            int entries=0;
            auto add=[&](int u,int r,int route,int age,count m,count n) {
                if(!m && !n) return;
                if(entries==maxrows) throw std::length_error("increase maxrows");
                count* row=data+6*entries++;
                row[0]=u;
                row[1]=r;
                row[2]=route;
                row[3]=age; // age at T-1, not T
                row[4]=m;
                row[5]=n;
            };
            add(-1,-1,-1,-1,prior.u,now.u);
            for(int j=0;j<d;j++) {
                add(j,-1,-1,-1,prior.w[j],now.w[j]);
                add(-1,j,-1,-1,prior.r[j].size(),now.r[j].size());
            }
            int found=0;
            for(const auto& line:prior.j) {
                count n=0;
                if(line.next>=0) {
                    const auto& child=now.j.at(line.next);
                    if(child.w!=line.w || child.r!=line.r || child.route!=line.route ||
                       child.age!=line.age+1) return 4;
                    n=child.population.size();
                    ++found;
                }
                add(line.w,line.r,line.route,line.age,line.population.size(),n);
            }
            if(found!=int(now.j.size())) return 5;
            lengths[i]=entries;
            data+=6*maxrows;
        }
    } catch(const std::length_error&) {
        return 6;
    } catch(const std::exception&) {
        return 7;
    }
    return 0;
}
