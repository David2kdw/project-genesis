// H3. Current carrier assignment against a finite collection of stored marks.
// All provenance labels are copied without changes. No storage proportional to K.
#include "blind.hpp"
#include <array>
#include <vector>
#include <algorithm>
#include <exception>

namespace {
using namespace blind;
using std::vector;
using Pair = std::array<count,2>;
constexpr int width=24;

struct Role {
    int w,r,group;
    bool complete;
};

struct Read {
    Pair n{};  // matching, incompatible
    count total() const {return n[0]+n[1];}
};

struct World {
    Draw &rng;
    int k;
    count K;
    const double* filter;
    bool shuffle;
    double g,plain,eta,benefit,harm,baseline;
    Law law[2][3];
    vector<Role> role;
    vector<Read> seen,mix;
    vector<count> count_group,x,old,pool;
    vector<int> destinations;
    count X=0,M=0,winners=0,tickets=0;
    count opportunities=0,cross=0,foreign=0,foreign_matching=0;
    count compatible=0,unlike=0,reading=0;
    count cum_visible=0,cum_attempts=0,cum_viable=0;
    double sum_gain=0.,sum_work=0.;
    count first=0,retry=0,extra=0;

    World(Draw& d,int types,count cap,const count* labels,
          const double* access,bool scramble,const double* p):
        rng(d),k(types),K(cap),filter(access),shuffle(scramble),
        g(p[0]),plain(p[1]),eta(p[2]),benefit(p[3]),harm(p[4]),baseline(p[5]),
        law{{Law(p+6),Law(p+9),Law(p+12)},{Law(p+15),Law(p+18),Law(p+21)}},
        seen(k),mix(128),count_group(128),x(k),old(k),pool(k) {
        for(int i=0;i<k;i++) {
            const count* a=labels+3*i;
            role.push_back({int(a[0]),int(a[1]),int(a[2]),a[0]>=0 && a[1]>=0});
        }
        destinations.reserve(k);
    }

    void reset(const count* now,const count* previous) {
        std::copy_n(now,k,x.data());
        std::copy_n(previous,k,old.data());
        cum_visible=cum_attempts=cum_viable=0;
        sum_gain=sum_work=0.;
    }

    void contact() {
        X=M=reading=opportunities=cross=foreign=foreign_matching=compatible=unlike=0;
        destinations.clear();
        for(int i=0;i<k;i++) {
            X+=x[i];
            M+=old[i];
            if(old[i] && role[i].w>=0) destinations.push_back(i);
            if(shuffle && role[i].r>=0) {
                int h=role[i].group;
                count_group[h]=0;
                mix[h].n={};
            }
        }
        // Nonreaders can be assigned last and then integrated out.
        count free=K;
        for(int i=0;i<k;i++) {
            seen[i].n={};
            if(x[i]==0 || role[i].r<0) continue;
            count need=x[i],slots=free;
            free-=need;
            reading+=need;
            for(int j:destinations) {
                if(!need) break;
                count hit=rng.hyper(slots,old[j],need);
                slots-=old[j];
                if(!hit) continue;
                old[j]-=hit;
                need-=hit;
                count read=rng.bin(hit,filter[i*k+j]);
                int mismatch=role[i].r!=role[j].w;
                seen[i].n[mismatch]+=read;
                if(role[i].complete && role[j].complete) {
                    opportunities+=hit;
                    if(i!=j) {
                        cross+=hit;
                        foreign+=read;
                        if(!mismatch) foreign_matching+=read;
                    }
                }
            }
            compatible+=seen[i].n[0];
            unlike+=seen[i].n[1];
            if(shuffle) {
                int h=role[i].group;
                count_group[h]+=x[i];
                for(int m=0;m<2;m++) mix[h].n[m]+=seen[i].n[m];
            }
        }
        if(shuffle) for(int i=0;i<k;i++) {
            int h=role[i].group;
            if(!x[i] || h<0) continue;
            assign(rng,2,count_group[h],x[i],mix[h].n.data(),seen[i].n.data());
            count_group[h]-=x[i];
        }
        double gain=compatible*benefit+unlike*harm;
        sum_gain+=gain;
        sum_work+=gain+reading*baseline;
        cum_visible+=compatible+unlike;
    }

    int renewal() {
        contact();
        tickets=0;
        count check1=0,check2=0;
        for(int i=0;i<k;i++) {
            if(x[i]==0) {pool[i]=0; continue;}
            auto& a=role[i];
            if(a.r<0) pool[i]=rng.bin(x[i],a.w<0 ? plain:g);
            else {
                auto& r=seen[i];
                if(r.total()>x[i]) return 1;
                auto& output=law[a.w<0?1:0];
                pool[i]=output[0].draw(rng,x[i]-r.total())+output[1].draw(rng,r.n[0])
                         +output[2].draw(rng,r.n[1]);
                check1+=r.n[0];
                check2+=r.n[1];
            }
            tickets+=pool[i];
        }
        if(check1!=compatible || check2!=unlike || tickets<0 || tickets>2*X ||
           compatible+unlike>std::min(reading,M) || X>K || cross>opportunities ||
           foreign>cross || foreign_matching>compatible) return 2;
        Seats seats(rng,tickets,K,eta);
        first=seats.first;
        retry=seats.repeat;
        extra=seats.second;
        winners=seats.total();
        cum_viable+=tickets;
        cum_attempts+=tickets+retry;
        std::copy_n(x.data(),k,old.data());
        sample(rng,k,tickets,winners,pool.data(),x.data());
        return winners>K || winners>tickets ? 3:0;
    }

    void record(count date,double* out,count* labels) const {
        count complete=0,origins=0,top=0,aligned=0;
        double hhi=0.;
        for(int i=0;i<k;i++) {
            labels[i]=x[i];
            if(!x[i]) continue;
            if(role[i].complete) {
                complete+=x[i];
                ++origins;
                top=std::max(top,x[i]);
                hhi+=static_cast<double>(x[i])*x[i];
                if(role[i].w==role[i].r) aligned+=x[i];
            }
        }
        if(complete) hhi/=static_cast<double>(complete)*complete;
        int j=0;
        out[j++]=date;
        out[j++]=M;
        out[j++]=X;
        out[j++]=opportunities;
        out[j++]=cross;
        out[j++]=foreign;
        out[j++]=foreign_matching;
        out[j++]=compatible;
        out[j++]=unlike;
        out[j++]=tickets;
        out[j++]=first;
        out[j++]=retry;
        out[j++]=extra;
        out[j++]=winners;
        out[j++]=complete;
        out[j++]=origins;
        out[j++]=aligned;
        out[j++]=top;
        out[j++]=hhi;
        out[j++]=cum_visible;
        out[j++]=cum_viable;
        out[j++]=cum_attempts;
        out[j++]=sum_gain;
        out[j++]=sum_work;
    }
};
} // namespace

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
