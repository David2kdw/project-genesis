// Independent random streams for design and source population. A new bit
// always costs one visit. No adaptive continuation sees an unobserved bit.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numpy/random/bitgen.h>

namespace sharp {
enum Mode { FIXED, CENTER, COUNT, RECYCLE, SINGLE, BLOCK, WAIT, NESTED, RETURN, LAYERS };
enum Source { UNIFORM, PERIODIC, RENEWAL, ONCE, MIXED, MIX003, MIX001 };

struct Stream {
    bitgen_t* g;
    double u() { return g->next_double(g->state); }
    double pos() { return 1.-u(); }
};

struct Record {
    Stream& rng;
    int family;
    bool active, transient = false;
    std::int64_t due = 0, period = 0;
    double chance = 0.;
    Record(Stream& gen, int family_, double p)
        : rng(gen), family(family_), active(gen.u()<p) {
        if (!active) return;
        if (family==PERIODIC) {
            period = std::int64_t(2./rng.pos()-1.);
            due = 1+std::int64_t(period*rng.u());
        } else if (family==RENEWAL || family==ONCE) {
            due = std::int64_t(1./rng.pos());
        } else {
            chance = rng.pos();
            double mass = family==MIXED ? .01 : (family==MIX003 ? .003 : .001);
            transient = family>=MIXED && rng.u()<mass;
        }
    }
    bool bit(int j) {
        if (!active) return false;
        if (family==UNIFORM || family>=MIXED) {
            bool x = rng.u()<chance;
            if (x && transient) active = false;
            return x;
        }
        if (j!=due) return false;
        if (family==PERIODIC) due += period;
        else if (family==RENEWAL)
            due += std::int64_t(std::sqrt(2./rng.pos()+.25)-.5);
        else active = false;
        return true;
    }
};

struct Survey {
    Stream design, signal;
    int family, mode;
    int B, M, Q, radius, k, D, R;
    double p, z2, c;
    int depth;
    const std::int64_t* counts;
    void run(double* out) {
        int n=0, paid=0, discarded=0;
        double sum=0.;
        if (mode==NESTED) {
            int m = depth;
            for (; n<counts[0]; ++n) {
                while (n>=counts[m-1]) --m;
                Record f(signal,family,p);
                for (int j=1;j<=m;++j) {
                    ++paid;
                    if (f.bit(j)) {
                        sum += 1./counts[j-1];
                        break;
                    }
                }
            }
            sum *= n;
        } else if (mode==RETURN) {
            // The estimator clips at n0. A final visit whose outcome
            // cannot affect the credit is skipped at the cap or ceiling.
            int n0 = (depth==1 ? B : B/2), credit=0;
            while (n<n0 && credit<n0) {
                ++n; ++paid;
                Record f(signal,family,p);
                if (!f.bit(1)) continue;
                for (int j=1;j<=depth;++j) {
                    if (++credit>=n0 || j==depth) break;
                    ++paid;
                    if (f.bit(j+1)) break;
                }
            }
            sum = double(credit)/n0*n;
        } else while (paid<B) {
            // In fixed designs, materializing the next preassigned
            // length lazily is equivalent to doing so at the beginning.
            int length=0;
            double r=0., offset=0.;
            if (mode==FIXED || mode==RECYCLE)
                length = int(std::min(double(M),1./design.pos()));
            else if (mode==COUNT)
                length = std::min(Q,int(1./(1.-design.u()*Q/(Q+1.))));
            else if (mode==CENTER) {
                r = .5/(1.-design.u()*(1.-.5/radius));
                double shift = design.u();
                int lo = int(std::ceil(-r-shift));
                length = int(std::floor(r-shift))-lo+1;
                offset = lo+shift;
            }
            int left=B-paid;
            if (mode<=COUNT && length>left) break;
            Record f(signal,family,p);
            int used=0;
            auto next=[&](){return (++used<=left) && f.bit(used);};
            double val=0.;
            if (mode==LAYERS) {
                // depth = layer ratio. counts holds demands indexed by gap.
                int threshold=int(std::min(double(M/2),1./design.pos()));
                int limit=int(counts[2*threshold]);
                int through=limit==counts[M] ? M : 2*depth*limit;
                int slack=1;
                while (slack<=limit && used<=left && !next()) ++slack;
                while (slack<=limit && used<=left) {
                    int start=used;
                    while (used-start<through && used<=left && !next()) {}
                    if (used>left) break;
                    int gap=used-start;
                    if (slack==1 && gap==1) val=1.;
                    int demand=int(counts[gap]);
                    if (demand>limit) break;
                    if (demand>=slack) { val+=gap; break; }
                    slack+=gap-demand;
                }
            } else if (mode==FIXED || mode==RECYCLE) {
                for (int j=1;j<=length && used<=left;++j)
                    if (next()) { val=j; break; }
                if (mode==FIXED) while (used<length) next(); // prepaid
            } else if (mode==COUNT) {
                int count=0;
                for (int j=0;j<length;++j) count+=next();
                if (count) val=(double(Q)/(Q+1.))*(length+1)/(count*z2);
            } else if (mode==CENTER) {
                double a=-1., b=-1., first=0.;
                for (int j=0;j<length;++j) if (next()) {
                    if (!j) first=1.;
                    double pos=offset+j;
                    if (pos<0.) a=-pos;
                    else if (b<0.) b=pos;
                }
                double score = (a<0. && b<0. ? 0. :
                         (a>=0. && b>=0. ? .5*(a+b) : r+std::max(a,b)));
                val=((1.-.5/radius)*score+.75*first)/c;
            } else if (mode==SINGLE || mode==BLOCK) {
                int starts = mode==BLOCK ? k : 1;
                int first=0,last=0;
                for (int j=1;j<=starts && used<=left;++j) if (next()) {
                    if (!first) first=j;
                    last=j;
                }
                if (first) {
                    while (used<=left && used-last<M && !next()) {}
                    val=double(used-first)/starts;
                }
            } else { // WAIT
                bool selected=false;
                while (used<k && used<=left && !(selected=next())) {}
                if (selected) {
                    for (int j=0;j<D && used<=left;++j) {
                        int before=used;
                        while (used<=left && used-before<k*R && !next()) {}
                        val += (used-before+k-1)/k;
                    }
                    val/=D;
                }
            }
            if (used>left) {
                discarded=left;
                paid=B;
                break;
            }
            if (used==0) { paid=-1; break; }
            paid+=used;
            sum+=val;
            ++n;
        }
        out[0]=n ? sum/n : .5;
        out[1]=paid;
        out[2]=n;
        out[3]=discarded;
    }
};
} // namespace

extern "C" int survey(void* a,void* b,int family,int method,double p,
                      int budget,int cap,int cutoff,int radius,int k,int d,int rounds,
                      double z2,double c,int depth,const std::int64_t* counts,
                      int samples,double* out) {
    using namespace sharp;
    if (!a || !b || family<0 || family>MIX001 || method<0 || method>LAYERS ||
        !(p>=0. && p<=1.) || samples<=0 || budget<=0 || budget>10000000 ||
        cap<=0 || cutoff<=0 || radius<=0 || k<=0 || d<=0 || rounds<=0 ||
        !counts || !out || depth<=0) return 1;
    Survey s{{static_cast<bitgen_t*>(a)},{static_cast<bitgen_t*>(b)},
             family,method,budget,cap,cutoff,radius,k,d,rounds,p,z2,c,depth,counts};
    for (int i=0;i<samples;++i) s.run(out+4*i);
    return 0;
}
