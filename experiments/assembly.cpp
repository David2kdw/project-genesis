// G1/G2. Dynamic complete-origin labels, no arrays proportional to capacity.
// Bare and single-circuit stocks are interchangeable within their offsets
// and incoming mark classes. Complete carriers never pool distinct origins.
#include "allocation.hpp"
#include <array>
#include <vector>
#include <stdexcept>
#include <new>
#include <string>
#include <utility>

namespace {
using allocation::count;
using allocation::Draw;
using Triple=std::array<count,3>;

// These names define the read-only output schema exposed by assembly_columns.
constexpr int NC=51;
const char* names =
    "time active bare writer reader complete aligned origins one_offset largest "
    "mass_simultaneous mass_reader mass_writer n_simultaneous n_reader n_writer "
    "birth_simultaneous birth_reader birth_writer common_square common_fourth "
    "cross compatible positive negative cross_now compatible_now positive_now negative_now "
    "valid_j matched_j same_origin other_valid viable held occupied any_writer any_reader "
    "all_square all_fourth compatible_mass "
    "later_origins later_count later_matched_origins later_matched_count "
    "later_age4 later_age32 later_age64 later_oldest later_largest early_offset";

struct Config {
    int d;
    count K;
    bool collision;
    double same,x,reset,gamma,g,h,keep;
    double w0,r0,j0,add_w,add_r,loss;
    // Per active reader class. First P(two), then P(one | not two).
    double viability[2][3][2];
    std::vector<double> theta,theta_cond;
    Config(int alphabet,count capacity,bool iid,const double* p,const double* prob)
        :d(alphabet),K(capacity),collision(iid),same(p[0]),x(p[1]),reset(p[2]),
         gamma(p[3]),g(p[4]),h(p[5]),keep(p[6]),w0(p[7]),r0(p[8]),j0(p[9]),
         add_w(p[10]),add_r(p[11]),loss(p[12]),theta(prob,prob+d),theta_cond(d) {
        double rem=1.;
        for(int i=0;i<d;++i) {
            theta_cond[i]=rem>0.?std::min(theta[i]/rem,1.):0.;
            rem-=theta[i];
        }
        for(int w=0;w<=1;++w) for(int i=0;i<3;++i) {
            double m=i==0 ? 1./d : (i==1 ? same:(1.-same)/(d-1));
            double s=w?g:gamma;
            double two=s*s*reset*m*(1-x);
            double mean=s*(1+reset*(m-x));
            viability[w][i][0]=two;
            viability[w][i][1]=(mean-2*two)/(1-two);
        }
    }
};

struct Read {
    Triple n{};          // incoming blank, matching or nonmatching
    Triple foreign{};    // included in n, both origins known and different
    count size() const {return n[0]+n[1]+n[2];}
};

struct Origin {
    int w,r,route;
    Read population{};
    count inherited=0; // marks supplied by the same uninterrupted complete origin
    bool late=false;
    int age=0;
    int next=-1;       // ephemeral map to next census slot
};

struct Census {
    count u=0;
    std::vector<count> w;
    std::vector<Read> r;
    std::vector<Origin> j;
    explicit Census(int d):w(d),r(d) {}
    void clear() {
        u=0;
        std::fill(w.begin(),w.end(),0);
        std::fill(r.begin(),r.end(),Read{});
        j.clear();
    }
};

struct Group {
    int w,r,id;
    count home,spare;
};
struct Destination {
    int w,id;
    count n;
};
struct Effects {
    count cross=0,compatible=0,positive=0,negative=0;
    void add(const Effects& y) {
        cross+=y.cross;
        compatible+=y.compatible;
        positive+=y.positive;
        negative+=y.negative;
    }
};

struct World {
    Draw& d;
    const Config& rule;
    Census a,b;
    std::vector<Group> source;
    std::vector<Destination> dest;
    count reserved=0,pool=0,free=0,marked=0,wins=0;
    Effects contacts{},recent{};
    bool after=false,freeze=false;
    Triple births{};
    explicit World(Draw& draw,const Config& c):d(draw),rule(c),a(c.d),b(c.d) {}
    double uniform() { return d.gen->next_double(d.gen->state); }
    int writer() { return static_cast<int>(uniform()*rule.d); }
    int reader() {
        double u=uniform();
        for (int i=0;i<rule.d-1;++i) if ((u-=rule.theta[i])<0) return i;
        return rule.d-1;
    }
    void initialize(int rows,const count* init) {
        a.clear();
        births={};
        contacts={};
        after=freeze=false;
        for (int i=0;i<rows;++i) {
            int w=init[4*i],r=init[4*i+1],s=init[4*i+2];
            count n=init[4*i+3];
            if(!n) continue;
            if(w<0 && r<0) a.u+=n;
            else if(r<0) a.w[w]+=n;
            else if(w<0) a.r[r].n[s]+=n;
            else {
                a.j.push_back({w,r,3});
                a.j.back().population.n[s]=n;
            }
        }
    }
    // Return how many have at least one viable ticket and how many have two.
    std::pair<count,count> active(const Read& x,bool w) {
        count good=0,doublets=0;
        for(int i=0;i<3;++i) {
            count n=x.n[i]-x.foreign[i];
            if(n<0) throw std::logic_error("inconsistent reads");
            const double* p=rule.viability[w][i];
            count two=d.bin(n,p[0]);
            doublets+=two;
            good+=two+d.bin(n-two,p[1]);
            if (!x.foreign[i]) continue;
            // Retain the joint real and counterfactual thermal work for public reads.
            count k=x.foreign[i];
            recent.cross+=k;
            if (i==1) recent.compatible+=k;
            count change=d.bin(k,rule.reset);
            count high=d.bin(change,i==1?rule.same:(1.-rule.same)/(rule.d-1));
            recent.positive+=d.bin(high,1.-1./rule.d);
            recent.negative+=d.bin(change-high,1./rule.d);
            count plus=d.bin(high,1.-rule.x);
            count minus=d.bin(change-high,rule.x);
            two=d.bin(plus,rule.g*rule.g);
            good+=two+d.bin(plus-two,2.*rule.g/(1.+rule.g))+d.bin(k-plus-minus,rule.g);
            doublets+=two;
        }
        return {good,doublets};
    }

    void stage(int w,int r,int id,count n,const Read* data=nullptr) {
        if(!n) return;
        count ok=0,two=0;
        if(r>=0) {
            auto draw=active(*data,w>=0);
            ok=draw.first;
            two=draw.second;
        } else {
            ok=d.bin(n,w>=0?rule.g:rule.gamma);
        }
        count local=d.bin(ok,rule.h);
        count extra=ok+two-local;
        reserved+=local;
        pool+=extra;
        if(local+extra) source.push_back({w,r,id,local,extra});
        if(w>=0 && n>local) {
            dest.push_back({w,id,n-local});
            marked+=n-local;
        }
    }
    void plan() {
        recent={};
        reserved=pool=marked=0;
        source.clear();
        dest.clear();
        stage(-1,-1,-1,a.u);
        for(int i=0;i<rule.d;++i) {
            stage(i,-1,-1,a.w[i]);
            stage(-1,i,-1,a.r[i].size(),&a.r[i]);
        }
        for(int i=0;i<static_cast<int>(a.j.size());++i) {
            Origin& origin=a.j[i];
            stage(origin.w,origin.r,i,origin.population.size(),&origin.population);
        }
        contacts.add(recent);
        free=rule.K-reserved;
        if(free<marked || free<0) throw std::logic_error("invalid free count");
        wins=rule.collision?allocation::occupied(d,pool,free):std::min(free,pool);
        if(wins>pool || wins>free || wins<0) throw std::logic_error("invalid coverage");
    }

    // For uniform matching, ignore seats assigned to nonreaders. Draw only
    // the marginal for reading children, without replacement across groups.
    void assign(Read& z,int r,count n,bool home,const Group& parent,Origin* child) {
        if(!n) return;
        if(home) {
            count visible=parent.w<0 ? 0:n;
            if(parent.r<0 && child && visible) visible=d.bin(n,rule.keep);
            z.n[0]+=n-visible;
            z.n[parent.w==r?1:2]+=visible;
            if(child && parent.id>=0) child->inherited+=visible;
            return;
        }
        if(n>free || marked>free) throw std::logic_error("short matching");
        count valid=d.hyper(free,marked,n);
        free-=n;
        z.n[0]+=n-valid;
        count remaining=marked;
        marked-=valid;
        for(auto& slot:dest) {
            if(!valid) break;
            count hit=d.hyper(remaining,slot.n,valid);
            remaining-=slot.n;
            slot.n-=hit;
            valid-=hit;
            int s=r==slot.w?1:2;
            z.n[s]+=hit;
            if(child && slot.id>=0) {
                if(parent.id!=slot.id) z.foreign[s]+=hit;
                else child->inherited+=hit;
            }
        }
        if(valid) throw std::logic_error("marked pool incomplete");
    }

    void children(const Group& parent,count n,bool home) {
        if(!n) return;
        int w=parent.w,r=parent.r;
        count only_w,only_r,both;
        if(w<0 && r<0) {
            if(freeze) {
                b.u+=n;
                return;
            }
            // Split a single categorical acquisition draw by conditional binomials.
            both=d.bin(n,rule.j0);
            only_w=n>both ? d.bin(n-both,rule.w0/(1.-rule.j0)):0;
            only_r=n>both+only_w ? d.bin(n-both-only_w,rule.r0/(1.-rule.j0-rule.w0)):0;
        } else {
            double pr=r<0 ? (freeze?0.:rule.add_r) : 1.-rule.loss;
            count nw=d.bin(n,w<0?(freeze?0.:rule.add_w):1.-rule.loss);
            both=d.bin(nw,pr);
            only_w=nw-both;
            only_r=d.bin(n-nw,pr);
        }
        b.u+=n-only_w-only_r-both;
        if(only_w) {
            if(w>=0) b.w[w]+=only_w;
            else for(int i=0;i<rule.d && only_w;++i) {
                count drawn=d.bin(only_w,1./(rule.d-i));
                b.w[i]+=drawn;
                only_w-=drawn;
            }
        }
        if(only_r) {
            if(r>=0) assign(b.r[r],r,only_r,home,parent,nullptr);
            else for(int i=0;i<rule.d && only_r;++i) {
                count drawn=i+1==rule.d ? only_r : d.bin(only_r,rule.theta_cond[i]);
                assign(b.r[i],i,drawn,home,parent,nullptr);
                only_r-=drawn;
            }
        }
        if(!both) return;
        if(parent.id>=0) {
            auto& old=a.j[parent.id];
            if(old.next<0) {
                old.next=static_cast<int>(b.j.size());
                b.j.push_back({w,r,old.route});
                b.j.back().late=old.late;
                b.j.back().age=old.age+1;
            }
            auto& line=b.j[old.next];
            assign(line.population,r,both,home,parent,&line);
        } else {
            int route=w>=0 ? 2 : (r>=0 ? 1:0);
            births[route]+=both;
            if(b.j.size()+both>2000000) throw std::length_error("too many new labels");
            for(count j=0;j<both;++j) {
                int cw=w<0?writer():w,cr=r<0?reader():r;
                b.j.push_back({cw,cr,route});
                b.j.back().late=after;
                auto& line=b.j.back();
                assign(line.population,cr,1,home,parent,&line);
            }
        }
    }
    void replace() {
        b.clear();
        count total=pool,needed=wins,assigned=0;
        for(const auto& g:source) {
            count extra=d.hyper(total,g.spare,needed);
            needed-=extra;
            total-=g.spare;
            assigned+=extra+g.home;
            children(g,g.home,true);
            children(g,extra,false);
        }
        if(needed || total || assigned!=wins+reserved) throw std::logic_error("invalid winners");
        std::swap(a,b);
    }

    count record(count t,double* out) const {
        count v=0,r=0,matched=0,complete=0,largest=0,valid=0,aligned=0,inherited=0;
        std::array<double,64> writers{},readers{};
        double sq=0.,fourth=0.,all_sq=0.,all_fourth=0.;
        int offset=-1;
        bool common=true;
        count late=0,late_total=0,late_aligned=0,late_good=0;
        count age4=0,age32=0,age64=0,oldest=0,biggest=0;
        int first=-1;
        bool uniform=true;
        Triple origins{},parts{};
        for(int i=0;i<rule.d;++i) {
            v+=a.w[i];
            r+=a.r[i].size();
        }
        for(const auto& line:a.j) {
            auto& x=line.population;
            count n=x.size();
            if(n<=0) throw std::logic_error("empty line");
            complete+=n;
            largest=std::max(largest,n);
            valid+=x.n[1]+x.n[2];
            matched+=x.n[1];
            inherited+=line.inherited;
            if(line.route!=3) {
                ++origins[line.route];
                parts[line.route]+=n;
            }
            if(line.late) {
                ++late;
                late_total+=n;
                if(line.w==line.r) {
                    ++late_aligned;
                    late_good+=n;
                }
                age4+=line.age<4;
                age32+=line.age<32;
                age64+=line.age<64;
                oldest=std::max<count>(oldest,line.age);
                biggest=std::max(biggest,n);
            } else {
                if(first<0) first=line.w;
                if(line.w!=first || line.w!=line.r) uniform=false;
            }
            writers[line.w]+=n;
            readers[line.r]+=n;
            double a2=static_cast<double>(n)*n;
            all_sq+=a2;
            all_fourth+=a2*a2;
            if(line.w==line.r) {
                aligned+=n;
                sq+=a2;
                fourth+=a2*a2;
            } else common=false;
            if(offset<0) offset=line.w;
            else if(offset!=line.w) common=false;
        }
        count active=a.u+v+r+complete;
        if(active>rule.K || active<0) throw std::logic_error("capacity violated");
        int j=0;
        out[j++]=t;
        out[j++]=active;
        out[j++]=a.u;
        out[j++]=v;
        out[j++]=r;
        out[j++]=complete;
        out[j++]=aligned;
        out[j++]=a.j.size();
        out[j++]=common && complete>0;
        out[j++]=largest;
        for(auto y:parts) out[j++]=y;
        for(auto y:origins) out[j++]=y;
        for(auto y:births) out[j++]=y;
        out[j++]=sq;
        out[j++]=fourth;
        for(auto z:{contacts,recent}) {
            out[j++]=z.cross;
            out[j++]=z.compatible;
            out[j++]=z.positive;
            out[j++]=z.negative;
        }
        out[j++]=valid;
        out[j++]=matched;
        out[j++]=inherited;
        out[j++]=valid-inherited-recent.cross;
        out[j++]=reserved+pool;
        out[j++]=reserved;
        out[j++]=reserved+wins;
        out[j++]=v+complete;
        out[j++]=r+complete;
        out[j++]=all_sq;
        out[j++]=all_fourth;
        // Count ordered pairs from distinct origins with compatible offsets.
        double margin=-sq;
        for(int i=0;i<rule.d;++i) margin+=writers[i]*readers[i];
        out[j++]=margin;
        out[j++]=late;
        out[j++]=late_total;
        out[j++]=late_aligned;
        out[j++]=late_good;
        out[j++]=age4;
        out[j++]=age32;
        out[j++]=age64;
        out[j++]=oldest;
        out[j++]=biggest;
        out[j++]=uniform ? first+1:0;
        if(j!=NC) throw std::logic_error("wrong record width");
        return complete;
    }
};
} // namespace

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
