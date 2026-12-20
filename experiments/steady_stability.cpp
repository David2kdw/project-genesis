// F4. Integer affine enclosure on the continuum of full biased roots.
// No arithmetic on doubles in the proof. See docs/theory/maintenance.md.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

using I = std::int64_t;
using W = __int128_t;
constexpr I Q = 1000000000000LL;
constexpr I guard = 10000*Q;
struct Split {};
template <class T> T ab(T x) { return x<0 ? -x : x; }

I narrow(W x) {
    if (ab(x)>guard) throw Split();
    return static_cast<I>(x);
}

struct Aff {
    // (p[0]+p[1]*u+p[2]*v+p[3]*w+e*eta)/Q with all variables in [-1,1].
    // eta is an independent (or arbitrarily dependent) residual.
    std::array<I,4> p;
    I e;
    Aff(int unit=0) : p{unit*Q,0,0,0}, e(0) {}
    static Aff value(I x) {
        Aff a;
        a.p[0]=narrow(x);
        return a;
    }
    static Aff axis(I lo, I hi, int i) {
        auto a=value((lo+hi)/2);
        a.p[i]=hi-a.p[0];
        return a;
    }
    I slope() const { return ab(p[1])+ab(p[2])+ab(p[3]); }
    I rad() const { return slope()+e; }
    I upper() const { return p[0]+rad(); }
    I lower() const { return p[0]-rad(); }
    I norm() const { return ab(p[0])+rad(); }
    Aff checked() const {
        if (norm()>guard || e<0) throw Split();
        return *this;
    }
};

Aff operator-(Aff a) {
    for (auto &v:a.p) v=-v;
    return a;
}
Aff operator+(Aff a,const Aff &b) {
    for (int i=0;i<4;++i) a.p[i]+=b.p[i];
    a.e+=b.e;
    return a.checked();
}
Aff operator-(const Aff &a,const Aff &b) { return a+(-b); }

Aff operator*(const Aff &a,const Aff &b) {
    if (!a.norm() || !b.norm()) return Aff();
    const W x=a.p[0],y=b.p[0];
    W residual=ab(x)*b.e+ab(y)*a.e+W(a.rad())*b.rad();
    Aff z;
    for (int i=0;i<4;++i) {
        W term=(i?W(a.p[i])*y:0)+x*b.p[i];
        z.p[i]=narrow(term/Q);
        residual+=ab(term%Q);
    }
    z.e=narrow((residual+Q-1)/Q);
    return z.checked();
}

Aff operator/(const Aff &a,const Aff &b) {
    if (b.lower()<=0) throw Split();
    Aff z;
    const W den=b.p[0];
    W residual=W(a.e)*Q;
    for (int i=0;i<4;++i) {
        // Choose an affine guess and bound a-b*guess in scaled integer units.
        W term=W(a.p[i])*Q-(i?W(z.p[0])*b.p[i]:0);
        z.p[i]=narrow(term/den);
        residual+=ab(term%den);
    }
    residual+=ab(W(z.p[0]))*b.e+W(z.slope())*b.rad();
    z.e=narrow((residual+b.lower()-1)/b.lower());
    return z.checked();
}

using Poly = std::array<Aff,8>;
using Matrix = std::array<std::array<Aff,7>,7>;

Poly characteristic(const Matrix &J) {
    // Determinant of xI-J by partial permutations. Index = selected columns.
    std::array<Poly,128> dp;
    dp[0][0]=1;
    for (int mask=0;mask<127;++mask) {
        const int i=__builtin_popcount(static_cast<unsigned>(mask));
        for (int j=0;j<7;++j) if (!(mask&(1<<j))) {
            if (j!=i && !J[i][j].norm()) continue;
            int inversions=__builtin_popcount(static_cast<unsigned>(mask>>(j+1)));
            Poly &out=dp[mask|(1<<j)];
            for (int k=0;k<=i;++k) {
                if (!dp[mask][k].norm()) continue;
                Aff v=(inversions&1)?-dp[mask][k]:dp[mask][k];
                if (j==i) out[k+1]=out[k+1]+v;
                out[k]=out[k]-v*J[i][j];
            }
        }
    }
    return dp[127]; // constant coefficient first
}

// Similarity transform on the tangent to n=1. Divide the four odd coordinates
// by the equilibrium writer bias. Square amplitudes are rational functions.
Matrix capped(const Aff &lambda,const Aff &mu,const Aff &t,bool prune,bool &excluded) {
    Aff a=Aff::value(836000000000), b=Aff::value(342000000000);
    Aff v=1-2*mu, v2=v*v;
    Aff h=Aff::value(709650000000)*lambda, j=Aff::value(228285000000)*lambda;
    Aff m=a-h,l=b-j,N=m+l*t,G=b-Aff::value(280139040000)*lambda;
    Aff B=G/N,A=1-B*t,H=h+j*t;
    Aff L=l/N, C=t+(1-v)*N/(v*G), E=t+(1-v2)*N/(v2*G);
    Aff mc=1+(1-v)*l/(v*G), me=1+(1-v2)*l/(v2*G);
    Aff U=h+j*C,V=1-U;
    Aff f=(C*t+v*H)/(1+v*C*(h/E+j)), d=f/E;
    Aff residual=v2*(U+C*V*me*d)-C*C;
    if (prune && (residual.lower()>0 || residual.upper()<0)) {
        excluded=true;
        return {};
    }
    Aff X=f/v-H,T=V/N,w2=X/(V*mc);
    return Matrix{{
        {-v*L*X/C,v*h,v*j,v*(1-h)*mc*w2/C,v*m*T*w2,-v*j*mc*w2/C,v*l*T*w2},
        {-v2*B*me*d,v2*A,v2*B,0,0,0,0},
        {v*(j-L*X),0,0,v*w2*((1-h)*mc+m*T),0,v*w2*(-j*mc+l*T),0},
        {-v*B*mc,0,0,v*A,0,v*B,0},
        {-v*B*mc/C,0,0,0,v*A,0,v*B},
        {-v2*L*V*me*d,v2*T*m,v2*T*l,v2*(1-h)*me*d,v2*h,-v2*j*me*d,v2*j},
        {0,0,0,1,0,0,0}
    }};
}

struct Box {
    std::array<I,3> lo,hi;
};
struct Totals {
    I verified=0,excluded=0;
    int depth=0;
    std::array<I,7> bound;
    Totals() { bound.fill(guard); }
};

bool trace=false;
bool pruning=true;

void check(const Box &box, Totals &res, int depth=0) {
    try {
        Aff lambda=Aff::axis(box.lo[0],box.hi[0],1);
        Aff mu=Aff::axis(box.lo[1],box.hi[1],2);
        Aff t=Aff::axis(box.lo[2],box.hi[2],3);
        bool excluded=false;
        Matrix J=capped(lambda,mu,t,pruning,excluded);
        std::array<I,7> bound{};
        if (excluded) {
            ++res.excluded;
        } else {
            Poly poly=characteristic(J);
            if (poly[7].lower()!=Q || poly[7].upper()!=Q) {
                throw std::logic_error("characteristic polynomial is not monic");
            }
            for (int d=7;d>=2;--d) {
                // Use monic Schur reduction. For the final linear term we
                // already know the sign at +1 from the simple crossing.
                bound[7-d]=Q-poly[0].norm();
                if (bound[7-d]<=0) throw Split();
                Aff den=1-poly[0]*poly[0];
                Poly next;
                for (int i=1;i<d;++i) next[i-1]=(poly[i]-poly[0]*poly[d-i])/den;
                next[d-1]=1;
                poly=next;
            }
            bound[6]=Q-poly[0].upper();
            if (bound[6]<=0) throw Split();
            ++res.verified;
            for (int i=0;i<7;++i) res.bound[i]=std::min(res.bound[i],bound[i]);
        }
        res.depth=std::max(res.depth,depth);
        if (trace) {
            std::cerr << (excluded?"exclude":"pass");
            for (int i=0;i<3;++i) std::cerr << ',' << box.lo[i] << ',' << box.hi[i];
            if (!excluded) for (I v:bound) std::cerr << ',' << v;
            std::cerr << '\n';
        }
        return;
    } catch (Split &) {
        // Split the widest dimension after fixed rescalings.
        std::array<I,3> weight{2,24,2};
        int j=-1;
        I widest=0;
        for (int i=0;i<3;++i) {
            I width=box.hi[i]-box.lo[i];
            if (width>1 && width*weight[i]>widest) {
                widest=width*weight[i];
                j=i;
            }
        }
        if (j<0 || depth>100) {
            for (int i=0;i<3;++i) std::cerr << box.lo[i] << ' ' << box.hi[i] << '\n';
            throw std::runtime_error("undecided interval");
        }
        Box a=box,b=box;
        a.hi[j]=b.lo[j]=(box.lo[j]+box.hi[j])/2;
        check(a,res,depth+1);
        check(b,res,depth+1);
    }
}

I axis_arg(const char *p) {
    I x=std::stoll(p);
    if (x<0 || x>Q) throw std::invalid_argument("axis must be in range [0,Q]");
    return x;
}

int main(int argc,char **argv) {
    if (argc==5 && std::string(argv[1])=="point") {
        bool excluded=false;
        auto J=capped(Aff::value(axis_arg(argv[2])),Aff::value(axis_arg(argv[3])),
                      Aff::value(axis_arg(argv[4])),false,excluded);
        auto print=[](const Aff &x){std::cout << x.lower() << ',' << x.upper() << '\n';};
        for (auto &row:J) for (auto &x:row) print(x);
        for (auto &term:characteristic(J)) print(term);
        return 0;
    }
    for (int j=1;j<argc;++j) {
        if (std::string(argv[j])=="trace") trace=true;
        else if (std::string(argv[j])=="all") pruning=false;
        else throw std::invalid_argument("unknown argument");
    }
    std::cout << "scale,lambda_low,lambda_high,t_low,t_high,mu_low,mu_high,"
              << "exclude,pass,depth,gap7,gap6,gap5,gap4,gap3,gap2,gap1_upper\n";
    for (I i=0;i<20;++i) {
        Box box{{i*Q/20,0,479*Q/1000},{(i+1)*Q/20,Q/50,Q}};
        Totals res;
        check(box,res);
        std::cout << Q;
        for (int j:{0,2,1}) std::cout << ',' << box.lo[j] << ',' << box.hi[j];
        std::cout << ',' << res.excluded << ',' << res.verified << ',' << res.depth;
        for (I v:res.bound) std::cout << ',' << v;
        std::cout << std::endl;
    }
}
