// H2. Exact unreserved counts, complete labels and aggregate path scores.
// See docs/theory/audience.md for conditioning and observation conventions.
#include "blind.hpp"
using namespace blind;
constexpr int max_labels=32;
constexpr int width=20;

struct Clock {
    double a,b,q,p,g2R,kappa,u,h,eta,discount,invK;
    Law blank,read;
    Clock(const double* t,count K):
        a(t[0]),b(t[1]),q(t[2]),p(t[3]),g2R(t[4]),kappa(t[5]),u(t[6]),h(t[7]),
        eta(t[8]),discount(t[9]),invK(1./K),blank(t+10),read(t+13) {}

    // Bias-corrected centre under the neutral filter at the observed state.
    double centre(double n,double m,double z,double& bias) const {
        double stay=std::exp(-z);
        double f=-std::expm1(-z);
        double after=std::exp(-eta*(z-f));
        double next=-std::expm1(-z-eta*(z-f));
        double spread=stay*(f-z*stay);
        double F1=after*(1.-eta*stay), F2=eta*after*(2.-eta*stay);
        double bs=.5*(F1*z*stay+F2*spread+stay*after*eta*eta*(z-f));
        double e=kappa*m, A=a+b*e;
        double V=n*(A+2*g2R*(q+(p-q)*e)-A*A)-b*b*n*n*kappa*kappa*m*(1.-m);
        double der=1.+eta*f;
        double curve=stay*after*(eta*stay-der*der);
        bias=bs+.5*curve*V;
        return next;
    }
};

extern "C" int audience_run(void* bitgen,int k,count K,int worlds,
                            const double* param,const count* x0,const count* m0,
                            int nt,const count* times,double* out,count* by_label) {
    if(!bitgen || k<2 || k>max_labels || nt<=0) return 1;
    Clock c(param,K);
    Draw d{reinterpret_cast<bitgen_t*>(bitgen)};
    for(int iworld=0;iworld<worlds;iworld++) {
        count prev[max_labels],x[max_labels],pool[max_labels],take[max_labels];
        std::copy_n(x0,k,x);
        std::copy_n(m0,k,prev);
        count X=sum(x,k),M=sum(prev,k);
        double ticket=0.,people=0.,raw=0.,weight=0.,lag_sum=0.;
        count minimum=X;
        int at=0;
        for(count date=1;date<=times[nt-1];++date) {
            count left=K,viable=0,own=0,foreign=0;
            double lag=0.;
            double avg=static_cast<double>(X)/k,old_avg=static_cast<double>(M)/k;
            for(int j=0;j<k;j++) lag+=(x[j]-avg)*(prev[j]-old_avg);
            lag*=c.invK;
            lag_sum+=lag;
            for(int j=0;j<k;j++) {
                if(x[j]==0) { pool[j]=0; continue; }
                assign(d,k,left,x[j],prev,take);
                left-=x[j];
                count a=d.bin(take[j],c.u), b=d.bin(sum(take,k)-take[j],c.h);
                own+=a;
                foreign+=b;
                pool[j]=c.read.draw(d,a+b)+c.blank.draw(d,x[j]-a-b);
                viable+=pool[j];
            }
            if(left<0 || viable<0 || viable>2*X || own+foreign>std::min(X,M)) return 2;
            Seats seats(d,viable,K,c.eta);
            count winners=seats.total();
            if(winners>K || winners>viable) return 3;
            minimum=std::min(winners,minimum);
            std::copy_n(x,k,prev);
            sample(d,k,viable,winners,pool,x);
            double n=X*c.invK,m=M*c.invK;
            double P=n*(c.a+c.b*c.kappa*m),bias=0.;
            double base=c.centre(n,m,P,bias);
            ticket=c.discount*ticket+(viable-K*P);
            people=c.discount*people+((winners-K*base)-bias);
            raw=c.discount*raw+(winners-K*base);
            weight=c.discount*c.discount*weight+1.;
            if(date==times[at]) {
                int alive=0;
                double contrast=0.;
                avg=static_cast<double>(winners)/k;
                for(int j=0;j<k;j++) {
                    alive+=x[j]>0;
                    contrast+=(x[j]-avg)*(x[j]-avg);
                    if(x[j]<0 || x[j]>pool[j]) return 4;
                }
                out[0]=date;
                out[1]=M;
                out[2]=X;
                out[3]=own;
                out[4]=foreign;
                out[5]=viable;
                out[6]=seats.first;
                out[7]=seats.repeat;
                out[8]=seats.second;
                out[9]=winners;
                out[10]=alive;
                out[11]=minimum;
                out[12]=contrast*c.invK;
                out[13]=lag;
                out[14]=lag_sum/date;
                out[15]=weight;
                out[16]=ticket;
                out[17]=people;
                out[18]=raw;
                out[19]=bias;
                out+=width;
                std::copy_n(x,k,by_label);
                by_label+=k;
                at++;
            }
            M=X;
            X=winners;
        }
        if(at!=nt) return 5;
    }
    return 0;
}
