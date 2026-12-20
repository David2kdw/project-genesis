// F5b. Iterate all twelve census cells in extended precision. The local,
// pooled and mutation probabilities are supplied from Convention.
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using Real = long double;

template <std::size_t N> void read(std::array<Real,N> &values) {
    for(auto &x:values) if(!(std::cin>>x)) throw std::runtime_error("invalid input");
}

int main() {
    std::cout << std::setprecision(21);
    int cfg,kind,number;
    while(std::cin>>cfg>>kind>>number) {
        std::array<Real,12> x;
        std::array<Real,16> mutation;
        std::array<Real,6> home,pool;
        read(x); read(mutation); read(home); read(pool);
        int now=0;
        while(number-->0) {
            int target;
            if(!(std::cin>>target) || target<now) return 2;
            for(;now<target;++now) {
                std::array<Real,4> stay{},send{};
                std::array<Real,3> free{0,0,1};
                Real proposals=0;
                for (int i=0;i<4;++i) {
                    Real mass=0;
                    for(int k=0;k<3;++k) {
                        int j=(i%2)*3+k;
                        mass+=x[3*i+k];
                        stay[i]+=x[3*i+k]*home[j];
                        send[i]+=x[3*i+k]*pool[j];
                    }
                    free[i/2]+=mass-stay[i];
                    free[2]-=mass;
                    proposals+=send[i];
                }
                Real V=free[0]+free[1]+free[2];
                Real load=proposals/V;
                Real c=(kind==0) ? (-std::expm1(-load)/load) : (1/(1+load));
                if(!(V>0 && load>0 && c>0 && c<=1)) return 3;
                for(auto &v:free) v*=c/V;
                for(int j=0;j<4;++j) {
                    Real stay0=0,stay1=0,spare=0;
                    for(int i=0;i<4;++i) {
                        Real p=mutation[4*i+j];
                        if(i<2) stay0+=stay[i]*p;
                        else stay1+=stay[i]*p;
                        spare+=send[i]*p;
                    }
                    x[3*j]=stay0+free[0]*spare;
                    x[3*j+1]=stay1+free[1]*spare;
                    x[3*j+2]=free[2]*spare;
                }
            }
            std::cout << cfg << ' ' << target;
            for(auto y:x) std::cout << ' ' << y;
            std::cout << '\n';
        }
    }
}
