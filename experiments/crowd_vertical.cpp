// Laplace exponents of two immigration schedules under a common branching law.
// See genesis/crowdclock.py for the NumPy reference and truncation budgets.
#include <algorithm>

extern "C" void backward_crowd(int n,int T,int N,const double* line,const double* setup,
                               const double* arrivals,const double* acceptance,double* result){
    const double h0=setup[0],h1=setup[1],l=setup[2];
    const double r0=setup[3],r1=setup[4],t0=setup[5],t1=setup[6];
    // Keep one slab of eight vectors in cache through the whole backward pass.
    constexpr int B=256;
    for(int off=0;off<n;off+=B){
        int stop=std::min(B,n-off);
        alignas(64) double U[B],V[B],X[B],Y[B],A[B],C[B],D[B],E[B];
        for(int i=0;i<stop;++i){
            U[i]=h0*line[off+i]; V[i]=h0*line[n+off+i];
            X[i]=h1*line[off+i]; Y[i]=h1*line[n+off+i];
            A[i]=C[i]=D[i]=E[i]=0.;
        }
        for(int j=N;j>=1;--j){
            if(j<=T){
                auto a=arrivals+4*j;
                for(int i=0;i<stop;++i){
                    A[i]+=a[0]*U[i]+a[1]*X[i];
                    C[i]+=a[0]*V[i]+a[1]*Y[i];
                    D[i]+=a[2]*U[i]+a[3]*X[i];
                    E[i]+=a[2]*V[i]+a[3]*Y[i];
                }
            }
            if(j==1) break;
            double v=(j>T)?1.:acceptance[j-1];
            for(int i=0;i<stop;++i){
                double a=v*U[i],b=v*V[i];
                double x=(1.-l)*a+l*X[i],y=(1.-l)*b+l*Y[i];
                double real=a*(1.-x)+b*y,imag=b*(1.-x)-a*y;
                U[i]=r0*x+t0*real; V[i]=r0*y+t0*imag;
                X[i]=r1*x+t1*real; Y[i]=r1*y+t1*imag;
            }
        }
        for(int i=0;i<stop;++i){
            result[off+i]=A[i]; result[n+off+i]=C[i];
            result[2*n+off+i]=D[i]; result[3*n+off+i]=E[i];
        }
    }
}
