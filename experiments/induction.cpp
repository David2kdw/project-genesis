// Backward Gaussian transform for a quadratic form in delayed contrasts.
#include <complex>
#include <cmath>

extern "C" int induction_cf(int n,int T,int df,double x,double y,double factor,double ratio,
                            const double* theta,double* data) {
    using C=std::complex<double>;
    for(int i=0;i<n;++i) {
        C a{},b{},h{},z{};
        double q=theta[i]*factor;
        for(int t=T;t>0;--t) {
            C s=y*a;
            if(s.real()>.001) return 1;
            // log(1-s) for tiny s, on the continuous branch through 0.
            z-=C(.25*std::log1p(std::norm(s)-2.*s.real()),.5*std::atan2(-s.imag(),1.-s.real()));
            C d=1./(1.-s);
            C a1=(a+2.*b+y*b*b)*d+h;
            h=x*x*a*d;
            b=x*(a+b)*d+C(0.,q);
            a=a1;
            q*=ratio;
        }
        z=std::exp(static_cast<double>(df)*z);
        data[2*i]=z.real();
        data[2*i+1]=z.imag();
    }
    return 0;
}
