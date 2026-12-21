"""Independent log-void inversion for a two-law testing benchmark, with Decimal.

The high-intensity extension is exploratory. The initially planned maximum
scale 128 did not yet show the predicted limiting coefficient.
"""
from decimal import Decimal as D,localcontext,ROUND_CEILING
from pathlib import Path

from .common import table

OUT = Path("results/intervals")
ONE = D(1)


def baseline(m,q,l):
    # Decimal interval intensities, supplied independently in cents.
    rates = ({1:25,3:10,7:50,2:14,6:18,4:4} if m==3 else {3:85})
    z = [(-l*sum(rate*(1-(ONE-q)**((i&j).bit_count()))
              for j,rate in rates.items())/100).exp() for i in range(1<<m)]
    a = []
    for r in range(1<<m):
        zeros = ((1<<m)-1)^r
        a.append(sum((-1)**((i&r).bit_count())*p for i,p in enumerate(z)
                     if (i&zeros)==zeros))
    if min(a)<=0:
        raise ArithmeticError("word precision insufficient")
    return a


def result(case,q,l,prec=100):
    with localcontext() as ctx:
        ctx.prec = prec
        m = 2 if case=="paired" else 3
        a = baseline(m,q,l)
        # By exact lower-order matching, only full silence changes in
        # the void array. The same magnitude affects every word.
        ratio = ((-q**3*l/2).exp() if m==3 else (q**2*l*D(".85")).exp())
        delta = a[0]*(ratio-1)
        z = [D(0)]*4
        for i,p in enumerate(a):
            k = i.bit_count()
            # Difference of square roots, rationalized before squaring.
            r = p+(-1)**k*delta
            if m==2 and q==D(".5") and k==1:
                # At perfect paired detection, a single-channel report is impossible.
                if abs(r)>D(10)**(4-prec):
                    raise ArithmeticError("paired boundary mismatch")
                r = D(0)
            if r<0:
                raise ArithmeticError("rival precision insufficient")
            z[k] += (delta/(p.sqrt()+r.sqrt()))**2
        d2 = sum(z)
        x = d2/2
        neg_log = -(ONE-x).ln() if x>D("1e-55") else x
        n = D(10).ln()/neg_log
        # Beyond this cutoff list logarithms only. Decimal arithmetic
        # in this routine is a precision check, not interval arithmetic.
        cells = int(n.to_integral_value(rounding=ROUND_CEILING)) if n<D("1e40") else None
        x,y,z0 = D(".85"),D(".92"),D(".72")
        if case=="triple":
            a0 = x*y*z0+D(".60")*z0+D(".50")*y+D(".68")*x+D(".50")
            expected = ((a0+D(".50")).sqrt()-a0.sqrt())**2*q**3
        elif case=="paired":
            expected = ((x*x+2*x).sqrt()-(x*x+x).sqrt())**2*q**2
        else:
            expected = a[0]
        return dict(case=case,q=q,scale=l,asymptotic=f"{expected:.15E}",
                    ratio=f"{d2/expected:.15E}",d2=f"{d2:.15E}",cells=cells,
                    empty=f"{z[0]:.15E}",one=f"{z[1]:.15E}",two=f"{z[2]:.15E}",
                    three=f"{z[3]:.15E}" if m==3 else 0,
                    log10_cutoff=f"{n.log10():.13f}",extension=int(l>128))


def samples():
    for k in range(1,21):
        for name in ("triple","paired"):
            yield name,ONE/(2**k),ONE
    for k in range(-12,14):
        yield "activity",D(".25"),D(2)**k


def information():
    for args in samples():
        a,b = result(*args),result(*args,prec=150)
        if a!=b:
            raise ArithmeticError("precision check failed")
        yield a


def main():
    table(OUT/"information.csv",information())


if __name__=="__main__":
    main()
