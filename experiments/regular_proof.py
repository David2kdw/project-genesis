"""Monotone interval iteration for the squares two-group invariant subspace."""
from .common import table
from .provision_proof import Box,SCALE,a,b,ceil,check,num,cover
from .regular_plan import OUT

N = SCALE


def endpoint(n,m,s,w,divide):
    # Densities and signed biases have integer units of 1/N.
    C = 36*a.lo*N+33*b.lo*m
    D = b.lo*m
    den = C*N*N+D*s*w
    z = divide(n*den,36*N**4)
    y = divide((s*C+w*D)*N*N,den)
    return z,y


def update(n,m,s,w):
    if min(n.lo,m.lo,s.lo,w.lo)<0 or max(n.hi,m.hi,s.hi,w.hi)>N:
        raise ArithmeticError("outside the monotone region")
    lo,l = endpoint(n.lo,m.lo,s.lo,w.lo,lambda x,y:x//y)
    hi,h = endpoint(n.hi,m.hi,s.hi,w.hi,ceil)
    return cover(Box(lo,hi)),n,Box(l,min(N,h)),s


def margins():
    if a.lo!=a.hi or b.lo!=b.hi:
        raise ArithmeticError("coefficient precision")
    for initial,final,limit in ((".03312376",-1,-1),(".03312378",1,-1),
                                (".03312380",1,-1),(".03312381",1,1)):
        n,m,s,w = num(".35"),num(".35"),num(initial),num(0)
        for t in range(1,5001):
            n,m,s,w = update(n,m,s,w)
            if t==1536:
                yield dict(step=t,**check(initial,"terminal_"+str(final),final*(n-num(".15"))))
            if t<1536:
                continue
            if limit<0:
                margin = num(".13")-max(n,m,key=lambda x:x.hi)
                if margin.lo>0:
                    yield dict(step=t,**check(initial,"collapse",margin))
                    break
            else:
                # For positive s and w exposure is nondecreasing thereafter.
                margin = min(n-num(".25"),m-num(".25"),num("11/12")+s*w/36-num(".93"),
                             key=lambda x:x.lo)
                if margin.lo>0:
                    yield dict(step=t,**check(initial,"persistence",margin))
                    break
        else:
            raise ArithmeticError("unresolved limiting case")


if __name__=="__main__":
    table(OUT/"certificate.csv",margins())
