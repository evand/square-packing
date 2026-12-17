"""Interval proof that the explicit band family gives s(k^2+1)-k < 3/(2k)^(1/3) - k^(-2/3) for k >= kappa_0(14) ~ 9.2e3; run: prove.py 30 1 (see the note)."""
from mpmath import iv, mpf
import sys
iv.dps=30
class J:  # interval jet (value, derivative in x)
    def __init__(s,v,d=0): s.v=iv.mpf(v); s.d=iv.mpf(d)
    def __add__(a,b): b=b if isinstance(b,J) else J(b); return J(a.v+b.v,a.d+b.d)
    __radd__=__add__
    def __neg__(a): return J(-a.v,-a.d)
    def __sub__(a,b): return a+(-(b if isinstance(b,J) else J(b)))
    def __rsub__(a,b): return J(b)-a
    def __mul__(a,b): b=b if isinstance(b,J) else J(b); return J(a.v*b.v,a.d*b.v+a.v*b.d)
    __rmul__=__mul__
    def inv(a): return J(1/a.v,-a.d/(a.v*a.v))
    def __truediv__(a,b): b=b if isinstance(b,J) else J(b); return a*b.inv()
    def __rtruediv__(a,b): return J(b)*a.inv()
    def pw(a,e): v=iv.exp(e*iv.log(a.v)); return J(v,e*v/a.v*a.d)
def F(x,i):
    s=(1+x*x).pw(iv.mpf(1)/2); ga=1/s; p=1/(s*(s+1)); q=(s+2)/(s*(s+1)*(s+1))
    E=p-(i+1)*x*p+x*q; return s,ga,E,E+ga          # f = x F, f - sin = x E
def kappa(x,i):
    s,ga,E,f=F(x,i); G=2-x+i*x*x; G1=G+x*x; g2=ga*ga
    Y=s+(s+3)*x                                     # upper bound for y0+y1
    P=x*x+x*(3*G+x*x)-x*G1*G1*g2-G1*x*x*g2-G1*ga*x*f+x*x*x*E*Y-2*G*x*x*E+(2-x)*(1-x)+(1+2*i)*x*x
    return P/E+x*x*(s+1)+2*x*x*x
def Phi(x,i,c):
    if i<2: k=kappa(x,i+1)
    else:
        z=x/(1+x); k=kappa(z,0)*(1+x)*(1+x)*(1+x)
    t=iv.mpf(1)/3
    return (2*k).pw(-t)*3-(x*k.pw(-2*t))*c-F(x,i)[3]
if __name__=='__main__':
    T0=int(sys.argv[1]);c=iv.mpf(sys.argv[2]);M=4000
    for i in (0,1,2):
        lo=None
        for j in range(M):
            x=J(iv.mpf([mpf(j)/M/T0,mpf(j+1)/M/T0]),1); d=Phi(x,i,c).d.a
            lo=d if lo is None or d<lo else lo
        print('i',i,'Phi(0) in',Phi(J(0,1),i,c).v,' min Phi\' on [0,1/%d] >='%T0,float(lo))
    for tau in (14,T0): 
        for i in (0,1,2): x=J(iv.mpf(1)/tau,1);print(tau,i,'kappa/x^3 =',float((kappa(x,i).v/x.v**3).b),'f',float((F(x,i)[3].v*x.v).b))
    # middle range: Phi > 0 directly on [1/T0, 1/14]
    for i in (0,1,2):
        a,b=mpf(1)/T0,mpf(1)/14; n=6000; lo=min(Phi(J(iv.mpf([a+(b-a)*j/n,a+(b-a)*(j+1)/n]),0),i,c).v.a for j in range(n)) 
        print('i',i,'min Phi on [1/T0,1/14] >=',lo)
