# usage: small.py TAUMAX KMAX.  k range below the asymptotic proof: exact first k for each (tau,i), 40-digit arithmetic with floor-safety assertion
from mpmath import mp,mpf,floor,sqrt
import sys
mp.dps=40; eps=mpf(10)**-25
def fl(v):
    r=floor(v+eps); assert abs(v-floor(v+mpf(1)/2))>eps*10 or abs(v-floor(v+mpf(1)/2))<eps/10; return int(r)
def fam(tau,i):
    g=2*tau*tau-tau+i;s=sqrt(mpf(tau*tau+1));ga,si=tau/s,1/s;return g,ga,si,(g+1)*ga+si-g
def Ce(g,tau,u):  # sum_{j<g} floor(u+j/tau), u>=0
    a=fl(u*tau)
    def S(n): q,r=divmod(n,tau); return tau*q*(q-1)//2+q*r      # sum_{j<n} floor(j/tau)
    return S(a+g)-S(a)
def N(k,tau,i):
    g,ga,si,f=fam(tau,i);h=(g+1)*si+ga;d=(f-si)/tau;best=0;R=fl((k+f-h)*ga)+1
    for r in (R,R-1):
        if r<1:continue
        Y=k+f-h-(r-1)/ga
        for a in range(1,tau+1):
            y0=mpf(a)/tau-d
            if 0<=y0<=Y: best=max(best,r*(g+1)+Ce(g,tau,y0+d)+Ce(g,tau,Y-y0+d))
    return k*(k-g)+best
def bd(k,c=1): k=mpf(k);return 3/(2*k)**(mpf(1)/3)-c*k**(-mpf(2)/3)
if __name__=='__main__':
    T=int(sys.argv[1]); L=[(5,7/mpf(2)+3*sqrt(mpf(2))/2-5,'s(26)')]
    for tau in range(2,T+1):
        for i in range(-1,4):
            g,ga,si,f=fam(tau,i)
            if f<=si: continue
            # first k found by direct scan from 0.55*(4 tau^3)
            k=max(g,int(0.5*4*tau**3*(1+(i-2.5)/tau))) if tau>4 else g
            while N(k,tau,i)<k*k+1:k+=1
            L.append((k,f,(tau,i,g)))
    L.sort(); best=mpf(2);bad=[];j=0;end=int(sys.argv[2])
    w=None
    for k in range(5,end+1):
        while j<len(L) and L[j][0]<=k:
            if L[j][1]<best: best,w=L[j][1],L[j][2]
            j+=1
        if best>=bd(k): bad.append((k,float(best),float(bd(k)),w))
    print('k 5..',end,'violations',len(bad),bad[:5]); print('first entries',[(a,round(float(b),4),c) for a,b,c in L[:14]])
