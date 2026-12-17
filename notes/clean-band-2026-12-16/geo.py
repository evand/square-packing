import math,sys
from small import fam,Ce,fl
from mpmath import mpf
def build(k,tau,i):
    g,ga,si,f=fam(tau,i);h=(g+1)*si+ga;d=(f-si)/tau;R=fl((k+f-h)*ga)+1;best=None
    for r in (R,R-1):
        Y=k+f-h-(r-1)/ga
        for a in range(1,tau+1):
            y0=mpf(a)/tau-d
            if 0<=y0<=Y:
                c=r*(g+1)+Ce(g,tau,y0+d)+Ce(g,tau,Y-y0+d)
                if best is None or c>best[0]: best=(c,r,y0,Y-y0)
    c,r,y0,y1=best;ga,si,f=float(ga),float(si),float(f);S=k+f;sq=[]
    for a in range(k-g):
        for b in range(k): sq.append((a+.5,b+.5,0.))
    X=k-g;w=g+f
    for q in range(r):
        px,py=si,float(y0)+q/ga
        for j in range(g+1): sq.append((X+px+(j+.5)*ga-.5*si,py+(j+.5)*si+.5*ga,math.atan2(si,ga)))
    for y,flip in ((float(y0),0),(float(y1),1)):
        for j in range(g):
            for b in range(math.floor(y+(j+f-si)/tau+1e-9)):
                x,z=j+f+.5,b+.5
                if flip:x,z=w-x,S-z
                sq.append((X+x,z,0.))
    return S,sq
def cor(p):
    x,y,t=p;c,s=math.cos(t)/2,math.sin(t)/2;return [(x+a*c-b*s,y+a*s+b*c) for a,b in((-1,-1),(1,-1),(1,1),(-1,1))]
def pen(P,Q):
    m=-9
    for t in (P[2],P[2]+math.pi/2,Q[2],Q[2]+math.pi/2):
        u=(math.cos(t),math.sin(t));r=lambda a:(abs(math.cos(a-t))+abs(math.sin(a-t)))/2
        m=max(m,abs((P[0]-Q[0])*u[0]+(P[1]-Q[1])*u[1])-r(P[2])-r(Q[2]))
    return m
for k,tau,i in ((6,2,-1),(8,2,0),(16,2,1),(26,3,-1),(43,3,0),(63,3,1)):
    S,sq=build(k,tau,i);cell={};worst=9
    for n,p in enumerate(sq): cell.setdefault((int(p[0]),int(p[1])),[]).append(n)
    for n,p in enumerate(sq):
        for a in range(-2,3):
            for b in range(-2,3):
                for m in cell.get((int(p[0])+a,int(p[1])+b),()):
                    if m>n: worst=min(worst,pen(p,sq[m]))
    cs=[c for p in sq for c in cor(p)];o=min(min(min(x,y),S-max(x,y)) for x,y in cs)
    print(k,'n',len(sq),'k^2+1',k*k+1,'side %.6f'%S,'min separation %.1e'%worst,'min wall margin %.1e'%o)
