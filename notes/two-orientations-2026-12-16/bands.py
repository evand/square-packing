# clean band: M (tilted squares with both centre phases >.10 from 0), Y (waste outside slits), longest row L; test .05 M <= 4(L+1)Y and the per-square tube waste
import sys,math; sys.path.insert(0,__file__.rsplit('/',2)[0]+'/clean-band-2026-12-16')
import numpy as np
from small import fam,Ce,fl
from mpmath import mpf
rng=np.random.default_rng(1)
for k,tau,i in ((43,3,0),(131,4,0),(295,5,0),(1483,8,0),(5587,12,0)):
    g,ga,si,f=fam(tau,i);h=(g+1)*si+ga;d=(f-si)/tau;R=fl((k+f-h)*ga)+1;best=None
    for r in (R,R-1):
        Yt=k+f-h-(r-1)/ga
        for a in range(1,tau+1):
            y0=mpf(a)/tau-d
            if 0<=y0<=Yt:
                c=r*(g+1)+Ce(g,tau,y0+d)+Ce(g,tau,Yt-y0+d)
                if best is None or c>best[0]: best=(c,r,float(y0),float(Yt-y0))
    c,r,y0,y1=best;ga,si,f=float(ga),float(si),float(f);eps=f;S=k+f;w=g+f;X=k-g
    j=np.arange(r)[:,None];q=np.arange(g+1)[None,:]
    px=si+(q+.5)*ga-.5*si; py=y0+j/ga+(q+.5)*si+.5*ga
    dist=lambda t:np.abs(t-np.round(t))
    M=int(((dist(px+X-.5)>.1)&(dist(py-.5)>.1)).sum())
    n=4_000_000;x=rng.random(n)*w;y=rng.random(n)*S
    u=(x-si)*ga+(y-y0)*si; v=-(x-si)*si+(y-y0)*ga      # row frame, first row corner at origin; rows slide so that each starts at the left wall
    row=np.floor(v); ustart=row*(si/ga)                  # row j starts at u=j tan
    inT=(row>=0)&(row<r)&(u-ustart>=0)&(u-ustart<=g+1)
    col=np.floor(x-f); H0=np.floor(y0+(col+f-si)/tau+1e-9); inC=(col>=0)&(y<H0)
    x2,y2=w-x,S-y; col2=np.floor(x2-f); H1=np.floor(y1+(col2+f-si)/tau+1e-9); inC|=(col2>=0)&(y2<H1)
    U=~(inT|inC); sl=((x+X)%1<eps)|(y%1<eps)
    area=w*S; E=U.mean()*area; Y=(U&~sl).mean()*area
    exact=w*S-(c); print(f'k {k} g {g} theta {math.atan(1/tau):.3f} eps {f:.3f} L {g+1} M {M} E(strip) {E:.1f} (exact {exact:.1f}) Y {Y:.1f}  M/(L Y) {M/((g+1)*Y):.3f}  (bound 133)')
