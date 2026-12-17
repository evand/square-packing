# random leftward tubes: wall -> upright squares and gaps -> one straight tilted row with gaps -> counted square. 2-D non-slit waste in the tube, by sampling.
import numpy as np, math, sys
lo,hi=float(sys.argv[1]),float(sys.argv[2]); ratio=9; bad=0
rng=np.random.default_rng(3); worst=9;cnt=0
for trial in range(30000):
    eps=10**rng.uniform(lo,hi); th=eps*10**rng.uniform(-1,.5); c,s=math.cos(th),math.sin(th)
    nT=int(rng.integers(1,max(2,min(400,int(.01/(1-c)))))); nU=int(rng.integers(0,60))
    style=rng.integers(0,4)
    def gap(x):                                   # adversarial: hide in vertical slits when possible
        fr=x%1
        if style==0: return eps-fr if fr<eps else 0.
        if style==1: return rng.random()*eps if rng.random()<.5 else 0.
        if style==2: return (eps-fr if fr<eps else 0.)+(rng.random()*.3 if rng.random()<.03 else 0.)
        return rng.random()*.15 if rng.random()<.1 else 0.
    S=((np.arange(64)+rng.random())/64)[:,None]; G=(np.arange(48)+.5)/48; y0=rng.random()*1.0
    x=0.;tail=[]
    for _ in range(nU):
        d=gap(x); tail.append((x,d)); x+=d+1
    d=gap(x); tail.append((x,d)); xl=x+d           # row's left side at its mid-height is near xl
    u=0.;rg=[]
    for _ in range(nT):
        d=gap(xl+u*c)/c if rng.random()<.5 else 0.; rg.append((u,d)); u+=d+1
    uc=u-.5; xc=xl+uc*c; yc=y0+uc*s                 # centre (row mid-line starts at (xl,y0))
    px=abs((xc-.5)-round(xc-.5)); 
    if px<=.10: continue
    cnt+=1; Y=np.zeros(64)
    for (a,d) in tail:
        if d<=0: continue
        X=a+d*G[None,:]; yy=y0+(S-.5)*c
        Y+=d*c*(((X%1)>=eps)&((yy%1)>=eps)).mean(1)
    for (a,d) in rg:
        if d<=0: continue
        U=a+d*G[None,:]; X=xl+U*c-(S-.5)*s; yy=y0+U*s+(S-.5)*c
        Y+=d*(((X%1)>=eps)&((yy%1)>=eps)).mean(1)
    v=np.sort(Y)[:32].sum()/64; worst=min(worst,v)
    Dm=sum(d for _,d in tail)+sum(d for _,d in rg)
    b=(.5-3*eps-2/64)*(.10-th-eps)-3*eps*sum(d for _,d in rg)   # finite-eps bound, 2/64 for sampling of heights
    bad+=v<b-1e-9
print('counted squares tested',cnt,'smallest non-slit waste in a tube',round(worst,4),'worst half of heights (claimed >= .03)')

print('eps 1e%g..1e%g'%(lo,hi),'tubes below the explicit finite-eps bound:',bad)
