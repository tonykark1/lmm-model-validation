import torch as t,numpy as np,os,time,sys,json,datetime as dt,ctypes
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
t.set_num_threads(1)
device='cuda'
dates=[4,8,12,16]
def state(L,k):
    P=(1+L[:,dates[k]:]*.25).cumprod(1).reciprocal()
    A=P[:,3::4].sum(1)
    F=1-P[:,-1]
    return (F-K*A).relu()/P[:,-1]*scale,F/A
def basis(s,m):
    x=(s-K)/m
    return t.stack([t.ones_like(x),x,x*x,x**3],1)
def features(L,k,s):
    return t.cat([s[:,None],L[:,dates[k]:]],1)
def exercise(k,L,z,s):
    if k==3:
        return (z>0).expand(2,-1)
    m,c,u,v,net=pol[k]
    return t.stack([basis(s,m)@c<z,net(((features(L,k,s)-u)/v).float()).flatten()>0]) & (z>0)
def setup(beta):
    global K,scale,F0,B,U,sig,pol
    t.manual_seed(4567+round(beta*100))
    a=t.tensor(np.fromfile(f'model{beta}.bin'),device=device)
    K,scale,F0=a[0],a[1]*10000,a[2:22]
    rho=a[22:422].view(20,20)
    B=t.linalg.cholesky(rho).T.contiguous()
    U=-rho.tril(-1)
    sig=a[422:1782].view(68,20)
    data=a[1782:-1].view(4,24000,22)
    pol={}
    for k in reversed(range(4)):
        L=data[k,:,2:]
        z,s=state(L,k)
        assert (z-data[k,:,0]).abs().max()<1e-7 and (s-data[k,:,1]).abs().max()<1e-10
        if k==3:
            cash=z.repeat(2,1)
            continue
        i=z>0
        m=s[i].std()
        c=t.linalg.lstsq(basis(s[i],m),cash[0,i]).solution
        x=features(L,k,s)[i]
        u,v=x.mean(0),x.std(0)
        x=((x-u)/v).float()
        d=((z[i]-cash[1,i])/100).float()
        net=t.nn.Sequential(t.nn.Linear(x.size(1),128),t.nn.Tanh(),t.nn.Linear(128,128),t.nn.Tanh(),t.nn.Linear(128,1)).to(device)
        opt=t.optim.Adam(net.parameters(),lr=.003,fused=True)
        for _ in range(400):
            j=t.randint(len(x),(2048,),device=device)
            loss=-(net(x[j]).flatten().sigmoid()*d[j]).mean()
            opt.zero_grad(set_to_none=True)
            loss.backward()
            opt.step()
        assert t.isfinite(loss)
        pol[k]=m,c,u,v,net
        cash=t.where(exercise(k,L,z,s),z,cash)
    err=abs(float(cash[0].mean()-a[-1]))
    assert err<1e-6,err
    print('R match',beta,err,flush=True)
def move(L,start,stop):
    for h in range(start,stop):
        vol=sig[h]
        noise=(t.randn_like(L)@B)*vol*.25-vol.square()/32
        def drift(x):
            return ((x/(4+x)*vol)@U)*vol/16
        mu=drift(L)
        L=L*(noise+.5*(mu+drift(L*(noise+mu).exp()))).exp()
    return L
@t.no_grad()
def batch(seed,n=256,inner=1024):
    t.manual_seed(seed)
    L=F0.repeat(n,1)
    qs=[]
    zs=[]
    gos=[]
    prev=0
    for k,e in enumerate(dates):
        stop=4*(e+1)
        L=move(L,prev,stop)
        prev=stop
        z,s=state(L,k)
        zs.append(z)
        gos.append(exercise(k,L,z,s))
        if k==3:
            break
        X=L.repeat_interleave(inner,0)
        future=[]
        for j in range(k+1,4):
            X=move(X,stop+16*(j-k-1),stop+16*(j-k))
            r,y=state(X,j)
            future.append((exercise(j,X,r,y),r))
        cf=future[-1][1].expand(2,-1)
        for go,r in reversed(future[:-1]):
            cf=t.where(go,r,cf)
        cf=cf.reshape(2,n,inner)
        qs.append(t.stack([cf[:,:,:h].mean(2) for h in [64,256,inner]]))
    lower=zs[-1].expand(2,-1)
    for k in (2,1,0):
        lower=t.where(gos[k],zs[k],lower)
    # Backward recursion for maximum excess over the policy martingale
    gap=t.zeros_like(qs[0])
    for k in (2,1,0):
        diff=zs[k]-qs[k]
        gap=t.maximum(diff,gap)-t.where(gos[k],diff,0.)
    assert gap.min()>=-1e-8
    return dict(seed=seed,n=n,lower=lower.mean(1).tolist(),gap=gap.mean(2).tolist())
if __name__=='__main__':
    test='test' in sys.argv
    end=dt.datetime.fromisoformat(sys.argv[1]).timestamp() if not test else time.time()+300
    models={}
    for b in [1,.1,.02]:
        setup(b)
        models[b]=(K,scale,F0,B,U,sig,pol)
        if test:
            print(batch(222,32,512))
    if test:
        sys.exit()
    i=0
    while time.time()<end and not Path('STOP').exists():
        path=Path(f'block-{i:06}.json')
        if not path.exists():
            b=[1,.1,.02][i%3]
            K,scale,F0,B,U,sig,pol=models[b]
            power=ctypes.create_string_buffer(12)
            if ctypes.windll.kernel32.GetSystemPowerStatus(power) and power.raw[0]==1:
                ctypes.windll.kernel32.SetThreadExecutionState(1)
            row=batch(17000000+i)
            row.update(beta=b,block=i)
            tmp=path.with_suffix('.tmp')
            tmp.write_text(json.dumps(row,allow_nan=False))
            tmp.replace(path)
            Path('status.txt').write_text(f'{dt.datetime.now()} saved {i+1} blocks until {sys.argv[1]}')
        i+=1
    Path('status.txt').write_text(f'{dt.datetime.now()} stopped after {i} blocks')
