import QuantLib as q
import csv
def read(name):
    with open('validation/g2/'+name+'.csv') as f:
        return list(csv.DictReader(f))
q.Settings.instance().evaluationDate = today = q.Date(1,1,2025)
dc = q.Thirty360(q.Thirty360.BondBasis)
cal = q.NullCalendar()
data = read('curve')
dates = [today + q.Period(round(12*float(r['time'])),q.Months) for r in data]
curve = q.YieldTermStructureHandle(q.DiscountCurve(dates,[float(r['df']) for r in data],dc))
targets = read('target')
p = targets[0]
model = q.G2(curve,.1,float(p['sigma']),.8,float(p['eta']),-.65)
index = q.IborIndex('fixture',q.Period(1,q.Years),0,q.EURCurrency(),cal,q.Unadjusted,False,dc,curve)
for j,r in enumerate(targets,1):
    sched = q.Schedule(dates[j:],cal,q.Unadjusted)
    swap = q.VanillaSwap(q.VanillaSwap.Payer,1,sched,float(p['strike']),dc,sched,index,0,dc)
    opt = q.Swaption(swap,q.EuropeanExercise(dates[j]))
    opt.setPricingEngine(q.G2SwaptionEngine(model,9,512))
    bp = opt.NPV()*10000
    delta = bp-float(r['bp'])
    print(j,bp,delta)
    assert abs(delta)<.001
sched = q.Schedule(dates[1:],cal,q.Unadjusted)
swap = q.VanillaSwap(q.VanillaSwap.Payer,1,sched,float(p['strike']),dc,sched,index,0,dc)
berm = q.Swaption(swap,q.BermudanExercise(dates[1:-1]))
for n in (50,100,150):
    berm.setPricingEngine(q.FdG2SwaptionEngine(model,n*2,n,n))
    print("G2 FD",n,berm.NPV()*10000)
mc=read("mc")[1]
assert abs(berm.NPV()*10000-float(mc["price_bp"]))<4*float(mc["se_bp"])
# One-parameter BK calibration to the first G2 European, fixing mean reversion.
first = q.Swaption(swap,q.EuropeanExercise(dates[1]))
def bk(vol,steps):
    engine=q.TreeSwaptionEngine(q.BlackKarasinski(curve,.1,vol),steps)
    first.setPricingEngine(engine)
    berm.setPricingEngine(engine)
    return first.NPV()*10000,berm.NPV()*10000
lo,hi=.01,.9
for _ in range(18):
    mid=(lo+hi)/2
    if bk(mid,80)[0]<float(p['bp']):
        lo=mid
    else:
        hi=mid
assert abs(bk(mid,80)[0]-float(p['bp']))<.01
for n in (80,160,240):
    print("BK steps, vol, European and Bermudan bp",n,mid,bk(mid,n))
