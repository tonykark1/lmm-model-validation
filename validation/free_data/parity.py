"""One conditional ATM normal vol from the Dec 17 DTCC archive."""
from datetime import date
from math import sqrt,pi
from statistics import median
import sys
import QuantLib as q
import zipfile,csv,io,collections
z=zipfile.ZipFile(sys.argv[1])
rows=list(csv.DictReader(io.TextIOWrapper(z.open(z.namelist()[0]),encoding='utf-8-sig')))
ois=[r for r in rows if r['UPI FISN']=='NA/Swap OIS EUR' and r['Action type']=='NEWT' and r['Package indicator']=='FALSE' and r['Effective Date']=='2026-12-21']

excluded={r['Original Dissemination Identifier'] for r in rows}
def get(i):
    r,=[r for r in rows if r['Dissemination Identifier']==i and i not in excluded]
    return r
call,put=map(get,['6963803165000000101','6963803150000000101'])
for key in ('Execution Timestamp','Strike Price','Option Premium Amount','Notional amount-Leg 1',
            'Expiration Date','Maturity date of the underlier','Fixed rate day count convention-leg 1',
            'Fixed rate payment frequency period-Leg 1','Floating rate reset frequency period multiplier-leg 2'):
    other=key[:-1]+str(3-int(key[-1])) if "rate" in key else key
    assert call[key] and call[key]==put[other],key
def number(k): return float(call[k].replace(',',''))
price=number('Option Premium Amount')/number('Notional amount-Leg 1')
today=q.Date(17,12,2026)
q.Settings.instance().evaluationDate=today
rates=collections.defaultdict(list)
for r in ois:
    if (r['UPI Underlier Name']=='EUR-EuroSTR-COMPOUND' and r['Event type']=='TRAD'
        and r['Dissemination Identifier'] not in excluded and r['Fixed rate-Leg 1']
        and r['Execution Timestamp'][:10]=='2026-12-17' and r['Fixed rate day count convention-leg 1']=='A004'
        and r['Non-standardized term indicator']=='FALSE'):
        end=date.fromisoformat(r['Expiration Date'])
        n=end.year-2026
        if 1<=n<=30 and abs((end-date(end.year,12,21)).days)<=5:
            rates[n].append(float(r['Fixed rate-Leg 1']))
print('tenor, count, median',[(n,len(v),median(v)) for n,v in sorted(rates.items())])
assert max(rates)>=11
T=(date.fromisoformat(call['Expiration Date'])-date(2026,12,17)).days/365
for shift in (-.0025,0,.0025):
    helpers=[q.OISRateHelper(2,q.Period(n,q.Years),q.QuoteHandle(q.SimpleQuote(median(v)+shift)),q.Estr())
             for n,v in sorted(rates.items())]
    curve=q.PiecewiseLogLinearDiscount(today,helpers,q.Actual365Fixed())
    A=sum(curve.discount(q.TARGET().adjust(q.Date(18,1,y),q.ModifiedFollowing)) for y in range(2028,2038))
    assert max(abs(h.quoteError()) for h in helpers)<1e-8
    vol=price*sqrt(2*pi/T)/A
    recovered=A*q.bachelierBlackFormula(q.Option.Call,number('Strike Price'),number('Strike Price'),vol*sqrt(T))
    assert abs(price-recovered)<1e-10
    print('shift bp, annuity, normal vol bp',shift*1e4,A,vol*1e4)
