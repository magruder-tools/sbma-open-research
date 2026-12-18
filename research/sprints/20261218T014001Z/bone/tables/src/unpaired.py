"""B08l. Test the t-test note on Tables 3 and 4 and check pooled baseline summaries."""
import math,re,itertools
from xml.etree import ElementTree as ET
from scipy.stats import t
from aggregate import save,get,pool,fits,decode
def metrics(x,y,welch):
    n,a,b,h,_=x
    m,c,d,k,_=y
    def df(r):return (r+1)**2/(r*r/(n-1)+1/(m-1))
    def ratio(i,j):return (i/j)**2*m/n
    def se(i,j):
        if welch:return math.sqrt(i*i/n+j*j/m)
        return math.sqrt(((n-1)*i*i+(m-1)*j*j)/(n+m-2)*(1/n+1/m))
    if welch:
        l=ratio(b-h,d+k);r=ratio(b+h,d-k)
        dfs=[df(l),df(r),df(min(r,max(l,(n-1)/(m-1))))]
        degrees=df(ratio(b,d))
    else:dfs=[n+m-2];degrees=n+m-2
    return (float(2*t.sf(abs(a-c)/se(b,d),degrees)),
            float(2*t.sf((abs(a-c)+h+k)/se(b-h,d-k),max(dfs))),
            float(2*t.sf(max(abs(a-c)-h-k,0)/se(b+h,d+k),min(dfs))))
def reported(s):
    s=s.strip()
    if s.startswith('<'):return 0.,float(s[1:])
    h=.5*10**(-len(s.split('.')[1]))
    return float(s)-h,float(s)+h
def main():
    lab3=['calcium','phosphorus','vitamin_D','intact_PTH','whole_PTH','NTx','TRACP5b','BAP','P1NP','ucOC','homocysteine','pentosidine']
    lab4=['arm_BMD','leg_BMD','spine_BMD','pelvis_BMD','total_BMD','arm_fat','leg_fat','trunk_fat','total_fat','FMI','arm_lean','leg_lean','ALST','SMI']
    tables=ET.fromstring(get(0)).findall('.//table')
    out=[];tests=[]
    for k,labels in [(3,lab3),(4,lab4)]:
        t=tables[k-1]
        vals=[]
        for row in t.findall('.//tr'):
            cells=[re.sub(r'\s+','',''.join(v.itertext())) for v in row if v.tag=='td']
            if len(cells)==7 and '±' in cells[1]:vals.append(cells)
        assert len(vals)==len(labels),(len(vals),len(labels))
        for label,cells in zip(labels,vals):
            all_,control,yes,no=[decode(cells[idx],n) for idx,n in [(1,109),(2,21),(4,20),(5,89)]]
            g=pool(yes,no)
            out.append(dict(table=k,measure=label,**g,**fits(g,all_)))
            for comparison,x,y,p in [('case_control',all_,control,cells[3]),('history',yes,no,cells[6])]:
                low,high=reported(p)
                for typ in [True,False]:
                    mid,a,b=metrics(x,y,typ)
                    assert a<=mid<=b
                    tests.append(dict(table=k,measure=label,comparison=comparison,model='Welch' if typ else 'pooled',
                       displayed=p,central_p=mid,possible_lo=a,possible_hi=b,not_excluded=(a<high and b>=low)))
    save('group_pooling',out);save('unpaired',tests)
if __name__=='__main__':main()
