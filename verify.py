# %% Exact checks for the Comment on Daun and Spinti
# Habib Hamam | MIT | Python 3.9+ | No external datasets or dependencies.
# Fractions are used throughout the checks. Floating point is for display only.
from fractions import Fraction as F
from itertools import product
def pct(x):
    return f'{float(100*x):.4f}%'
def atoms(methane,ethane,oxygen,carbon_dioxide,water,carbon_monoxide):
    return (methane+2*ethane+carbon_dioxide+carbon_monoxide,
            4*methane+6*ethane+2*water,
            2*oxygen+2*carbon_dioxide+water+carbon_monoxide)
def balance(inlet,outlet):
    assert min(inlet+outlet)>=0 and atoms(*inlet)==atoms(*outlet)
    a,b,_,_,_,_=inlet
    m,e,_,d,_,co=outlet
    w=F(a,a+2*b)
    E=F(d,a+2*b)
    dm,de=1-F(m,a),1-F(e,b)
    L=F(co,a+2*b)
    assert E==w*dm+(1-w)*de-L
    print('C,H,O =',atoms(*inlet),'CE, methane, ethane, L =',*[pct(x) for x in (E,dm,de,L)])
    return E,dm,de,L
# %% Identical inputs in Table 1 and the illustrative methane estimate
feed=(80,10,195,0,0,0)
E,dm,de,L=balance(feed,(2,0,4,98,186,0))
Eb,dmb,deb,Lb=balance(feed,(0,1,F(7,2),98,187,0))
assert (Eb,dmb,deb,Lb)==(E,1,F(9,10),0)
estimate=80*(1-E)
assert estimate==F(8,5) and (2-estimate)/2==F(1,5)
print('Common estimate, actual A and B (mol/s):',float(estimate),2,0)
assert E==F(49,50) and dm==F(39,40) and E-dm==F(1,200)
# Multiply the second flow balance by ten to use whole molecules.
E2,dm2,de2,L2=balance((800,100,1950,0,0,0),(20,1,44,977,1857,1))
assert E2-dm2==F(1,500) and 0<dm2<E2<de2<1 and L2>0
# %% Sharp intervals under no net formation
# U is the total outlet carbon fraction in species present in the feed.
def limits(w,U):
    assert 0<w<=1 and 0<=U<=1
    return max(0,1-U/w),min(1,(1-U)/w)
for v in [100,90,80,50,20,10,5,2]:
    w=F(v,100)
    lo,hi=limits(w,1-E)
    print('Inlet carbon share',v,'percent. DRE range at L=0:',pct(lo),pct(hi))
assert limits(F(4,5),1-E)[0]==dm
assert 1-F(4,5)*(1-F(98,100))==F(984,1000)
assert limits(F(7,10),1-E)[0]==F(34,35)
assert 1-F(7,10)*(1-F(98,100))==F(986,1000)
# %% Independent enumeration on a three-component carbon grid
# Inlet shares a,b,c are positive. Each outlet species is capped at its inlet.
# All nonnegative splits of the remaining carbon between CO2 and L are tested.
# Extrema are found by enumeration before evaluating either interval formula.
N=20
states=groups=reversals=0
for a in range(1,N-1):
    for b in range(1,N-a):
        c=N-a-b
        extrema={}
        for i,j,k in product(range(a+1),range(b+1),range(c+1)):
            u=i+j+k
            # n/a is the net destruction fraction of the first species.
            n=a-i
            for loss in range(N-u+1):
                d=N-u-loss
                assert (a-i)+(b-j)+(c-k)-loss==d
                assert a-n<=N-d-loss
                states+=1
                reversals+=int(n*N<a*d)
                key=d,loss
                low,high=extrema.get(key,(a,0))
                extrema[key]=min(n,low),max(n,high)
        for (d,loss),(low,high) in extrema.items():
            U=1-F(d+loss,N)
            assert (F(low,a),F(high,a))==limits(F(a,N),U)
            groups+=1
print('Feed/outlet states:',states,'fixed feed, CE and L groups:',groups)
print('States with first DRE below CE:',reversals,'(grid counts, not probabilities)')
# %% Formation and boundary cases
# One ethane molecule can become two methane molecules with added hydrogen.
# CH4 + C2H6 + H2 -> 3 CH4. Carbon and hydrogen both close.
assert (1+2,4+6+2)==(3,3*4)
assert 1-F(3,1)==1-F(1,1)/F(1,3)==-2
for u in [F(0),F(1,2),F(1)]:
    assert limits(F(1),u)==(1-u,1-u)
# %% Printed Eq. 14 versus Shaw et al. Eq. 3
# Synthetic enhancements only. Both are proxies, not measured fluxes.
d,m,co,e=980,15,1,F(5,2)
shaw=d/(d+m+2*e)
printed=d/(d+co+2*e)
relative=1-(1-printed)/(1-shaw)
assert shaw==F(49,50) and printed==F(490,493)
print('Shaw, printed, relative reduction in complement:',*[pct(t) for t in (shaw,printed,relative)])
# %% User scenario (percent inputs)
def check(ce=98, share=80, target=98, other_carbon=0):
    E,w,d,L=[F(str(v))/100 for v in (ce,share,target,other_carbon)]
    if not(0<w<=1 and 0<d<=1 and 0<=E<=1 and 0<=L<=1-E):
        raise ValueError("Check input fractions. CE and other carbon cannot total more than 100%.")
    lo,hi=limits(w,1-E-L)
    print('Interval with specified other carbon:',pct(lo),pct(hi))
    print('Minimum CE for target when other carbon is unknown:',pct(1-w*(1-d)))
    return lo,hi
assert check()==(F(39,40),1)
assert check(98,20)==(F(9,10),1)
assert check(98,2)==(0,1)
print('All checks passed.')
# %% Change these percentages and rerun this cell
interval=check(ce=98,share=80,target=98,other_carbon=0)
