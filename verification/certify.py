"""Generate a bottom-up certificate of lower bounds on red edge counts.
The sentinel INF means no valid matrix. All arithmetic is integral.
"""
from functools import cache

INF=10000
table={}

def balanced_squares(n,e):
    q,r=divmod(e,n)
    return q*q*n+r*(2*q+1)

@cache
def cap(m,n):
    if m>n:return cap(n,m)
    if m<=1:return m*n
    v=min(cap(m-1,n)*m//(m-1),cap(m,n-1)*n//(n-1))
    while (balanced_squares(m,v)-v>n*(n-1) or
           balanced_squares(n,v)-v>m*(m-1)):
        v-=1
    return v

def cost(points,e,m):
    # Lower convex envelope at average degree e/m, scaled by m.
    chain=[]
    for i,v in points:
        while len(chain)>1:
            (p,x),(q,y)=chain[-2:]
            if (y-x)*(i-q)<(v-y)*(q-p):break
            chain.pop()
        chain.append((i,v))
    if not chain or chain[0][0]*m>e or chain[-1][0]*m<e:return INF
    if len(chain)==1:return chain[0][1]*m
    for (i,x),(j,y) in zip(chain,chain[1:]):
        if i*m<=e<=j*m:return ((j*m-e)*x+(e-i*m)*y+j-i-1)//(j-i)
    raise ValueError

def options(m,n,a,b,e,low,other):
    pts=[]
    for d in range(low,min(n,e-fixed(m-1,n,a,b))+1):
        if d*(other-1)>m-1:break
        bottom=fixed(m-1,n-d,a-1,b)
        top=cap(m-1,n-d)
        if max(bottom,e-d-(m-1))<=min(top,e-max(other,1)*d):
            pts.append((d,bottom))
    return pts

def derive(m,n,a,b):
    u=fixed(m-1,n,a,b)
    v=fixed(m,n-1,a,b)
    start=max((u*m+m-2)//(m-1),(v*n+n-2)//(n-1))
    for e in range(start,cap(m,n)+1):
        row=max(0,e-cap(m-1,n))
        col=max(0,e-cap(m,n-1))
        while row*m<=e and col*n<=e:
            X=options(m,n,a,b,e,row,col)
            if not X:break
            if row<X[0][0]:
                row=X[0][0]
                continue
            Y=options(n,m,b,a,e,col,row)
            if not Y:break
            if col<Y[0][0]:
                col=Y[0][0]
                continue
            if cost(X,e,m)>m*e-balanced_squares(n,e):break
            if cost(Y,e,n)>n*e-balanced_squares(m,e):break
            return e
    return INF

@cache
def fixed(m,n,a,b):
    if m<a or n<b:return 0
    if a==1:return m*(n-b+1)
    if b==1:return n*(m-a+1)
    if (m,a)>(n,b):return fixed(n,m,b,a)
    value=derive(m,n,a,b)
    table[m,n,a,b]=value
    return value

if __name__=='__main__':
    for t,n in [(5,17),(6,22),(7,26),(8,32),(9,38),(10,44)]:
        print('target',t,n,'lower',fixed(n,n,t,t),'cap',cap(n,n))
    with open('proof.txt','w') as out:
        for state in sorted(table,key=lambda k:(sum(k[:2]),k)):
            print(*state,table[state],file=out)
