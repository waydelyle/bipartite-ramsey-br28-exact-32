"""Reduce the t=8 proof by dropping any unneeded lower bounds.
This uses only the generator's inequalities, independently of the C++ audit.
"""
import certify as lib
assert lib.fixed(26,15,4,8)==86
full=dict(lib.table)
def lookup(m,n,a,b):
    if m<a or n<b:return 0
    if a==1:return m*(n-b+1)
    if b==1:return n*(m-a+1)
    if (m,a)>(n,b):return lookup(n,m,b,a)
    return claims.get((m,n,a,b),0)
lib.fixed=lookup
target=(15,26,8,4)
claims={target:86}
# Add premises when read, then drop superfluous claims in batches.
def traced(m,n,a,b):
    k=(m,n,a,b) if (m,a)<=(n,b) else (n,m,b,a)
    if k in full:claims[k]=full[k]
    return lookup(m,n,a,b)
lib.fixed=traced
todo={target}
done=set()
while todo:
    k=todo.pop()
    assert lib.derive(*k)>=claims[k]
    done.add(k)
    todo=set(claims)-done
lib.fixed=lookup
def valid():
    return all(lib.derive(*s)>=claims[s] for s in reversed(sorted(claims,key=lambda k:(sum(k[:2]),k))))
def shrink(keys):
    if not keys:return
    removed={k:claims.pop(k) for k in keys}
    if valid():return
    claims.update(removed)
    if len(keys)>1:
        mid=len(keys)//2
        shrink(keys[:mid])
        shrink(keys[mid:])
shrink(sorted(set(claims)-{target},key=lambda k:(-sum(k[:2]),k)))
assert valid()
with open('core.txt','w') as out:
    for k in sorted(claims,key=lambda k:(sum(k[:2]),k)):
        print(*k,claims[k],file=out)
print('compact certificate',len(claims),'lines')
