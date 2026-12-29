"""Enumerate putative quotient biplanes and test all block signs."""
from itertools import combinations
pairs=list(combinations(range(6),2))
old=[sum(1<<i for i,e in enumerate(pairs) if x in e) | 1<<15 for x in range(6)]
new=[]
for edges in combinations(range(15),6):
    mask=sum(1<<i for i in edges)
    if all((mask&u).bit_count()==2 for u in old):
        new.append(mask)
def signable(blocks):
    # Use variable 16*c+r per incident flag. Constant bit at position zero.
    basis={}
    for c,d in combinations(range(16),2):
        common=blocks[c]&blocks[d]
        assert common.bit_count()==2
        v=1 | common<<(1+16*c) | common<<(1+16*d)
        while v>1:
            i=v.bit_length()
            if i not in basis:
                basis[i]=v
                break
            v^=basis[i]
        if v==1:return False
    return True
def visit(part,rest):
    if len(part)==16:
        if signable(part):raise ValueError("signing survives")
        return 1
    total=0
    for i,x in enumerate(rest):
        if len(rest)-i<16-len(part):break
        total+=visit(part+[x],[y for y in rest[i+1:] if (x&y).bit_count()==2])
    return total
print('candidate columns',len(new),'completions',visit(old,new),'signable',0)
