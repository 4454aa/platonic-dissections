"""D32. The warped chart at a coordinate apex and its two transitions."""
from edge import *

def offset(D):
    return (104+D/(A+2))/A
PL,PH = offset(Q(18)),offset(AH)
UL,UH = PL-A-2,PH
UCUT = breaks(UL,UH,range(12))
PCUT = split(Q(0),Q(1),[(q*j).frac() for j in range(1,12)])

def bounds(U):
    K = U.floor()-1
    L = 2*(K//2)-10
    R = 2*((U+10*A-20)/2).floor()
    return K,L,R

def gap(K,w):
    edge = 2*(K//2)
    if w < edge-10:
        return 8
    if w < edge-2:
        return 4
    if w < edge:
        return 2
    return 0

def gate(U,e):
    K,L,R = bounds(U)
    V = set()
    for i in range(-10,1):
        f = (U-A*i).floor()
        for t,w in product(range(8),range(L,R)):
            if i == 0:
                if w < K or w+t > f:
                    continue
            else:
                if t < gap(K,w):
                    assert w+t+prefix(i,t,e) <= f
                    continue
                if w+t+prefix(i,t,e) > f:
                    continue
            V.add((-11-i,t,w-L))
    def slot(p):
        return 0 if p[0] == -1 else None
    return Tile(V,slot)

def gate_cases():
    seen = set()
    for e,iv in product(range(2),breaks(UL,UH,range(-10,1))):
        t = gate(mid(iv),e)
        key = frozenset(t.V)
        if key in seen:
            continue
        seen.add(key)
        yield tag(len(seen)),t

@lru_cache(None)
def top(U):
    return tuple((U-A*(i//2)).floor()-(i+1)//2 for i in range(22))

@lru_cache(None)
def lo(y):
    return tuple(-(y-q*((i+1)//2)).floor() for i in range(22))

def chart(U,y,z,t0,t1):
    K,L,R = bounds(U)
    V = set()
    for i,(a,b,f) in enumerate(zip(lo(y),lo(z),top(U))):
        for t in range(max(a,t0),min(f-b+1,t1)):
            for w in range(b,f-t+1):
                if i or max(t,w)<K:
                    V.add((-1-i,t,w))
    def slot(p):
        i,t,w = p
        if i == -1 and min(t,w) < gap(K,max(t,w)):
            return 0
    return Tile(V,slot)

def apex_states():
    # eta < zeta. For equal intervals use the same midpoint as the
    # lower integer cutoffs agree. Endpoint inequalities are strict.
    for i,iv in enumerate(UCUT):
        for j,k in combinations_with_replacement(range(len(PCUT)),2):
            y,z = PCUT[j],PCUT[k]
            if iv[0]+y[0]+z[0] < PH and iv[1]+y[1]+z[1] > PL-A:
                yield (i,j,k)

def low(state,width=None):
    i,j,k = state
    U,y,z = mid(UCUT[i]),mid(PCUT[j]),mid(PCUT[k])
    if width is None:
        width = 10
    assert width in (10,12,14,16)
    return chart(U,y,z,0,width)

def low_cases():
    for state in apex_states():
        yield tag(*state),low(state)

def verify_low(w):
    for state in apex_states():
        key = tag(*state)
        w.verify(key,low(state,w.read(key)))

def end_states():
    return sorted({(i,k) for i,_,k in apex_states()})

def end(i,k,d):
    assert d in (0,2,4,6)
    U,z = mid(UCUT[i]),mid(PCUT[k])
    K,L,R = bounds(U)
    assert L-d >= 26
    return chart(U,z,z,L-d,50)

def pure_cases():
    # Include all possible two-layer strips starting at even t0 below L.
    # At these positions the y cutoff is inactive.  At i=0 only z<8
    # is available as portal. Translate t by an even number.
    seen = set()
    for i,k in end_states():
        U,z = mid(UCUT[i]),mid(PCUT[k])
        K,L,R = bounds(U)
        for t0 in range(10,L,2):
            h = U-t0
            sig = top(h),lo(z)
            if sig in seen:
                continue
            seen.add(sig)
            def slot(p):
                if p[0] == -1 and p[2]<8:
                    return 0
            yield tag(len(seen)),Tile(((-1-i,j,w) for i,(a,b) in enumerate(zip(lo(z),top(h)))
                                for j in range(2) for w in range(a,b+1-j)),slot)

def cases(kind):
    if kind == 'gate':
        yield from gate_cases()
    elif kind == 'low':
        yield from low_cases()
    elif kind == 'pure':
        yield from pure_cases()
    else:
        raise ValueError(kind)

def verify_end(w):
    for i,k in end_states():
        key = tag(i,k)
        w.verify(key,end(i,k,w.read(key)))

if __name__ == '__main__':
    print(len(UCUT),len(PCUT),len(list(apex_states())),len(end_states()))
    print('pure',len(list(pure_cases())))
