"""Integer checks for the angular fundamental domains in README.md."""
from generate import f, F, P, V, axial

def index_prod(*h):
    t=0
    for k in h:
        t=P.index(tuple(P[t][i] for i in P[k]))
    return t

def inv(k):
    return next(j for j in range(24) if index_prod(k,j)==0)

def main():
    assert __debug__
    tr=f.transpose
    dot=f.dot
    def conj(s,m):
        return f.matmul(f.matmul(F[s],m),tr(F[s]))
    def opp(s,u):
        _,K,L=axial(u)
        assert conj(s,K)==f.times(K,-1) and conj(s,L)==L
    opp(6,(1,0,0))
    opp(7,(0,1,0))
    assert P[6]==(1,0,2,3) and P[7]==(1,0,3,2)
    assert index_prod(6,inv(7),6)==7 and index_prod(6,17,inv(7),6)==17
    assert index_prod(7,inv(9),7)==9 and index_prod(7,inv(18),7)==18
    assert index_prod(17,17)==7 and inv(9)==18
    m=P.index((0,2,1,3))
    opp(m,(-1,-1,1))
    assert index_prod(m,8,m)==12 and inv(8)==12
    assert F[m]==f.asint(((0,1,0),(1,0,0),(0,0,1)))
    a=f.asint(((1,-1,0),))[0]
    b=((0,1),(1,-1),(1,0))
    u=V[3]
    assert dot(a,u)==dot(b,u)==f.Z and dot(a,a)==(2,0) and dot(b,b)==(4,0)
    assert dot(a,b)==(-1,2)
    cross=tuple(f.sub(f.mul(b[i-2],a[i-1]),f.mul(b[i-1],a[i-2]))for i in range(3))
    assert dot(cross,u)==(-3,0)
    assert f.matsub(f.matmul(tr((b,)),(b,)),f.times(f.diag(3),2)) in f.M.values()
    assert 10*19**2>(4*13)**2  # cos(eta) > 13/19
    # sqrt(10)+3*sqrt(2) > 8*61/67 after squaring
    assert 36*20*67**4 > ((8*61)**2-28*67**2)**2
    assert 2*16**2 < 23**2  # sqrt(2)-1 < 7/16
    den=2**50
    r=2*1821744317201705-den
    assert r*r<5*den*den<(r+2)**2
    print("Reflections, axis, angular bounds and the rational enclosure of phi passed.")

if __name__=="__main__":
    main()
