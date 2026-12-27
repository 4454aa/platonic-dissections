from field import G, bary
def dump():
    for p in G:
        print(*p,*[i for v in bary(p) for u in v for i in u])
if __name__=='__main__':dump()
