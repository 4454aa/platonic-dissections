"""Optional SAT certificate generation. Requires python-sat via pysat.solvers."""
from zlib import compress
from check_star160 import cases, options, check, CERT
from find_star80 import cover


def solve(case):
    for solver,budget in [('minisat22',12000),('glucose4',40000),('cadical195',100000)]:
        for code,V,leaf in options(*case):
            solution = cover(V,leaf,solver,budget)
            if solution:
                check(V,leaf,solution)
                return bytes([code])+solution
        print(case[0],solver,'no solution under current budget',flush=True)
    raise RuntimeError(f'No solution for {case[0]}')


def main():
    proof = bytearray()
    for i,case in enumerate(cases()):
        proof.extend(solve(case))
        if i%50 == 0:
            print(i,case[0],flush=True)
    CERT.write_bytes(compress(proof,9))


if __name__ == '__main__':
    main()
