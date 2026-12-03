"""Small independent finite-auxiliary checks, requiring only Python 3."""
from cmath import exp
from fractions import Fraction
from math import acos, atan2, cos, pi, sin, sqrt
from random import Random


def matmul(a, b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def rotated_basis(n, rng):
    rows = [[float(i==j) for j in range(n)] for i in range(n)]
    for _ in range(5*n*n):
        i,j = rng.sample(range(n),2)
        angle = rng.uniform(-pi,pi)
        c,s = cos(angle),sin(angle)
        left,right = rows[i],rows[j]
        rows[i] = [c*x-s*y for x,y in zip(left,right)]
        rows[j] = [s*x+c*y for x,y in zip(left,right)]
    return rows


def unitary_segment(n, angle, rng):
    basis = rotated_basis(n,rng)
    phases = [exp(1j*rng.uniform(-angle,angle)) for _ in range(n)]
    return [[sum(basis[i][k]*phases[k]*basis[j][k] for k in range(n))
             for j in range(n)] for i in range(n)]


def symmetric_eigenvalues(a):
    """Jacobi rotations on a real symmetric matrix; eigenvalues sorted descending."""
    n = len(a)
    for _ in range(60*n*n):
        largest,p,q = max((abs(a[i][j]),i,j) for i in range(n) for j in range(i))
        if largest<2e-14:
            return sorted((a[i][i] for i in range(n)), reverse=True)
        theta = 0.5*atan2(2*a[p][q], a[q][q]-a[p][p])
        c,s = cos(theta),sin(theta)
        app,aqq,apq = a[p][p],a[q][q],a[p][q]
        for j in range(n):
            if j in (p,q):
                continue
            x,y = a[j][p],a[j][q]
            a[p][j] = a[j][p] = c*x-s*y
            a[q][j] = a[j][q] = s*x+c*y
        a[p][p] = c*c*app+s*s*aqq-2*c*s*apq
        a[q][q] = s*s*app+c*c*aqq+2*c*s*apq
        a[p][q] = a[q][p] = 0.
    raise ArithmeticError("Jacobi iteration did not converge")


def hermitian_eigenvalues(matrix):
    # The real representation has each eigenvalue twice.
    top = [[z.real for z in row]+[-z.imag for z in row] for row in matrix]
    bottom = [[z.imag for z in row]+[z.real for z in row] for row in matrix]
    eigen = symmetric_eigenvalues(top+bottom)
    assert max(abs(x-y) for x,y in zip(eigen[::2],eigen[1::2]))<1e-10
    return eigen[::2]


def compressed_effect(unitary, d, m, k):
    return [[sum(unitary[u][i*m].conjugate()*unitary[u][j*m] for u in range(k*m))
             for j in range(d)] for i in range(d)]


def direct_planes(d,m,k,c,s):
    u = [[complex(i==j) for j in range(d*m)] for i in range(d*m)]
    targets = [i*m+b for i in range(k) for b in range(1,m)]
    for j,dst in zip(range(k,d),targets):
        src = j*m
        u[src][src] = u[dst][dst] = c
        u[dst][src],u[src][dst] = s,-s
    return u


def check_effects():
    rng = Random(357)
    max_error = 0.
    for d,m in ((4,2),(4,3),(3,3)):
        for k in range(1,d):
            rho = [2*(d-i)/(d*(d+1)) for i in range(d)]
            angle = 0.64
            p = sin(angle)**2
            bound = sum(rho[:k])+p*sum(rho[k:k*m])
            sharp = compressed_effect(direct_planes(d,m,k,cos(angle),sin(angle)),d,m,k)
            attained = sum(w*sharp[i][i].real for i,w in enumerate(rho))
            max_error = max(max_error,abs(bound-attained))
            for _ in range(5):
                u = matmul(unitary_segment(d*m,.41*angle,rng),
                           unitary_segment(d*m,.59*angle,rng))
                effect = compressed_effect(u,d,m,k)
                ev = hermitian_eigenvalues(effect)
                assert ev[0]<=1+1e-11 and ev[-1]>=-1e-11 and ev[k]<=p+1e-11
                assert all(abs(x)<1e-11 for x in ev[k*m:])
                # Optimal free input rotation aligns the eigenvectors in order.
                assert sum(x*y for x,y in zip(rho,ev))<=bound+1e-11
    assert max_error<1e-14
    print(f"Ordered-effect and finite-memory bounds: 40 random two-segment drives pass; "
          f"max saturation error {max_error:.2e}")


def check_amplitude_damping():
    p = 0.64
    best = 0.
    for j in range(65):
        angle = j*pi/128
        for n in range(16):
            u,v = cos(angle),sin(angle)*exp(2j*pi*n/16)
            a,b,c = u,v*sqrt(p),u*sqrt(1-p)
            # K = [a b; 0 c]. Quadratic discriminant gives least singular value.
            tr = abs(a)**2+abs(b)**2+abs(c)**2
            det = abs(a*c)**2
            small = 2*det/(tr+sqrt(max(0.,tr*tr-4*det)))
            best = max(best,sqrt(small))
    assert abs(best-sqrt(1-p))<1e-13
    print(f"Qubit loss p={p:.2f}: best Kraus singular value {best:.9f}; gT={2*acos(best):.9f}")


def check_reset_basis():
    root = 1/sqrt(2)
    h = ((root,root),(root,-root))
    u = [[h[i//2][j%2]*h[i%2][j//2] for j in range(4)] for i in range(4)]
    overlaps = [u[j][j] for j in (0,2)]
    x = [root,0.,-root,0.]
    ux = [sum(a*b for a,b in zip(row,x)) for row in u]
    overlap = sum(a*b for a,b in zip(x,ux))
    assert all(abs(z-.5)<1e-15 for z in overlaps) and abs(overlap)<1e-15
    print(f"Basis-modified qubit swap: basis overlaps {overlaps[0]:.3f}, {overlaps[1]:.3f}; "
          f"superposition overlap {overlap:.3f}. Required gT >= {2*acos(overlap):.9f}.")


def check_refresh():
    p = Fraction(9,25)
    rho = [Fraction(i,45) for i in range(9,0,-1)]
    single = rho[0]+p*rho[1]
    unlimited = rho[0]+p*(1-rho[0])
    assert (single,unlimited)==(Fraction(33,125), Fraction(61,125))
    ranks = [len(rho)]
    while len(rho)>1:
        rho = [sum(rho[i:i+2]) for i in range(0,len(rho),2)]
        ranks.append(len(rho))
    assert rho==[1] and ranks==[9,5,3,2,1]
    print(f"p=9/25, initial rank 9: F(two levels)={single}, F(large memory)={unlimited}; "
          f"full-refresh ranks {ranks}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check_effects()
    check_amplitude_damping()
    check_reset_basis()
    check_refresh()
    print("PASS")
