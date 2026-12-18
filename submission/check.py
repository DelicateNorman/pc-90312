"""Numerical diagnostics and exact rational thresholds for PC-90312."""
import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys
import numpy as np

rng = np.random.default_rng(90312)
edges = list(combinations(range(3), 2))
norm, tr, eye = np.linalg.norm, np.trace, np.eye
def dag(x):
    return x.conj().T

def rand(m, n):
    return rng.standard_normal((m, n)) + 1j*rng.standard_normal((m, n))

def close(x, y, tol=2e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)

def psd(x):
    close(x, dag(x))
    assert np.linalg.eigvalsh(x).min() > -1e-10

def cost(r, p, s, d):
    # Flip the radical in (5) to a sign check and two rational squares.
    lhs = d*s-3*r*(r-s)-p*(1-s/r)
    return lhs > 0 and lhs**2 > p*p*3*s*(1-s/r)*(1-1/r)

for r,p,d in [(4,7,140),(4,6,135),(3,5,74),(3,4,70)]:
    a = 1-F(2,3*r)
    b = 1/(3*a)
    rhs = (3*r*(r-b)+2*p*(1-b/r))/b
    assert d-1 < rhs <= d
    assert not cost(r,p,b,d-1)
    for k in range(1,1001):
        assert cost(r,p,b+(r-b)*F(k,1000),d)
    print(f"r={r}, p={p}, b={b}: bound {rhs}, first integer {d}; 1000 strict exterior tests")

def block(i, r):
    return slice(i*r,(i+1)*r)

def project(y, r):
    z = y.copy()
    g = sum(y[block(i,r),block(i,r)] for i in range(3))/3
    for i in range(3):
        for j in range(3):
            a,b = block(i,r), block(j,r)
            z[a,b] = g if i==j else y[a,b]-eye(r)*tr(y[a,b])/r
    return z

def dual_tests(r):
    # Form pairwise-positive points with no requirement of global positivity.
    indefinite = 0
    for k in range(96):
        u = [rand(r,r) for i in range(3)]
        y = np.zeros((3*r,3*r),complex)
        for i,j in edges:
            a,b = block(i,r), block(j,r)
            v = np.linalg.qr(rand(r,r))[0]
            y[a,a],y[b,b] = u[i]@dag(u[i]),u[j]@dag(u[j])
            y[a,b] = u[i]@v@dag(u[j])
            y[b,a] = dag(y[a,b])
            A,B,C = y[a,a], y[b,b],y[a,b]
            psd(np.block([[A,C],[dag(C),B]]))
            assert (tr(A)*tr(B) - norm(C)**2-tr(A@B)+abs(tr(C))**2).real >= -1e-9
        indefinite += int(np.linalg.eigvalsh(y)[0]<-1e-8)
        z = project(y,r)
        close(project(z,r),z)
        assert norm(z)**2 <= (1-2/(3*r))*tr(y).real**2 + 1e-9
    assert indefinite
    print(f"r={r}: 96 dual points, {indefinite} indefinite; 288 pair inequalities")

    # Singular boundary, arbitrary pairwise-positive separator, strict exterior.
    h = np.diag([1.]+[-1/(r-1)]*(r-1))
    f = np.diag([1.]+[0.]*(r-1))
    adj = np.ones((3,3))-eye(3)
    for sgn in [-1,1]:
        z = eye(3*r)+np.kron(adj,h)*sgn/2
        sep = np.kron(eye(3)-sgn*adj,f)
        psd(z)
        close(tr(z@sep),0)
        close(norm(project(sep,r))**2,9*(1-2/(3*r)))
        b = r/(3*r-2)
        # Contact has common diagonal I-b*f; off blocks scale uniformly by 1-b.
        contact = eye(3*r)-b*project(sep,r)
        close(contact,np.kron(eye(3),eye(r)-b*f)+(1-b)*(z-eye(3*r)))
        psd(contact)
        close(tr(contact@sep),0)
        close(norm(contact-eye(3*r))**2,3*b)
        if sgn == 1:
            out = contact + np.kron(adj,h)/100
            psd(out)
            assert tr(out@sep)<-0.05
        else:
            assert np.linalg.matrix_rank(contact)==3*r-1
    print(f"r={r}: both contact points, singularity, sharp norm, positive exterior witness OK")

def feedback():
    # Real matrices for left quaternion multiplication in basis 1,i,j,k.
    def quat(a,b,c):
        return np.array([[a,-b,-c,0],[b,a,0,c],[c,0,a,-b],[0,-c,b,a]])
    h = np.sqrt(3)/2
    B = [quat(1,0,0),quat(-.5,h,0),quat(-.5,-h,0)]
    C = [quat(1,0,0),quat(.5,h,0),quat(.5,1/(4*h),np.sqrt(2/3))]
    gates = [np.block([[b,np.zeros((4,4))],[np.zeros((4,4)),c]]) for b,c in zip(B,C)]
    for u in gates:
        close(u.T@u,eye(8))
    close([[tr(u.T@v) for u in gates] for v in gates],8*eye(3))
    terms = [[],[],[]]
    def add(label, A, B):
        terms[label].append(dict(A=A.tolist(),B=B.tolist()))
    p = np.zeros((3,3))
    for a in range(4):
        x = eye(8)[:,[a,a+4]]
        w = np.hstack([u@x for u in gates])
        close(w.T@w,eye(6)+np.kron(np.ones((3,3))-eye(3),np.diag([-.5,.5])))
        assert np.linalg.matrix_rank(w)==5
        lift = np.linalg.pinv(w).T
        null = eye(8)-lift@w.T
        psd(null)
        close(null@w,0)
        add(0,x@x.T,null)
        total = null.copy()
        for i,j in edges:
            for sign in [-1,1]:
                g = np.zeros(6)
                g[block(i,2)] = np.array([1,sign])/2
                g[block(j,2)] = np.array([-1,sign])/2
                u = lift@g
                close(w.T@u,g)
                bob = np.outer(u,u)
                total += bob
                done = np.zeros((2,2))
                for label in [i,j]:
                    v = g[block(label,2)]*np.sqrt(2)
                    done += np.outer(v,v)
                    add(label,np.outer(x@v,x@v),bob)
                    for k in range(3):
                        p[label,k] += (u@gates[k]@x@v)**2/8
                close(done,eye(2))
        close(total,eye(8))
    close(p,eye(3))
    assert sum(map(len,terms)) == 52
    candidate = dict(U=np.array(gates).tolist(),branches=terms)
    if "--write" in sys.argv:
        Path("submission/candidate.json").write_text(json.dumps(candidate, separators=(',',':'))+'\n')
    else:
        actual = json.loads(Path("submission/candidate.json").read_text())
        close(actual["U"],candidate["U"])
        for a,b in zip(terms,actual['branches'],strict=True):
            for t,z in zip(a,b,strict=True):
                for key in ('A','B'):
                    close(t[key],z[key])
    print("d=8: four sectors, all ranks 5, 24 non-null replies plus 4 nulls; 52 leaves")
    print("POVM conditional probabilities (rows = declared labels):")
    print(np.round(p,12))

def variation(d, r, p):
    # Random points (not assumed minimizers): independent quartic interpolation.
    def unit():
        return np.linalg.qr(rand(d,d))[0]
    a,b = unit(),unit()
    u = [a@np.roll(eye(d),j,axis=0)@b for j in range(3)]
    def W(x):
        return np.hstack([v@x for v in u])
    x = rand(d,r)/np.sqrt(2*d)
    w = W(x)
    t = norm(x)**2
    obs = []
    for j in range(p):
        c = rand(d,d)/np.sqrt(d)
        c += dag(c).copy()
        obs.append(c-eye(d)*tr(c)/d)
    obs = np.array(obs)
    def tests(z):
        return np.einsum("kij,ji->k",obs,z@dag(z)).real
    M = -eye(d)+sum(dag(v)@w@dag(w)@v for v in u)/3
    M += 2*np.einsum("k,kij->ij",tests(x),obs)
    close(tr(M),3*t-d)
    def quart(z):
        return norm(dag(W(z))@W(z))**2/3+2*norm(tests(z))**2
    def fun(z):
        return r-2*norm(z)**2+quart(z)
    def q(y):
        h = w@dag(W(y))
        return norm(h+dag(h))**2/6
    def Q(y):
        return tr(dag(y)@M@y).real+q(y)
    def real(v):
        return np.r_[v.real.flatten(),v.imag.flatten()]
    def mat(v):
        return (v[:d*r]+1j*v[d*r:]).reshape(d,r)
    J = np.stack([real(c@x) for c in obs])
    V = np.linalg.svd(J,full_matrices=True)[2]
    close(sum(Q(mat(v)) for v in V),6*r*t-2*d*(r-t))
    close(sum(q(mat(v)) for v in V),2*d*t)
    f0 = fun(x)
    for v in V[p:]:
        y = mat(v)
        close(J@v,0)
        close((fun(x+y)+fun(x-y)-2*f0-2*quart(y))/4,Q(y))
    for v in V[:p]:
        N = mat(v)
        D = np.zeros((d,d),complex)
        U,S,_ = np.linalg.svd(N,full_matrices=False)
        for y,s in zip(U.T,S):
            z = np.column_stack([J@real(np.outer(y,h)) for h in np.vstack([eye(r),1j*eye(r)])])
            h = np.linalg.svd(z)[2][-1]
            e = np.outer(y,h[:r]+1j*h[r:])
            close(J@real(e),0)
            close(norm(e),1)
            D += s*s*e@dag(e)
        close(D,N@dag(N))
        close(tr(D@M),Q(N)-q(N))
    print(f"d={d}, r={r}, p={p}: both real traces, {len(V)-p} quartic interpolations, {p} replacements OK")

if __name__ == "__main__":
    for r in [3,4]:
        dual_tests(r)
        for d in [6,9,16]:
            variation(d,r,2*r-1)
    feedback()
