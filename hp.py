"""High-precision driver: mpmath (80 dps) + taylor_mpfr subprocess."""
import subprocess, os
import mpmath as mp
mp.mp.dps = 80
HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "taylor_mpfr")

def fmt(x):
    return mp.nstr(mp.mpf(x), 75, strip_zeros=False)

def integrate(mu, T, y0, cols=(), prec=320, order=50, theta="0.05", nforced=0):
    """y0: list of 12 mpf/str; cols: list of variational columns (12 each).
    Returns dict steps,hmin,hmax,dmin,yT(list mpf),colsT(list of lists)."""
    inp = [f"{prec} {order} {theta}", fmt(mu), fmt(T)]
    inp += [fmt(v) for v in y0]
    inp.append(f"{len(cols)} {nforced}")
    for c in cols:
        inp += [fmt(v) for v in c]
    r = subprocess.run([BIN], input="\n".join(inp), capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"taylor_mpfr failed rc={r.returncode}: {r.stderr[:500]}")
    lines = r.stdout.strip().split("\n")
    steps, hmin, hmax, dmin = lines[0].split()
    vals = [mp.mpf(s) for s in lines[1:]]
    yT = vals[:12]
    colsT = [vals[12 + 12*i: 12 + 12*(i+1)] for i in range(len(cols))]
    return dict(steps=int(steps), hmin=float(hmin), hmax=float(hmax),
                dmin=float(dmin), yT=yT, colsT=colsT)

def rhs(y, mu):
    r = [(y[0], y[1]), (y[2], y[3]), (y[4], y[5])]
    m = [mp.mpf(1), mp.mpf(1), mu]
    a = [[mp.mpf(0)]*2 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            if i == j: continue
            dx = r[j][0]-r[i][0]; dy = r[j][1]-r[i][1]
            d2 = dx*dx+dy*dy
            w = m[j] / (d2*mp.sqrt(d2))
            a[i][0] += dx*w; a[i][1] += dy*w
    return [y[6], y[7], y[8], y[9], y[10], y[11],
            a[0][0], a[0][1], a[1][0], a[1][1], a[2][0], a[2][1]]

def energy(y, mu):
    m = [mp.mpf(1), mp.mpf(1), mu]
    ke = sum(m[i]*(y[6+2*i]**2 + y[7+2*i]**2) for i in range(3))/2
    pe = mp.mpf(0)
    for i, j in [(0,1),(0,2),(1,2)]:
        d = mp.sqrt((y[2*j]-y[2*i])**2 + (y[2*j+1]-y[2*i+1])**2)
        pe -= m[i]*m[j]/d
    return ke + pe

def angmom(y, mu):
    m = [mp.mpf(1), mp.mpf(1), mu]
    return sum(m[i]*(y[2*i]*y[7+2*i] - y[2*i+1]*y[6+2*i]) for i in range(3))

def constraint_jacobian(y, mu):
    """C (6x12): gradients of COM*M (2), P (2), E, L."""
    m = [mp.mpf(1), mp.mpf(1), mu]
    f = rhs(y, mu)
    C = mp.matrix(6, 12)
    for k in range(3):
        ix, iy, vx, vy = 2*k, 2*k+1, 6+2*k, 7+2*k
        C[0, ix] = m[k]; C[1, iy] = m[k]
        C[2, vx] = m[k]; C[3, vy] = m[k]
        C[4, ix] = -m[k]*f[vx]; C[4, iy] = -m[k]*f[vy]
        C[4, vx] = m[k]*y[vx];  C[4, vy] = m[k]*y[vy]
        C[5, ix] = m[k]*y[vy];  C[5, iy] = -m[k]*y[vx]
        C[5, vx] = -m[k]*y[iy]; C[5, vy] = m[k]*y[ix]
    return C

def rot_gen(y):
    out = [mp.mpf(0)]*12
    for k in range(3):
        out[2*k] = -y[2*k+1]; out[2*k+1] = y[2*k]
        out[6+2*k] = -y[7+2*k]; out[7+2*k] = y[6+2*k]
    return out

def nullspace_basis(C):
    """Basis (list of column vectors) for ker(C), C mp.matrix m x n, via RREF."""
    m, n = C.rows, C.cols
    A = mp.matrix(m, n)
    for i in range(m):
        for j in range(n):
            A[i, j] = C[i, j]
    pivots = []
    row = 0
    for col in range(n):
        # pivot
        piv = max(range(row, m), key=lambda i: abs(A[i, col])) if row < m else None
        if piv is None or abs(A[piv, col]) < mp.mpf(10)**(-60):
            continue
        if piv != row:
            for j in range(n):
                A[row, j], A[piv, j] = A[piv, j], A[row, j]
        pv = A[row, col]
        for j in range(n):
            A[row, j] /= pv
        for i in range(m):
            if i != row and A[i, col] != 0:
                f = A[i, col]
                for j in range(n):
                    A[i, j] -= f*A[row, j]
        pivots.append(col); row += 1
        if row == m: break
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for fc in free:
        v = [mp.mpf(0)]*n
        v[fc] = mp.mpf(1)
        for i, pc in enumerate(pivots):
            v[pc] = -A[i, fc]
        basis.append(v)
    return basis

def reduced_monodromy(y0, mu, prec=320, order=50, theta="0.05", T=None):
    """Integrate 4 quotient columns; return M_red (4x4 mp.matrix), info.
    Basis: ker(C) (6D) minus span{f, g_rot}: build 12x6 matrix
    [B4 | f | g] where B4 columns in ker(C) chosen so total is invertible
    on ker(C)+... ; solve [B4 f g] coords = Phi B4 columns.
    Construction: V6 = nullspace(C); express f,g in V6 coords (least squares
    exact), take complement basis in R^6 via nullspace of [f_c g_c]^T-ish:
    use nullspace of 2x6 matrix with rows = coords of f,g under dual basis
    obtained from inverse of Gram... Simpler: B4 = nullspace of stacked
    [C; f^T; g^T] (8x12) -> 4D, columns in ker(C) and orthogonal to f,g.
    Then [B4 f g] is 12x6 with independent columns; coords via lstsq
    (normal equations, mpmath). Residual reported."""
    # shift to COM frame (Phi unchanged by translation invariance;
    # rotation generator lies in ker(C) only when COM=0)
    m = [mp.mpf(1), mp.mpf(1), mu]
    Mtot = sum(m)
    com = [sum(m[i]*y0[2*i+c] for i in range(3))/Mtot for c in range(2)]
    y0 = list(y0)
    for i in range(3):
        y0[2*i] -= com[0]; y0[2*i+1] -= com[1]
    C = constraint_jacobian(y0, mu)
    f = rhs(y0, mu); g = rot_gen(y0)
    A = mp.matrix(8, 12)
    for i in range(6):
        for j in range(12):
            A[i, j] = C[i, j]
    for j in range(12):
        A[6, j] = f[j]; A[7, j] = g[j]
    B4 = nullspace_basis(A)
    assert len(B4) == 4, len(B4)
    # normalize columns
    B4n = []
    for v in B4:
        nrm = mp.sqrt(sum(x*x for x in v))
        B4n.append([x/nrm for x in v])
    res = integrate(mu, T, y0, cols=B4n, prec=prec, order=order, theta=theta)
    # Basis6 matrix 12x6
    fn = mp.sqrt(sum(x*x for x in f)); gn = mp.sqrt(sum(x*x for x in g))
    fh = [x/fn for x in f]; gh = [x/gn for x in g]
    Basis = mp.matrix(12, 6)
    for c in range(4):
        for i in range(12):
            Basis[i, c] = B4n[c][i]
    for i in range(12):
        Basis[i, 4] = fh[i]; Basis[i, 5] = gh[i]
    # coords = (Basis^T Basis)^{-1} Basis^T PhiB4
    BtB = Basis.T*Basis
    BtBinv = BtB**-1
    M = mp.matrix(4, 4); resid = mp.mpf(0)
    for c in range(4):
        pb = mp.matrix(12, 1)
        for i in range(12):
            pb[i] = res['colsT'][c][i]
        coords = BtBinv*(Basis.T*pb)
        for i in range(4):
            M[i, c] = coords[i]
        r = Basis*coords - pb
        resid = max(resid, mp.sqrt(sum(r[i]**2 for i in range(12))))
    return M, res, resid, B4n

def stability_indices(M):
    """For 4x4 symplectic M: char poly x^4 - t1 x^3 + t2 x^2 - t1 x + 1
    (if symplectic). s = lambda+1/lambda are roots of s^2 - t1 s + (t2-2)=0.
    Return t1,t2,s_plus,s_minus (mpf/mpc), det, symplectic check data."""
    t1 = sum(M[i, i] for i in range(4))
    # t2 = sum principal 2x2 minors
    t2 = mp.mpf(0)
    for i in range(4):
        for j in range(i+1, 4):
            t2 += M[i, i]*M[j, j] - M[i, j]*M[j, i]
    disc = t1*t1 - 4*(t2-2)
    sq = mp.sqrt(disc) if disc >= 0 else 1j*mp.sqrt(-disc)
    s_plus = (t1 + sq)/2; s_minus = (t1 - sq)/2
    det = mp.det(M)
    return dict(t1=t1, t2=t2, disc=disc, s_plus=s_plus, s_minus=s_minus, det=det)
