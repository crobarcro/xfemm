"""Research-only correction to one solved, linear, full machine field.

Use the original strip problem to precondition the different coupled problem.
The permanent magnet and winding loads cancel in the correction equations.
"""
import argparse
import csv
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, cg, splu

from conformal_annulus import annulus


def project(angles, target):
    """P1 interpolation, periodic in physical angle, returned as a sparse matrix."""
    m = angles.size
    extended = np.r_[angles,angles[0]+2*np.pi]
    points = (target-angles[0]) % (2*np.pi)+angles[0]
    left = np.minimum(np.searchsorted(extended,points,side="right")-1,m-1)
    f = (points-extended[left])/(extended[left+1]-extended[left])
    return coo_matrix((np.r_[1-f,f],(np.tile(np.arange(target.size),2),np.r_[left,(left+1)%m])),
                      shape=(target.size,m)).tocsr()


def operator(a,b,c,angles,n):
    """Return a symmetric trace stiffness action divided by depth and reluctivity."""
    d = abs(c)
    s = b*b-a*a+d*d
    beta = 2*c.conjugate()/(s+np.sqrt(((b-a)**2-d*d)*((b+a)**2-d*d)))
    ri = a/(1-(beta*c).real)
    h = np.log(b/ri)
    unit = np.exp(2j*np.pi*np.arange(n)/n)
    p = b*b*beta.conjugate()
    inner = project(angles[0],np.angle((ri*unit+p)/(1+beta*ri*unit)-c))
    outer = project(angles[1],np.angle((b*unit+p)/(1+beta*b*unit)))
    k = np.arange(1,n//2)
    # Eigenvalues on the (1,1) and (1,-1) combinations of the two traces.
    plus = .5*np.r_[0.,k*np.tanh(.5*k*h),0.]
    minus = .5*np.r_[2/h,k/np.tanh(.5*k*h),0.]

    def action(v):
        split = inner.shape[1]
        lo = np.fft.rfft(inner@v[:split])
        hi = np.fft.rfft(outer@v[split:])
        same, opposite = plus*(lo+hi), minus*(lo-hi)
        return (2*np.pi/n)*np.r_[inner.T@np.fft.irfft(same+opposite),
                                 outer.T@np.fft.irfft(same-opposite)]
    size = inner.shape[1]+outer.shape[1]
    v,w = np.random.default_rng(42).normal(size=(2,size))
    np.testing.assert_allclose(v@action(w),w@action(v),rtol=1.e-10,atol=1.e-11)
    assert v@action(v)>0 and np.max(np.abs(action(np.ones(size))))<1.e-10
    return action


def circular_limit():
    # On a common uniform grid harmonic samples interpolate exactly at
    # quadrature points. The two Fourier eigenvalues have closed forms.
    n = 512
    theta = 2*np.pi*np.arange(n)/n
    a,b = 28.25,29.25
    dt = 2*np.pi/n
    apply = operator(a,b,0j,[theta,theta],n)
    for k in (1,6,36):
        f = np.cos(k*theta)
        t = np.tanh(.5*k*np.log(b/a))
        for sign, value in ((1,t),(-1,1/t)):
            u = np.r_[f,sign*f]
            np.testing.assert_allclose(apply(u),dt*k*value*u,atol=1.e-12)
    u = np.r_[np.ones(n),np.zeros(n)]
    np.testing.assert_allclose(.5*(u@apply(u)),np.pi/np.log(b/a),rtol=1.e-12)
    # Nonmatching physical grids in the translated case, with no
    # mass-lumped substitution for the projection transpose.
    c = .76-.57j
    apply = operator(a,b,c,[theta,theta[::2]+.007],4096)
    u = np.r_[np.ones(n),np.zeros(n//2)]
    h = np.arccosh((a*a+b*b-abs(c)**2)/(2*a*b))
    np.testing.assert_allclose(.5*(u@apply(u)),np.pi/h,rtol=1.e-10)


def metric_control(tri, z, mu, shaft, a, b, depth):
    """Coenergy and work in the retained P1 bodies of this particular machine."""
    lo,hi = .056501,.058499
    width = hi-lo
    # Invert x = X + w*d, |X| = hi - w*width in the two retained collars.
    alpha = np.zeros(len(z))
    inside = abs(z-shaft) <= lo
    alpha[inside] = 1.
    mid = (~inside) & (abs(z) < hi)
    p = width*hi-(z[mid]*shaft.conjugate()).real
    q = hi*hi-abs(z[mid])**2
    alpha[mid] = q/(p+np.sqrt(p*p-(width**2-abs(shaft)**2)*q))
    ref = z-shaft*alpha
    inner = abs(ref) < (a+b)*.5
    assert np.all(inner[tri]==inner[tri[:,0], None])
    moving = np.ptp(alpha[tri],axis=1) > 1.e-12
    assert np.all(mu[moving]==1.)
    regions = tri[moving]
    x = ref[regions]
    weight = alpha[regions]
    turn = inner[regions]
    scale = depth/(4.e-7*np.pi)

    def energy(points, potentials, mur):
        ab = points[:,1]-points[:,0]
        ac = points[:,2]-points[:,0]
        det = np.imag(ab.conj()*ac)
        assert np.min(det)>0.
        v = ab*(potentials[:,2]-potentials[:,0])-ac*(potentials[:,1]-potentials[:,0])
        return .25*scale*np.sum(abs(v)**2/(mur*det))

    def check(field, strip_energy, force, torque_inner):
        def body(d=0j, angle=0.):
            return energy(x*np.where(turn,np.exp(1j*angle),1.)+weight*(shaft+d),field[regions],1.)
        # The load on each rigid body is independent of position in
        # material coordinates. Differentiate only the stiffness term.
        def work(d, angle, step):
            return (body(-d,-angle)-body(d,angle))/(2*step)
        h = 1.e-7
        t = 1.e-6
        fx = work(h,0,h)
        fy = work(1j*h,0,h)
        torque = work(0.,t,t)
        # The analytical inner and outer circles translate by different
        # fractions of a shaft translation. Only the inner trace spins.
        total = (b-a)/width*force+complex(fx,fy)
        volume = energy(z[tri],field[tri],mu)
        return dict(coenergy=volume+strip_energy,work_x=total.real,work_y=total.imag,
                    work_torque=torque+torque_inner)
    return check


def correction(path, grids):
    start = perf_counter()
    records = np.genfromtxt(path,delimiter=",",names=True)
    data = np.fromfile(str(path)+".p1",dtype=np.float64)
    nn,ne = map(int,data[:2])
    shaft,depth = complex(*data[2:4]),data[4]
    x,y,u = data[5:5+3*nn].reshape(nn,3).T
    z = x+1j*y
    elements = data[5+3*nn:].reshape(ne,5)
    tri = elements[:,:3].astype(int)
    mu = elements[:,3]
    strip = elements[:,4] == 1
    # There is only one prescribed boundary in this fixture, on the shaft.
    fixed = np.flatnonzero((np.abs(np.abs(z-shaft)-.01012385)<1.e-4) & (np.abs(u)<1.e-14))
    assert len(fixed)>5 and np.all(mu>0) and np.all(mu[strip]==1)
    points = z[tri]
    edges = np.roll(points,-1,axis=1)-points
    twice = np.imag(edges[:,0].conj()*edges[:,1])
    assert np.all(twice>0)
    normal = 1j*np.roll(edges,-1,axis=1)
    local = (normal[:,:,None]*normal[:,None,:].conj()).real/(2*mu*twice)[:,None,None]

    def assemble(mask):
        t = tri[mask]
        return coo_matrix((local[mask].ravel(),(t.repeat(3,axis=1).ravel(),np.tile(t,(1,3)).ravel())),
                          shape=(nn,nn)).tocsc()

    body,air = assemble(~strip),assemble(strip)
    contact = np.intersect1d(tri[strip],tri[~strip])
    interior = np.setdiff1d(tri[strip],contact)
    kept = np.setdiff1d(np.unique(tri[~strip]),fixed)
    free = np.setdiff1d(np.arange(nn),fixed)
    assert len(kept)+len(interior)==len(free)
    flux = air@u
    residual = np.max(np.abs(flux[interior]))
    assert residual < 1.e-9, "original strip equations unsatisfied"
    circles,angles,indices = [],[],[]
    for side in (0,1):
        rows = np.sort(records[records["side"]==side],order="angle")
        origin,r = complex(rows[0]["cx"],rows[0]["cy"]),rows[0]["radius"]
        ids = contact[abs(abs(z[contact]-origin)-r)<1.e-11]
        ids = ids[np.argsort(np.angle(z[ids]-origin))]
        np.testing.assert_allclose(u[ids],rows["A"],atol=1.e-13)
        angles.append(rows["angle"])
        indices.append(ids)
        circles.append((origin,r))
    trace = np.concatenate(indices)
    assert np.array_equal(np.sort(trace),contact)
    (ci,a),(co,b) = circles
    place = np.searchsorted(kept,trace)
    np.testing.assert_array_equal(kept[place],trace)
    check = metric_control(tri[~strip],z,mu[~strip],shaft,a,b,depth)
    old = (body+air)[free,:][:,free].tocsc()
    factor = splu(old,permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.)
    nfill = factor.L.nnz+factor.U.nnz
    sub = np.searchsorted(free,kept)
    volume = body[kept,:][:,kept].tocsr()

    def precondition(v):
        rhs = np.zeros(len(free))
        rhs[sub] = v
        return factor.solve(rhs)[sub]

    size = (len(kept),len(kept))
    pre = LinearOperator(size,matvec=precondition,dtype=float)
    setup = perf_counter()-start
    for n in grids:
        start = perf_counter()
        apply = operator(a,b,ci-co,angles,n)

        def multiply(v):
            y = volume@v
            y[place] += apply(v[place])
            return y

        system = LinearOperator(size,matvec=multiply,dtype=float)
        rhs = flux[kept].copy()
        rhs[place] -= apply(u[trace])
        steps = []
        delta,info = cg(system,rhs,M=pre,rtol=1.e-10,atol=0.,maxiter=200,
                        callback=lambda _: steps.append(1))
        residual = np.linalg.norm(system@delta-rhs)/np.linalg.norm(rhs)
        assert info==0 and residual<1.e-8, (info,residual)
        solution = u[trace]+delta[place]
        split = len(indices[0])
        energy,force,moment = annulus(a,b,ci-co,
            lambda q: project(angles[0],q)@solution[:split],
            lambda q: project(angles[1],q)@solution[split:],
            n,.5,depth,1./(4.e-7*np.pi))
        np.testing.assert_allclose(energy,.5*depth/(4.e-7*np.pi)*(solution@apply(solution)),rtol=1.e-10)
        corrected = u.copy()
        corrected[kept] += delta
        metrics = check(corrected,energy,force,moment)
        moment += ((ci-shaft).conjugate()*force).imag
        yield dict(case=path.stem,nodes=nn,kept=len(kept),fixed=len(fixed),removed=len(interior),
                   trace=len(trace),samples=n,preconditioner_nnz=nfill,iterations=len(steps),
                   relative_residual=residual,strip_energy=energy,fx=force.real,fy=force.imag,
                   torque_C=moment,**metrics,setup_s=setup,solve_and_load_s=perf_counter()-start)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("traces",nargs="+",type=Path)
    ap.add_argument("--out",type=Path,required=True)
    args = ap.parse_args()
    circular_limit()
    rows = [r for path in args.traces for r in correction(path,(16384,65536,262144))]
    with args.out.open("w",newline="") as stream:
        writer = csv.DictWriter(stream,rows[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
