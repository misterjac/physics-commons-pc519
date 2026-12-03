"""Small-strain electrostrictive clamping: material-scale signals and an independent 2D FE test."""
import numpy as np
from verify_material import ALPHA, BETA, D, EF, EPS0, GAMMA, GT, H, branch, floor


def material():
    cap = 200*EPS0
    limit = floor(H,D,EF,cap,GT)
    print("SPS film design 500 nm, linear load 5 nm/200, temperature 1 K below bare T0.")
    print("Mechanical coefficient comparison with common electrical and stress-free Landau inputs:")
    sets = [
        ("2022 equibiaxial approximation", 1e-12*np.array([[4.1,-1.2],[-1.2,4.1]]), [.12,.12]),
        ("2024 example Q13=0", 1e-11*np.array([[4.22,-.2],[-.2,2.7]]), [.036,0]),
        ("2024 example Q13=0.006", 1e-11*np.array([[4.22,-.2],[-.2,2.7]]), [.036,.006]),
    ]
    for name,compliance,q in sets:
        q=np.array(q)
        stress=np.linalg.solve(compliance,q)
        shift=2*sum(stress)
        beta=BETA+2*np.dot(q,stress)
        p,_,vf,v,_,gain=branch(H,D,EF,cap,ALPHA,beta,GAMMA)
        lo,hi=-ALPHA/shift,(limit-ALPHA)/shift
        assert p>0 and vf<0 and v>0
        print(f"{name}: clamped beta={beta:.5e}, shift per 100 ppm={shift*1e-4/ALPHA:.3f} K, "
              f"zero-misfit |V|<{v*1000:.3f} mV, |V_FE(endpoint)|={-vf*1000:.3f} mV, gain={gain:.5f}")
        print(f"  conservative strain interval at fixed T: {lo*1e6:.2f} < u_m/ppm < {hi*1e6:.2f}")

    # Independent use of every listed monoclinic stiffness in Table CI.
    stiffness = 1e10*np.array([
        [4.3, 2.3, 2.0, 0, -.7, 0],
        [2.3, 3.6, 1.2, 0, -.5, 0],
        [2.0, 1.2, 4.6, 0, .4, 0],
        [0, 0, 0, 1.6, 0, .1],
        [-.7, -.5, .4, 0, 2.1, 0],
        [0, 0, 0, .1, 0, 2.2],
    ])
    s_plane = np.linalg.inv(stiffness)[1:3, 1:3]
    for q13 in (0., .006):
        stress = np.linalg.solve(s_plane, [.036, q13])
        print(f"  full Table CI stiffness inversion, Q13={q13:g}: "
              f"{2*sum(stress)*1e-4/ALPHA:.5f} K per 100 ppm")


def finite_elements(nx=8,nz=4):
    # In-plane periodic Q1 mesh split into equal-area triangles, bottom clamped and upper edge free.
    count=2*nx*nz
    cols=2*nx*nz
    b=np.zeros((count,3,cols))
    elem=0
    for z in range(nz):
        for x in range(nx):
            for corners in [[(0,0),(1,0),(1,1)],[(0,0),(1,1),(0,1)]]:
                xy=np.array(corners,dtype=float)
                basis=np.linalg.inv(np.column_stack((np.ones(3),xy)))[1:,:]
                for i,(dx,dz) in enumerate(corners):
                    row=z+dz
                    if row==0:
                        continue
                    idx=2*((row-1)*nx+(x+dx)%nx)
                    gx,gz=basis[:,i]
                    b[elem,0,idx]=gx
                    b[elem,1,idx+1]=gz
                    b[elem,2,idx]=gz
                    b[elem,2,idx+1]=gx
                elem+=1
    elastic=np.array([[4.,1.2,.15],[1.2,2.6,.2],[.15,.2,1.3]])
    q=np.array([.48,.65,.13])
    strain=np.array([.06,0.,0.])
    stiff=np.einsum("eik,ij,ejl->kl",b,elastic,b)
    # Plane-stress modulus for fixed uniform mean axial-in-plane strain and relaxed z/shear.
    modulus=1/np.linalg.inv(elastic)[0,0]
    def minimum(p):
        source=p[:,None]**2*q-strain
        rhs=np.einsum("eik,ij,ej->k",b,elastic,source)
        du=np.linalg.solve(stiff,rhs)
        residual=source-np.einsum("eik,k->ei",b,du)
        return .5*np.einsum("ei,ij,ej->",residual,elastic,residual)/count
    def bound(p):
        return .5*modulus*(strain[0]-q[0]*np.mean(p**2))**2
    for val in (0.,.2,.6,1.):
        p=np.full(count,val)
        assert abs(minimum(p)-bound(p)) < 1e-13
    rng=np.random.default_rng(519)
    gaps=[]
    for _ in range(32):
        p=rng.normal(.45,.31,count)
        gap=minimum(p)-bound(p)
        assert gap > -1e-12
        gaps.append(gap)
    print(f"Independent {nx}x{nz} mesh, anisotropic elastic tensor, {count} triangles:")
    print(f"  uniform-field equality for four amplitudes; positive excess over moment bound "
          f"{min(gaps):.7f} to {max(gaps):.7f} in 32 nonuniform patterns.")


if __name__=="__main__":
    material()
    finite_elements()
