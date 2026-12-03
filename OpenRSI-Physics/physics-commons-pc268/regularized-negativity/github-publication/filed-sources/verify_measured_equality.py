"""Numerical checks of the one-copy optimizer, using matrix-log resolvent quadrature."""
import json
from pathlib import Path
import numpy as np

rng = np.random.default_rng(268041203)
identity = np.eye(4)
v = np.array([1,0,0,1])/np.sqrt(2)
singlet = np.array([0,1,-1,0])/np.sqrt(2)
triplet = np.array([0,1,1,0])/np.sqrt(2)
P = np.outer(singlet,singlet)
Q = identity - P
pauli = [np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
points,weights=np.polynomial.legendre.leggauss(64)
points=(points+1)/2
weights=weights/2


def pt(a):
    return a.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)


def logm(a):
    eig,basis=np.linalg.eigh(a)
    return (basis*np.log(eig))@basis.conj().T


def measure(rho, stats):
    eigenvalue=np.vdot(v,pt(rho)@v).real
    assert np.linalg.norm(pt(rho)@v-eigenvalue*v)<1e-11 and eigenvalue<0
    F=.5-eigenvalue
    r=F/(1-F)
    Z=(1+r)/2
    X=(Q+r*P)/Z
    tau=np.zeros((4,4),dtype=complex)
    for s,w in zip(points,weights):
        kernel=np.linalg.inv((1-s)*X+s*identity)
        tau+=w*kernel@rho@kernel
    expected=Z*(Q@rho@Q+(F/r)*P+np.log(r)/(r-1)*(P@rho@Q+Q@rho@P))
    error=np.linalg.norm(tau-expected)
    target=F*np.log2(2*F)+(1-F)*np.log2(2*(1-F))
    score=np.trace(rho@logm(X)).real/np.log(2)
    assert np.abs(np.trace(tau)-1)<1e-12 and np.linalg.eigvalsh(tau).min()>-1e-12
    assert np.linalg.eigvalsh(pt(tau)).min()>-1e-12 and np.linalg.norm(pt(tau)@v)<1e-12
    assert error<1e-12 and abs(score-target)<1e-12
    stats['max_quadrature_difference']=max(stats['max_quadrature_difference'],float(error))
    stats['max_optimum_value_difference']=max(stats['max_optimum_value_difference'],abs(float(score-target)))
    for k in range(4):
        z=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
        y=X+(z+z.conj().T)*.005
        assert np.linalg.eigvalsh(y).min()>0
        perturbed=(np.trace(rho@logm(y)).real+1-np.trace(tau@y).real)/np.log(2)
        assert perturbed<=target+1e-12
    return tau


def main():
    example=np.diag([1/8,13/32,11/32,1/8])
    example[1,2]=example[2,1]=-1/4
    stats={'random_complex_full_rank_states':0,'random_measurement_test_directions':0,
           'max_quadrature_difference':0.,'max_optimum_value_difference':0.}
    tau=measure(example,stats)
    U=np.column_stack([singlet,triplet,identity[:,0],identity[:,3]])
    special=np.diag([1/2,1/6,1/6,1/6]);special[0,1]=special[1,0]=np.log(5/3)/16
    assert np.linalg.norm(U.T@tau@U-special)<1e-12
    for _ in range(96):
        w=rng.uniform(.36,.76)
        bloch=rng.normal(size=3)*.018
        c=rng.normal(size=(3,3))*.02
        c=(c+c.T)/2
        c-=np.eye(3)*(w+np.trace(c)/3)
        rho=identity.astype(complex)
        for i in range(3):
            rho+=bloch[i]*(np.kron(pauli[i],np.eye(2))-np.kron(np.eye(2),pauli[i]))
            for j in range(3):
                rho+=c[i,j]*np.kron(pauli[i],pauli[j])
        rho/=4
        assert np.linalg.eigvalsh(rho).min()>0 and np.linalg.norm(rho.imag)>1e-10
        measure(rho,stats)
        stats['random_complex_full_rank_states']+=1
    stats['random_measurement_test_directions']=4*97
    stats['explicit_full_rank_example']=True
    path=Path(__file__).with_name('measured-equality-check.json')
    path.write_bytes((json.dumps(stats,indent=2)+'\n').encode())
    print(json.dumps(stats,indent=2))


if __name__=='__main__':main()
