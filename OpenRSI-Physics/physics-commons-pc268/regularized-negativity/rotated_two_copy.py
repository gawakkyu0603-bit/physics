"""Independently test the two-copy slope in complex local spin frames."""
import json
import math

import numpy as np


sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]], complex)
sz = np.diag([1., -1.])
one = np.eye(2)
pauli = [sx, sy, sz]
bell = np.array([1, 0, 0, 1], complex) / math.sqrt(2)
singlet = np.array([0, 1, -1, 0], complex) / math.sqrt(2)


def transpose_b(matrix, copies):
    axes = list(range(4 * copies))
    for i in range(copies):
        k = 2*i+1
        axes[k], axes[k+2*copies] = axes[k+2*copies], axes[k]
    return matrix.reshape([2] * (4*copies)).transpose(axes).reshape(matrix.shape)


def polar_frame(rng):
    z = rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))
    u, _, vh = np.linalg.svd(z)
    return u @ vh


def check_family():
    rng = np.random.default_rng(268)
    largest_error = 0.
    maximum_residual = 0.
    checked = 0
    for candidate in range(500):
        f = rng.uniform(0.62, 0.85)
        p = np.outer(singlet, singlet)
        rho = f*p+(1-f)*(np.eye(4)-p)/3
        a = rng.standard_normal(3)
        a *= rng.uniform(0.07, 0.22) / np.linalg.norm(a)
        for x, ax in zip(pauli,a):
            rho += ax*(np.kron(x,one)-np.kron(one,x))/4
        e = rng.standard_normal((3,3))
        e = (e+e.T)/2
        e -= np.trace(e)*np.eye(3)/3
        for i in range(3):
            for j in range(3):
                rho += 0.008*e[i,j]*np.kron(pauli[i],pauli[j])/4
        if np.linalg.eigvalsh(rho)[0] < 0:
            continue
        spin = sum((x*ax for x,ax in zip(pauli,a)),np.zeros((2,2),complex)) / np.linalg.norm(a)
        u = spin.reshape(4)/math.sqrt(2)
        left, right = polar_frame(rng), polar_frame(rng)
        physical = np.kron(left, right)
        transposed = np.kron(left, right.conj())
        rho = physical @ rho @ physical.conj().T
        p = physical @ p @ physical.conj().T
        v,u = transposed @ bell, transposed @ u
        vv,uu = np.kron(v,v),np.kron(u,u)
        y_dir = -transpose_b(np.outer(uu,vv.conj())+np.outer(vv,uu.conj()),2)
        nu = f-.5
        maximum_residual = max(maximum_residual, np.linalg.norm(transpose_b(rho,1)@v+nu*v))
        r = f/(1-f)
        T = np.eye(4)+(r-1)*p
        y = np.kron(T,T)
        w,U = np.linalg.eigh(y)
        x,z = np.broadcast_arrays(w[:,None],w[None,:])
        quot = np.divide(np.log(x)-np.log(z),x-z,out=2/(x+z),where=np.abs(x-z)>1e-10)
        derivative = U @ (quot*(U.conj().T@y_dir@U)) @ U.conj().T
        slope = np.trace(np.kron(rho,rho)@derivative).real
        expected = np.dot(a,a)/4 * (1/r-2*np.log(r)/(r*r-1))
        largest_error=max(largest_error,abs(expected-slope))
        assert slope > 0 and abs(slope-expected)<1e-12
        checked+=1
    assert checked>100 and maximum_residual<1e-13
    return dict(seed=268,physical_inputs=checked,largest_absolute_slope_error=largest_error,
                largest_negative_eigenvector_residual=maximum_residual)


if __name__=="__main__":
    print(json.dumps(check_family(),indent=2))
