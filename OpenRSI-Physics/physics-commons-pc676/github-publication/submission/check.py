"""Independent checks of the finite-union solver with explicit physical formulas."""
from decimal import Decimal as D, localcontext
from itertools import product
from pathlib import Path
import subprocess
import sys

from solver import solve


def close(got, expected, relative=D('2e-23')):
    if abs(got - expected) > relative * abs(expected):
        raise AssertionError(f'Expected {expected}, obtained {got}')


def four_point_work(r, s, T):
    # Exact minimization of Eq. (32) of Large and Sivak for these three positive jumps.
    a, b, c = r, s-r, 1-s
    switch = max(D(0), min(T, (T+(a/c).ln())/2))
    w = (a*a+b*b+c*c)/2 + a*b*(-switch).exp() + b*c*(switch-T).exp() + a*c*(-T).exp()
    return switch, w


def position_work_for_steps(actions, duration):
    # Direct fixed-particle work at each change; independent of the calibration.
    decay = (-duration/len(actions)).exp()
    x, old_center, work = D(0), D(0), D(0)
    for q in actions:
        work += ((q-x)**2-(old_center-x)**2)/2
        x = q+(x-q)*decay
        old_center = q
    return work+((1-x)**2-(old_center-x)**2)/2


def multi_gap(gaps, r):
    time = (1-sum(gaps))/r-2
    work = (1-sum(gaps))*r
    for g in gaps:
        hyp = (g*g+4*r*r).sqrt()
        time += 2*((hyp+g)/(2*r)).ln()
        work += g*hyp/2
    return time, work


def run():
    # The small work increments for T=1000 are of order 10^-435.
    with localcontext() as ctx:
        ctx.prec=520
        K = [(0,0),('.14','.14'),('.68','.68'),(1,1)]
        for tau in ('.15','1.35','5'):
            T=D(tau)
            t,w=four_point_work(D('.14'),D('.68'),T)
            result=solve(K,T)
            close(result['work_over_k'], w)
            if 0<t<T:
                close(result['phases'][0]['end'], t)
            print(f'four positions T={T} switch={t:.12g} W/k={w:.15g}')
        T=D('1.35')
        grid_min=min(position_work_for_steps(a,T) for a in product(map(D,('0','.14','.68','1')),repeat=4))
        assert grid_min >= solve(K,T)['work_over_k']-D('1e-24')
        print(f'grid check T={T} all 4^4 paths: min W/k={grid_min:.15g}')

        for tau in ('1e-80','7','1000'):
            T=D(tau)
            tri=solve([(0,0),('.5','.5'),(1,1)],T)
            close(tri['excess_above_floor_over_k'],(-T).exp()/4, D('3e-22'))
            close(tri['saving_from_sudden_over_k'],(1-(-T).exp())/4, D('3e-22'))
            interval=solve([(0,1)],T)
            close(interval['work_over_k'],1/(T+2))
            close(interval['saving_from_sudden_over_k'],T/(2*(T+2)))
            print(f'T={T} three-point excess={tri["excess_above_floor_over_k"]:.12g} '
                  f'three-point saving={tri["saving_from_sudden_over_k"]:.12g}')

        centered=[(0,'.25'),('.75',1)]
        T,w=multi_gap([D('.5')],D('.1'))
        res=solve(centered,T)
        close(res['p'],D('.01'))
        close(res['work_over_k'],w)
        assert [p['kind'] for p in res['phases']] == ['linear','hold','hold','linear']
        print(f'one interior gap, r=.1: T={T:.16g}, W/k={w:.16g}, floor=.125')

        # Equal gap lengths at different locations and in reverse order. Both end bands exceed r.
        family_a=[(0,'.20'),('.30','.56'),('.76',1)]
        family_b=[(0,'.12'),('.32','.60'),('.70',1)]
        T,w=multi_gap([D('.10'),D('.20')],D('.05'))
        for label,geometry in [('A', family_a),('B',family_b)]:
            res=solve(geometry,T)
            close(res['p'],D('.0025'))
            close(res['work_over_k'],w)
            close(res['slow_floor_over_k'],D('.025'))
            print(f'two gaps {label}, r=.05: T={T:.16g}, W/k={res["work_over_k"]:.16g}')
        # Normalization under translation and changes of physical length scale.
        scaled=[(2+3*D(l),2+3*D(u)) for l,u in family_a]
        close(solve(scaled,T)['work_over_k'],9*w)
        assert solve([(0,0),(1,1)],'1e-80')['work_over_k']==D('.5')
        merged=solve([(1,1),('.55',1),(0,'.6'),('.5','.5')],7)
        close(merged['work_over_k'],D(1)/9)
        print('Translation, rescaling, two-point degeneration and interval merging passed.')

        for components, duration in [([(1,15),(16,44)],16), ([(1,15),(16,44)],100),
                                     ([(-31,-23),(-12,17),(19,19)],11)]:
            solved=solve(components,duration)
            for phase in solved['phases']:
                if phase['kind']=='linear':
                    assert any(l<=phase['center_from']<=phase['center_to']<=r for l,r in components)
                else:
                    assert any(l<=phase['center']<=r for l,r in components)
        ramps=[p for p in solve([(1,15),(16,44)],16)['phases'] if p['kind']=='linear']
        assert len(ramps)==2 and ramps[0]['center_to']==15 and ramps[1]['center_from']==16
        print('Exact feasible ramp endpoints passed on three translated disjoint geometries.')
        for bad in ('["01"]', '{"01":null}', '[[0,true],[1,1]]'):
            run=subprocess.run([sys.executable,'-B',str(Path(__file__).with_name('solver.py')),
                                '--intervals',bad,'--duration','16'], capture_output=True,text=True)
            assert run.returncode==2 and 'Invalid input' in run.stderr and not run.stdout
        print('Malformed interval-list shapes and boolean endpoint rejected by the CLI.')


if __name__=='__main__':
    run()
