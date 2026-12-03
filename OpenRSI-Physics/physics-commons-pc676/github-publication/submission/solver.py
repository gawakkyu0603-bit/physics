"""Minimum-work translation of a harmonic trap with a disconnected actuator range.

Transfer endpoints are the minimum and maximum of the supplied components.
Standalone Python 3.11+; run `python solver.py --help`. Units are explained in README.md.
"""
import argparse
import json
from decimal import Decimal, InvalidOperation, localcontext


ZERO, ONE, TWO = map(Decimal, (0, 1, 2))


class InsufficientPrecision(ArithmeticError):
    pass


def as_decimal(value):
    if isinstance(value, bool) or not isinstance(value, (str, int, Decimal)):
        raise ValueError('Use decimal text, Decimal, or integer inputs instead of binary floats.')
    value = Decimal(value)
    if not value.is_finite():
        raise ValueError('All inputs must be finite.')
    return value


def merge_components(components):
    if not isinstance(components, (list, tuple)):
        raise ValueError('The interval collection must be an array of endpoint pairs.')
    intervals = []
    for pair in components:
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValueError('Each interval needs two endpoints; repeat an isolated point.')
        l, r = map(as_decimal, pair)
        if l > r:
            raise ValueError('An interval has reversed endpoints.')
        intervals.append((l, r))
    merged = []
    for l, r in sorted(intervals):
        if merged and l <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(r, merged[-1][1]))
        else:
            merged.append((l, r))
    if not merged or merged[0][0] == merged[-1][1]:
        raise ValueError('The start and end positions must be distinct.')
    return merged


def project_candidates(K, z):
    # Extremum of a unimodal function over each component occurs at z or at an endpoint.
    return [max(l, min(z, r)) for l, r in K]


def calibration(K, p):
    s = p.sqrt()
    qs = project_candidates(K, ONE - s)
    b = max((q*(ONE-q)-p)/(ONE-q) for q in qs if q < ONE)
    if b <= ZERO:
        raise InsufficientPrecision('The positive terminal displacement was rounded to zero.')

    pieces = []
    def add(left, right, center, component=None):
        left, right = max(left, ZERO), min(right, b)
        if right <= left:
            return
        if pieces and pieces[-1][1] == left and pieces[-1][2:] == (center, component):
            pieces[-1] = (pieces[-1][0], right, center, component)
        else:
            pieces.append((left, right, center, component))

    for i, (l, r) in enumerate(K):
        add(l-s, r-s, None, i)  # free branch q=x+s in this actuator component
        if i+1 < len(K):
            w = K[i+1][0]
            gap = w-r
            # (r-x)(w-x)=p; rationalized to retain the small positive correction.
            switch = r - TWO*p/(gap + (gap*gap + 4*p).sqrt())
            add(r-s, switch, r)
            add(switch, w-s, w)

    elapsed = ZERO
    work = (ONE-b)**2/TWO
    schedule = []
    for left, right, center, component in pieces:
        width = right-left
        if center is None:
            dt = width/s
            dw = width*s
        else:
            near, far = center-right, center-left
            if near <= ZERO:
                raise InsufficientPrecision('A dwell endpoint lost its remaining lag.')
            dt = (far/near).ln()
            dw = width*(near+far)/TWO
        if dt <= ZERO:
            raise InsufficientPrecision('A nonempty phase lost its duration.')
        schedule.append((elapsed, elapsed+dt, left, right, center, component))
        elapsed += dt
        work += dw
    if not schedule or schedule[0][2] != ZERO or schedule[-1][3] != b:
        raise InsufficientPrecision('Numerical partition omitted an endpoint.')
    return elapsed, work, b, schedule


def solve_at_precision(components, duration):
    start, end = components[0][0], components[-1][1]
    length = end - start
    K = [((l-start)/length, (r-start)/length) for l, r in components]
    physical_endpoints = {unit: physical for normalized, original in zip(K, components)
                          for unit, physical in zip(normalized, original)}

    def center_units(z):
        return physical_endpoints[z] if z in physical_endpoints else start+length*z
    P = max(q*(ONE-q) for q in project_candidates(K, ONE/TWO))
    floor = sum(((K[i+1][0]-r)**2/TWO for i, (_, r) in enumerate(K[:-1])), ZERO)
    if P == ZERO:
        return dict(p=None, terminal_mean=start, duration=duration, work_over_k=length**2/TWO,
                    slow_floor_over_k=length**2/TWO, excess_above_floor_over_k=ZERO,
                    saving_from_sudden_over_k=ZERO, phases=[dict(kind='hold', start=ZERO,
                    end=duration, center=start, mean_from=start, mean_to=start)], final_center=end)

    # Bisection in u=log(P/p) covers exponentially small p without linear scanning in p.
    lo, hi = ZERO, min(ONE, duration)
    for _ in range(4096):
        if calibration(K, P*(-hi).exp())[0] >= duration:
            break
        hi *= TWO
    else:
        raise RuntimeError('Unable to bracket the time root.')
    for _ in range(4096):
        u = (lo+hi)/TWO
        p = P*(-u).exp()
        elapsed, work, b, raw = calibration(K, p)
        if abs(elapsed-duration) <= duration*Decimal('1e-26'):
            break
        if u == lo or u == hi:
            raise InsufficientPrecision('Bisection exhausted the available precision.')
        if elapsed < duration:
            lo = u
        else:
            hi = u
    else:
        raise RuntimeError('Time root did not converge.')
    if work <= floor or work >= ONE/TWO:
        raise InsufficientPrecision('Finite-time energy differences were lost to rounding.')

    phases = []
    speed = p.sqrt()
    for t0, t1, left, right, center, component in raw:
        phase = dict(start=t0, end=t1, mean_from=start+length*left, mean_to=start+length*right)
        if center is None:
            low, high = components[component]
            unit_low, unit_high = K[component]
            def ramp_endpoint(mean):
                if mean == unit_low-speed:
                    return low
                if mean == unit_high-speed:
                    return high
                return max(low, min(high, center_units(mean+speed)))
            q0, q1 = ramp_endpoint(left), ramp_endpoint(right)
            phase.update(kind='linear', center_from=q0, center_to=q1,
                         slope_per_dimensionless_time=(q1-q0)/(t1-t0))
        else:
            phase.update(kind='hold', center=center_units(center))
        phases.append(phase)
    return dict(p=p*length**2, terminal_mean=start+length*b, duration=elapsed,
                work_over_k=work*length**2, slow_floor_over_k=floor*length**2,
                excess_above_floor_over_k=(work-floor)*length**2,
                saving_from_sudden_over_k=(ONE/TWO-work)*length**2,
                phases=phases, final_center=end)


def solve(components, duration):
    """Solve the finite-component BV optimum between the outermost supplied endpoints."""
    components = merge_components(components)
    duration = as_decimal(duration)
    if not Decimal('1e-80') <= duration <= 1000:
        raise ValueError('Supported dimensionless durations are 1e-80 through 1000 inclusive.')
    values = [v for pair in components for v in pair if v]
    exponents = [v.as_tuple().exponent for v in values]
    span = max(v.adjusted() for v in values) - min(exponents) + 1
    if span > 120 or max(abs(v.adjusted()) for v in values) > 200:
        raise ValueError('Use at most 120 positional decimal places across coordinates and rescale extreme units.')
    # Additional digits resolve dwells that approach a site within O(exp(-T)).
    prec = 65 + 2*span + max(0, -duration.adjusted()) + int(duration*Decimal('0.45'))
    for _ in range(3):
        with localcontext() as ctx:
            ctx.prec = prec
            try:
                return solve_at_precision(components, duration)
            except InsufficientPrecision:
                prec *= 2
    raise ArithmeticError('Requested geometry/time could not be resolved at increased precision.')


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--intervals', required=True, help='Transfer endpoints are the minimum and maximum positions in the supplied JSON intervals, e.g. [[0,0],[0.14,0.14],[0.68,0.68],[1,1]]')
    parser.add_argument('--duration', required=True, help='dimensionless time mu*k*tau')
    args = parser.parse_args()
    try:
        K = json.loads(args.intervals, parse_float=Decimal, parse_int=Decimal)
        result = solve(K, args.duration)
    except (InvalidOperation, ValueError) as exc:
        parser.error(f'Invalid input: {exc}')
    # Preserve small coordinate or timing differences even when the base value is large.
    print(json.dumps(result, indent=2, default=str))


if __name__ == '__main__':
    main()
