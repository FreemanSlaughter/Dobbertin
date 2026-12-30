"""Optional NumPy search for singleton second, third and fourth norm bounds.

The verifier does not import this module. A candidate is printed only after
its rational radii pass the standard-library integer checker.
"""
import argparse
import json
import math
import sys
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=ROOT/'certificates1400.json')
    parser.add_argument('--index', type=int, default=0)
    parser.add_argument('--iterations', type=int, default=200)
    parser.add_argument('--plan', action='store_true')
    args = parser.parse_args()
    rows = json.loads(args.input.read_text())
    row = rows[args.index] if isinstance(rows, list) else rows
    p, a, b, c, sign, e = row['key']
    if args.plan:
        print(f'Optimize {row["key"]} using {args.iterations} iterations.')
        return 0
    if not 1 <= args.iterations <= 10000:
        parser.error('iterations must lie between 1 and 10000')
    try:
        import numpy as np
    except ImportError:
        parser.error('this optional search requires NumPy')
    from certify_merged import verify

    offsets = sorted((e*sign*u+p//2) % p-p//2 for u in (0, a, b, c))
    offsets = np.array(offsets)-offsets[0]
    slots = sorted(set(offsets % e))
    k = len(slots)
    if k not in (2, 3, 4):
        parser.error('this search requires two through four distinct residues')
    columns = (np.arange(e)[:, None]+np.array(slots)) % e
    widths = np.array([[sum(2.**((i+u)//e) for u in offsets if u % e == s)
                        for s in slots] for i in range(e)])
    log_widths = np.log(widths)
    words = {nu: math.factorial(sum(nu))//math.prod(math.factorial(j) for j in nu)
             for nu in product(range(3), repeat=k) if sum(nu)}
    square = {}
    for left, u in words.items():
        for right, v in words.items():
            nu = tuple(x+y for x, y in zip(left, right))
            square[nu] = square.get(nu, 0)+u*v
    tables = []
    for terms in (words, square):
        exponents = np.array(sorted(terms))
        coefficients = np.array([2*math.log(terms[tuple(nu)]) for nu in exponents])
        tables.append((exponents, coefficients))
    use = [(0, 1.)] if k == 2 else [(0, 1/3), (1, 1/3)] if k == 3 else [(1, .5)]

    def cost(x):
        radii = x[columns]+log_widths
        value = -4*sum(x)
        gradient = np.zeros_like(columns, dtype=float)
        for index, factor in use:
            powers, coefficients = tables[index]
            terms = coefficients[None, :]+2*radii@powers.T
            maximum = terms.max(axis=1)
            terms = np.exp(terms-maximum[:, None])
            total = terms.sum(axis=1)
            value += factor*sum(maximum+np.log(total))
            gradient += 2*factor*((terms@powers)/total[:, None])
        derivative = np.bincount(columns.ravel(), weights=gradient.ravel(), minlength=e)-4
        return value/math.log(2)-p, derivative/math.log(2)

    x = np.log(np.array(row['radii'], dtype=float)/row['denominator'])
    value, gradient = cost(x)
    history = []
    for iteration in range(args.iterations):
        direction = gradient.copy()
        alphas = []
        for step, change, reciprocal in reversed(history):
            alpha = reciprocal*np.dot(step, direction)
            alphas.append(alpha)
            direction -= alpha*change
        if history:
            step, change, reciprocal = history[-1]
            direction *= np.dot(step, change)/np.dot(change, change)
        for (step, change, reciprocal), alpha in zip(history, reversed(alphas)):
            direction += step*(alpha-reciprocal*np.dot(change, direction))
        slope = np.dot(gradient, direction)
        if slope <= 0:
            direction = gradient.copy()
            slope = np.dot(gradient, gradient)
        scale = 1.
        while scale > 1e-10:
            next_x = x-scale*direction
            next_value, next_gradient = cost(next_x)
            if next_value <= value-1e-4*scale*slope:
                break
            scale *= .5
        if scale <= 1e-10:
            break
        step, change = next_x-x, next_gradient-gradient
        dot = np.dot(step, change)
        if dot > 1e-15:
            history.append((step, change, 1/dot))
            history = history[-15:]
        x, value, gradient = next_x, next_value, next_gradient
        if max(abs(gradient)) < 1e-6:
            break
    print(f'Searched {iteration+1} steps, estimated 2 log2(C)-p = {value:.9f}.', file=sys.stderr)
    denominator = 1 << 80
    candidate = dict(key=row['key'], denominator=denominator,
                     radii=[round(float(y)*denominator) for y in np.exp(x)], k=k)
    try:
        saving = verify(candidate)
    except AssertionError:
        print('The candidate did not pass the integer bound.', file=sys.stderr)
        return 1
    print(f'Integer bound passed with {saving} bits saved.', file=sys.stderr)
    print(json.dumps(candidate, indent=1))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
