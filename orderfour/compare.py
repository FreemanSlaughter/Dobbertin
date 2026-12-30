"""Order-four comparisons. Run with Python 3 and SymPy, assertions enabled.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from itertools import product
from sympy import Matrix, Rational, symbols, linear_eq_to_matrix, Poly

s,t,r,v,w,h = symbols('s t r v w h')
P = s,t,r,v
V = s,t,r,v,w,h
half = Rational(1,2)
# Monomial variables for the independent polynomial check.
A,B,C,X,Y = qvars = symbols('a b c x y')
D = (1+A*B*C)*(1+X)*(1+Y)
E = (1+A)*(1+X*B*C)*(1+Y)+(1+A*B)*(1+Y*C)*(1+X)
F = (1+A)*(1+X*B)*(1+Y*C)
total = A*B*C*X*Y


def cancel(expr):
    return Poly(expr.expand(), *qvars, modulus=2).is_zero


assert __debug__
assert cancel(D+E+F+(X+A)*(Y+B)*(1+C))
exponents = Matrix([[s,r,v,1,0],[t,s+w,r-w,0,h]])
T = exponents*Matrix([1]*5)


def vectors(expr, reps):
    assert cancel(expr+sum(m+total/m for m in reps))
    assert len(Poly(expr.expand(),*qvars,modulus=2).terms()) == 12
    return [exponents*Matrix(Poly(m,*qvars).monoms()[0]) for m in reps]


def match(items):
    if not items:
        yield []
        return
    for j in range(1,len(items)):
        for rest in match(items[1:j]+items[j+1:]):
            yield [(items[0],items[j])]+rest


def systems(items):
    for pairs in match(items):
        for flags in product([False,True],repeat=3):
            eq = []
            for (x,y),inv in zip(pairs,flags):
                eq.extend(x+y-T if inv else x-y)
            yield eq


def canonical(eq,variables):
    L,b = linear_eq_to_matrix(eq,variables)
    mat,piv = L.row_join(b).rref()
    if len(variables) in piv:
        return None
    mat = mat[:len(piv),:]
    if variables == V:
        # h is last. A pivot there fixes it to a rational constant.
        if 5 in piv:
            z = mat[-1,-1]
            if not (0 < z < 1 and z.p == 1 and z.q&(z.q-1) == 0):
                return None
    return mat.as_immutable()


def classify(name,expr,reps,templates):
    fixed = name == 'D+F'
    variables = P if fixed else V
    actual = set()
    n = 0
    for eq in systems(vectors(expr,reps)):
        n += 1
        if fixed:
            eq = [f.subs({h:1,w:0}) for f in eq]
        mat = canonical(eq,variables)
        if mat is not None:
            actual.add(mat)
    assert n == 120
    maximal = set()
    for m in sorted(actual,key=lambda x:x.rows):
        if all(m.col_join(a).rank() > m.rows for a in maximal):
            maximal.add(m)
    expected = set()
    for row in templates:
        eq = [a-b for a,b in zip(variables,row)]
        expected.add(canonical(eq,variables))
        if not fixed:
            inv = {s:1-s,t:-t,r:-1-r,v:-v,w:h-1-w}
            expected.add(canonical([x.xreplace(inv) for x in eq],variables))
    assert expected == maximal
    print(name, 'systems', n, 'distinct admissible spaces',len(actual),
          'maximal spaces',len(maximal))


classify('D+F',D+F,[A,X*B,Y*C,A*B*C,X,Y],
         [(1,t,-1,1),(1,0,-1,v),(0,1,0,v),(0,1,-1,1),
          (0,t,0,0),(1,0,0,0)])
classify('E',E,[A,X*B*C,Y,A*B,Y*C,X],
         [(v+1,-v-w-1,-v-1,v,w),(0,0,0,v,0),(0,t,0,0,0),
          (0,0,-h+w,0,w),(half,0,-half,0,(h-1)/2),(0,h,0,1,h)])
classify('D+E',D+E,[1,A,Y*C,X*Y,A*Y,X*Y*C],
         [(v,-v-w,-v,v,w),(0,0,0,v,h),(0,0,w,0,w),
          (0,t,0,0,h),(half,0,-half,0,(h-1)/2),(0,-h,0,1,0)])

# Check the two-term groups on translated intersections.
m,z=symbols('m z')
def group(full, target, expected):
    terms=Poly((D+F).expand(),*qvars,modulus=2).monoms()
    found=[]
    for term in terms:
        vec=full*Matrix(term)
        delta=[(a-b).expand() for a,b in zip(vec[2:],target)]
        if delta==[0,0]:
            found.append(tuple(vec[:2]))
        else:
            f=next(x for x in delta if x!=0)
            if f.coeff(z):
                sol=-f.subs(z,0)/f.coeff(z)
                if all(x.subs(z,sol)==0 for x in delta):
                    assert sol in (-1,0,1)
    assert set(found)=={(0,0),expected} and len(found)==2

full=Matrix([[v,m*t,m*s,0,0],[r,v,m*t,0,0],
             [s,r,v,1,0],[t,s,r,0,1]])
group(full.subs(dict(zip(P,(1,z,-1,1)))), (0,1), (m*z,1))
group(full.subs(dict(zip(P,(1,0,-1,z)))), (0,1), (0,z))
group(full.subs(dict(zip(P,(0,1,0,z)))), (1,0), (m,z))
print('Three translated two-term groups verified')
