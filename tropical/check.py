"""Verify the six determinant values in the four-row calculation.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""


def determinant(rows):
    if not rows:
        return 1
    return sum((-1)**i * v * determinant(
        [row[:i]+row[i+1:] for row in rows[1:]])
        for i, v in enumerate(rows[0]) if v)


def vector(j, index, a, b, c):
    q = [[1,0,0], [0,1,0], [0,0,1]]
    D = [a-1, b, c]
    F = [[2*c,a,b], [2*b,2*c,a], q[0], q[3-j]]
    z = [determinant([row,D,q[j]]) for row in F]
    return [determinant([row+[z[k] if k in (0,index) else 0, int(k==i)]
                         for k,row in enumerate(F)] + [D+[0,0]])
            for i in range(4)]


def test(j):
    samples = [(1,1,1),(2,3,1),(3,1,2),(4,1,3)]
    return [abs(determinant([vector(j, index, *p) for p in samples]))
            for index in (1,2,3)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    assert test(1) == [23856, 35856, 15936]
    assert test(2) == [228608, 61152, 7968]
    print(test(1), test(2))
