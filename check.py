"""Exact finite checks for the constructions. Python 3.10+, standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def reverse_gap(hist, diagonal, h, diff):
    positive = sorted(hist.elements())
    negative = sorted(diff.elements(), reverse=True)
    assert len(positive) == len(negative)
    return h*diagonal + dot(positive, negative)


def polynomial_and_graph(q=17, t=2):
    n, m = t*q*q, q*q//2
    keys = [tuple((a*x*x+b*x+c) % q for x in range(q))
            for a, b, c in product(range(t), range(q), range(q))]
    assert len(set(keys)) == n
    for x, y in combinations(range(q), 2):
        pairs = Counter((v[x], v[y]) for v in keys)
        assert len(pairs) == q*q and set(pairs.values()) == {t}
    rows = set()
    for f in keys:
        overlaps = Counter(sum(a == b for a, b in zip(f, g)) for g in keys)
        assert overlaps.pop(q) == 1 and set(overlaps) <= {0, 1, 2}
        assert sum((q*x-q+1)**2*y for x, y in overlaps.items()) + (q*q-q+1)**2 == n*(q*q-q+1)
        rows.add(tuple(sorted(overlaps.items())))
    edges = [(i % m, (i % m+i//m) % m) for i in range(n)]
    assert len(set(edges)) == n
    stars = [[set() for _ in range(m)] for _ in range(2)]
    for j, edge in enumerate(edges):
        for side in range(2):
            stars[side][edge[side]].add(j)
    L = max(len(star) for side in stars for star in side)
    assert L <= 2*t+1
    # At a fixed query the target is fixed. The other labels can be in any
    # order. The minimum score uses opposite sorting of the remaining lists.
    cases = set()
    for a, ea in enumerate(edges):
        for b, eb in enumerate(edges):
            if a == b:
                continue
            x = Counter()
            h = 0
            for part in range(2):
                if ea[part] != eb[part]:
                    h += 1
                    x.update(stars[part][ea[part]])
                    x.subtract(stars[part][eb[part]])
            assert x.pop(a) == h and x[b] == -h
            hist = Counter(x.values())
            hist[0] += n-1-len(x)
            cases.add((h, tuple(sorted(hist.items()))))
    hebb, ls = [], []
    for row in rows:
        g = Counter(dict(row))
        p = Counter({q*x-q+1: count for x, count in row})
        for h, diffs in cases:
            y = Counter(dict(diffs))
            hebb.append(F(reverse_gap(g, q, h, y), 2*q))
            ls.append(F(reverse_gap(p, q*q-q+1, h, y), 2*n))
    assert min(hebb) > 0 and min(ls) > 0
    print(f"Q={q}, t={t}, N={n}, m={m}, max degree {L}")
    print(f"{len(rows)} key histograms, {n*(n-1)} ordered edge pairs, {len(cases)} difference histograms")
    print(f"Exact minimum score gap: Hebbian {min(hebb)}, least squares {min(ls)}")


def projection_and_distances(t=3, q=37):
    keys = [(x, y, (x+y) % t) for x, y in product(range(t), repeat=2)]
    n = len(keys)
    # Projection scaled by n, integer entries.
    p = [[t*sum(x == y for x, y in zip(a, b))-2 for b in keys] for a in keys]
    assert all(sum(row) == n for row in p)
    assert all(dot(row, p[j]) == n*row[j] for row in p for j in range(n))
    for i in range(n):
        for sym in range(3):
            assert all(sum(p[i][j] for j in range(n) if keys[j][sym] == k)
                       == n*(keys[i][sym] == k) for k in range(t))
    words = [[(a*x*x+a*a*x+a*a*a) % q for x in range(q)] for a in range(n)]
    gram = [[sum(x == y for x, y in zip(a, b)) for a in words] for b in words]
    assert all(gram[i][j] <= 2 for i in range(n) for j in range(n) if i != j)
    # Every query has the same row multiset with its diagonal distinguished.
    # Enumerate each distinct placement once, including every possible target.
    assert len(set(tuple(sorted(row)) for row in p)) == 1
    assert all(p[i][i] == max(p[i]) and p[i].count(p[i][i]) == 1 for i in range(n))
    distinct = set(permutations(p[0]))
    correct, wrong = [], []
    for row in distinct:
        a = row.index(max(row))
        for j in range(n):
            z = [row[k]-n*(k == j) for k in range(n)]
            squared = F(dot([dot(v, z) for v in gram], z), n*n*q)
            (correct if j == a else wrong).append(squared)
    assert max(correct) < 1 < min(wrong)
    print(f"Projection t={t}, N={n}, Q={q}: {len(distinct)} row placements represent all {factorial(n)} bindings per query")
    print(f"Exact extreme squared distances: correct max {max(correct)}, incorrect min {min(wrong)}")


def mutually_unbiased():
    # F_8 with modulus x^3+x+1. Elements use polynomial bit coordinates.
    def mul(a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            b >>= 1
            a <<= 1
            if a & 8:
                a ^= 11
        return r
    def trace(a):
        sq = mul(a, a)
        return a ^ sq ^ mul(sq, sq)
    assert all(trace(x) in {0, 1} for x in range(8))
    def polar(a, z, w):
        x, c, y, e = z & 7, z >> 3, w & 7, w >> 3
        l, r = trace(mul(a, x)), trace(mul(a, y))
        return trace(mul(mul(a, a), mul(x, y))) ^ (l*r) ^ (c*r) ^ (e*l)
    bases = []
    for a in range(8):
        quad = [sum(polar(a, 1 << i, 1 << j) for i, j in combinations(range(4), 2)
                    if (z >> i) & 1 and (z >> j) & 1) % 2 for z in range(16)]
        assert all(quad[z] ^ quad[w] ^ quad[z ^ w] == polar(a, z, w)
                   for z, w in product(range(16), repeat=2))
        bases.append([[(-1)**(quad[z]+(z & h).bit_count()) for z in range(16)] for h in range(16)])
    assert all(dot(x, y) == 0 for basis in bases for x, y in combinations(basis, 2))
    assert all(abs(dot(x, y)) == 4 for a, b in combinations(bases, 2) for x in a for y in b)
    assert all(v[0]==1 for basis in bases for v in basis)
    assert all(sum(column)==0 for basis in bases for column in list(zip(*basis))[1:])
    centered=[v[1:] for basis in bases for v in basis]
    assert max(abs(dot(u,v)) for u,v in combinations(centered,2)) == 5
    print("Real bases p=16: 8 orthogonal bases, cross-basis magnitude 1/4, centered coherence 1/3")


def centered_words(q, parameters):
    polys = [tuple((a*x*x+b*x+c) % q for x in range(q)) for a,b,c in parameters]
    assert len(set(polys)) == len(polys)
    # Centered products multiplied by q-1.
    h = [[sum(x == y for x,y in zip(u,v))-1 for v in polys] for u in polys]
    assert all(-1 <= h[i][j] <= 1 for i in range(len(h)) for j in range(i))
    return h


def signed_edge_check(p=10, q=37):
    keys = []
    for i in range(p):
        j = (i+1) % p
        for sign in (1,-1):
            keys.append([int(x == min(i,j))+sign*int(x == max(i,j)) for x in range(p)])
    n = len(keys)
    columns = list(zip(*keys))
    assert all(dot(x,y) == 4*(i == j) for i,x in enumerate(columns) for j,y in enumerate(columns))
    g = [[dot(x,y) for y in keys] for x in keys]
    h = centered_words(q, [(a,a*a,a**3) for a in range(n)])
    gaps = []
    for i,row in enumerate(g):
        arow = sorted(row[:i]+row[i+1:])
        for a,b in permutations(range(n),2):
            diffs = [x-y for x,y in zip(h[a],h[b])]
            gain = row[i]*diffs.pop(a)
            gain += dot(arow, sorted(diffs,reverse=True))
            gaps.append(F(gain,2*(q-1)))
    assert min(gaps) > 0
    print(f"Signed cycle roots p={p}, Q={q}: smallest gap {min(gaps)}, projection gap {min(gaps)/2}")


def axis_check(q=11):
    # The degree-two cycle construction with m=55 on each side has two
    # slots of coefficient 1/2 at every query. All others have coefficient
    # zero, apart from the query itself. Common constant translation of the
    # quadratic words reduces the target to one of ten representatives.
    m = q*(q-1)//2
    n = 2*m
    edges = [(i % m, (i % m+i//m) % m) for i in range(n)]
    assert all(sum((x == u)+(y == v) for u,v in edges) == 4 for x,y in edges)
    h = centered_words(q, [(a,a*a,c) for a in range(q-1) for c in range(q)])
    assert all(sum(row) == 0 for row in h)
    shift = [i//q*q+(i+1)%q for i in range(n)]
    assert all(h[shift[i]][shift[j]] == h[i][j] for i in range(n) for j in range(n))
    lam, threshold = F(1,100), F(3,4)
    largest, smallest = -10**9, 10**9
    placements = 0
    cone_cases = set()
    for a in range(0,n,q):
        outside = [j for j in range(n) if j != a]
        for b,c in combinations(outside,2):
            # norm2/(2(q-1)) is the squared length, and score/(2(q-1)) a score.
            norm2 = 3*(q-1)+2*h[a][b]+2*h[a][c]+h[b][c]
            target = 2*h[a][a]+h[b][a]+h[c][a]
            wrong = max(2*h[a][j]+h[b][j]+h[c][j] for j in outside)
            largest = max(largest, norm2-200*target)
            smallest = min(smallest, norm2-200*wrong)
            placements += 1
            cone_cases.add((norm2, target, wrong))
    high = F(largest,200*(q-1))+2*threshold
    low = F(smallest,200*(q-1))+2*threshold
    assert high < 0 < low
    S = 2*lam+(1-lam)*n
    b2 = (2*lam*threshold)/((S-1)**2-1+2*lam*threshold)
    assert 0 < b2 < 1
    for eps2,s2 in [(F(1),1-b2),(F(1,4),F(1,8))]:
        if eps2 == 1:
            assert s2*(1-2*lam*threshold)+(1-s2)*(S-1)**2 == eps2
        else:
            assert eps2-s2*(1-2*lam*threshold) > 0
        assert eps2+s2*lam*high < eps2 < eps2+s2*lam*low
    print(f"Shared coordinate Q={q}, N={n}: {placements} placement classes, scaled error max {high}, incorrect min {low}")
    # Parametrize each cosine threshold k by a chosen shared coordinate b.
    # All dot products are positive here, so squared inequalities are exact.
    for b in (F(1, 100000), F(1, 2), F(99999, 100000)):
        lam = b*b/100
        s2 = 1-b*b
        S = 2*lam+(1-lam)*n
        k = b+lam*s2*threshold/(b*S)
        assert b < k < 1 and b > k/2
        for norm2,target,wrong in cone_cases:
            read2 = (b*S)**2 + s2*lam**2*F(norm2, 2*(q-1))
            good = b*b*S + s2*lam*F(target,2*(q-1))
            bad = b*b*S + s2*lam*F(wrong,2*(q-1))
            assert good > bad > 0 and good**2 > k**2*read2 > bad**2
    print(f"Normalized reads: all {len(cone_cases)} score and length triples at each of 3 exact thresholds")
    # Interchange the two lists. Every edge has two neighbors. A competing
    # edge is either incident to the target (one shared endpoint) or disjoint.
    # The two extreme scores use opposite sorted placements of key weights.
    unit=F(m,2*(m-1)*(q-1))
    high,low=0,2
    for i,row in enumerate(h):
        coeff=sorted(row[:i]+row[i+1:])
        low=min(low, unit*(2*row[i]+sum(coeff[:2])))
        high=max(high, unit*(row[i]+2*coeff[-1]+coeff[-2]),
                 unit*(2*coeff[-1]+coeff[-2]+coeff[-3]))
    assert high < F(3,4) < low
    print(f"Reversed graph and polynomial lists: correct score min {low}, incorrect max {high}")



def matching_signs(m=5, degree=2, q=37):
    n=2*m*degree
    t=F(1,degree)
    assert (q-1)>16*degree
    for balanced in (False,True):
        keys=[]
        for h in range(degree):
            sigma=-1 if balanced and h>=degree//2 else 1
            for i in range(m):
                for z in (1,-1):
                    keys.append([sigma*int(k==i)+sigma*z*int(k==m+(i+h)%m)
                                 for k in range(2*m)])
        cols=list(zip(*keys))
        assert all(dot(x,y)==2*degree*(i==j)
                   for i,x in enumerate(cols) for j,y in enumerate(cols))
        for i,x in enumerate(keys):
            row=[F(dot(x,y),2*degree) for y in keys]
            assert sum(row)==int(not balanced)
            assert row[i]==t and max(row[:i]+row[i+1:])==t/2
            assert sum(map(abs,row))==2-t and dot(row,row)==t
    assert (2-t)/(q-1)<t/8 and (2-t)**2/(q-1)<t/4
    assert F(9,16)*F(3,4)>F(5,8)**2 and F(9,16)*F(5,4)<F(7,8)**2
    print(f"Two matching sign patterns N={n}: projection row sums 0 and 1, absolute row sum {2-t}")


def signed_incidence_extrema(p=20):
    for signed in (False,True):
        signs=list(product((-1,1),repeat=2)) if signed else [(1,1)]
        vectors=[{i:a,j:b} for i,j in combinations(range(p),2) for a,b in signs]
        n=len(vectors)
        # Coordinate permutations and, in the signed case, sign changes
        # act transitively. One row realizes every row histogram.
        v=vectors[0]
        row=[sum(a*w.get(i,0) for i,a in v.items()) for w in vectors[1:]]
        assert max(row)==1
        assert sum(map(abs,row))==(8*(p-2)+2 if signed else 2*(p-2))
        row.remove(1)
        row.sort()
        bound=sum(row[-1-j]-row[j] for j in range(n//4))
        assert bound==sum(map(abs,row))
        print(f"Incidence roots p={p}, signed={signed}, N={n}: normalized prefix {F(p*bound,n)}")


def asymmetric_check(m=8):
    # Each slot is one edge of a complete bipartite graph. Matrix entries
    # are multiplied by 2m, and the two endpoint weights depend on the row.
    edges=list(product(range(m),repeat=2))
    n,p=m*m,2*m-1
    c=[[(m+2*(-1)**x)*(x==z)+(m-2*(-1)**x)*(y==w)
        for z,w in edges] for x,y in edges]
    assert any(c[i][j]!=c[j][i] for i,j in combinations(range(n),2))
    # Exact rank by rational elimination.
    a=[list(map(F,row)) for row in c]
    rank=0
    for col in range(n):
        pivot=next((i for i in range(rank,n) if a[i][col]),None)
        if pivot is None:
            continue
        a[pivot],a[rank]=a[rank],a[pivot]
        for i in range(rank+1,n):
            if a[i][col]:
                multiple=a[i][col]/a[rank][col]
                a[i]=[u-multiple*v for u,v in zip(a[i],a[rank])]
        rank+=1
    assert rank==p
    costs=[]
    for i,j in permutations(range(n),2):
        row=sorted(c[i][h] for h in range(n) if h!=i and h!=j)
        prefix=sum(row[-1-k]-row[k] for k in range(n//4))
        costs.append(F(p*prefix,n*(c[i][i]-c[i][j])))
    assert max(costs)==F(p,n)*(F(m-2,1)/(F(1,2)-F(1,m))+1)
    print(f"Asymmetric matrix N={n}, rank {rank}: maximum normalized quarter-prefix {max(costs)}")


def orthogonal_four_check(T=5,t=2,q=103):
    tuples = [(u,v,(u+v)%T,(u+2*v)%T)
              for u,v in product(range(T),repeat=2) if (u+3*v)%T < t]
    keys=[]
    for point in tuples:
        for row in range(4):
            key=[0]*(4*T)
            for part,x in enumerate(point):
                key[part*T+x] = 1-2*(part == row)
            keys.append(key)
    cols=list(zip(*keys))
    assert all(dot(x,y) == 4*t*(i==j) for i,x in enumerate(cols) for j,y in enumerate(cols))
    for i,k in enumerate(keys):
        row=[F(dot(k,x),4*t) for x in keys]
        assert sum(row)==1 and row[i]==F(1,t)
        assert max(row[:i]+row[i+1:]) == F(1,4*t)
        assert sum(map(abs,row)) == 4-F(3,t)
    centered_words(q, [(a,a*a,a**3) for a in range(len(keys))])
    upper = 1-F(1,t)+F(25,q-1)
    lower = 1+F(1,2*t)-F(25,q-1)
    assert upper < 1 < lower
    print(f"Orthogonal four-row blocks T={T}, t={t}, N={len(keys)}: squared correct <= {upper}, incorrect >= {lower}")


def vertex_projection():
    # Five vertices and the ten edges of K5. On constants the projection
    # includes both groups separately. On their orthogonal complements
    # the cross block has multiplier -sqrt(lambda/2)*sqrt(1-3*lambda/2).
    m=5
    edges=list(combinations(range(m),2))
    l,n=m-1,len(edges)
    N=n+m
    lam=F(2,19)
    mixed=F(4,19)
    assert mixed**2==lam/2*(1-(l-1)*lam/2)
    P=[[F(0) for j in range(N)] for i in range(N)]
    for i,e in enumerate(edges):
        for j,f in enumerate(edges):
            P[i][j]=lam*len(set(e)&set(f))/2+(1-lam*l)/n
        for a in range(m):
            P[i][n+a]=P[n+a][i]=-mixed*(int(a in e)-F(2,m))
    for a,b in product(range(m),repeat=2):
        P[n+a][n+b]=int(a==b)-lam*(l if a==b else 1)/2+lam*l/m
    assert all(sum(row)==1 for row in P)
    assert sum(P[i][i] for i in range(N))==m+1
    assert all(dot(P[i],P[j])==P[i][j] for i,j in product(range(N),repeat=2))
    # A centered regular simplex makes all assignments equivalent.
    good,bad=[],[]
    for i,row in enumerate(P):
        squared=(N*row[i]-1)/(N-1)
        for j in range(N):
            score=(N*row[j]-1)/(N-1)
            distance2=1+squared-2*score
            if i==j:
                assert score>0 and 16*score**2>squared
                good.append(distance2)
            else:
                assert score<=0 or 16*score**2<squared
                bad.append(distance2)
    assert max(good)<1-lam/2<min(bad)
    print(f"Vertex projection N={N}, rank {m+1}: correct max {max(good)}, incorrect min {min(bad)}, cosine threshold 1/4")


def hebbian_middle(q=53):
    degree=2
    n=2*q*degree
    keys=[]
    for i,h,z in product(range(q),range(degree),(1,-1)):
        keys.append([int(j==i)+z*int(j==q+(i+h)%q) for j in range(2*q)])
    columns=list(zip(*keys))
    assert all(dot(x,y)==2*degree*(i==j) for i,x in enumerate(columns)
               for j,y in enumerate(columns))
    for i,v in enumerate(keys):
        row=[F(dot(v,w),2*degree) for w in keys]
        assert row[i]==F(1,degree) and max(row[:i]+row[i+1:])==F(1,2*degree)
        assert sum(map(abs,row))<=2 and dot(row,row)==row[i]
    h=centered_words(q,[(a,a*a,c) for a in range(2*degree) for c in range(q)])
    assert all(sum(row)==0 for row in h)
    delta=F(1,4)
    assert degree==int(1/(delta+F(10,q-1)))
    upper=1-F(1,degree)+F(9,q-1)
    lower=1-F(9,q-1)
    assert upper<1-delta<lower
    print(f"Hebbian projection lift Q={q}, N={n}: squared correct <= {upper}, incorrect >= {lower}")


def signed_negative_mass_check():
    """All sign sets on three supports, then finite ordered-block examples."""
    from fractions import Fraction
    from itertools import combinations, product

    patterns = tuple(product((1, -1), repeat=2))
    choices = [tuple(patterns[j] for j in range(4) if mask & (1 << j))
               for mask in range(16)]

    def vertex_cost(left, i, right, j):
        return sum(2 if x[i] == y[j] else -1 for x in left for y in right)

    equal = 0
    for ab, ac, bc in product(choices, repeat=3):
        lhs = (vertex_cost(ab, 0, ac, 0) + vertex_cost(ab, 1, bc, 0)
               + vertex_cost(ac, 1, bc, 1))
        rhs = 2 * (len(ab) + len(ac) + len(bc))
        assert lhs <= rhs
        equal += int(lhs == rhs)
    assert equal == 138

    def verify(p, k, complement=False):
        # k=0 denotes the ordered construction at density one.
        starts = (lambda t: t) if k == 0 else (lambda t: t // (2 * (p // k)))
        vectors = []
        imbalance = [0] * p
        degree = [0] * p
        for i, j in combinations(range(p), 2):
            for s, t in patterns:
                if starts(i) != starts(j):
                    include = (s == 1)
                else:
                    include = (s == t == 1 and starts(i) < k // 2)
                if include == complement:
                    continue
                vectors.append((i, j, s, t))
                imbalance[i] += s
                imbalance[j] += t
                degree[i] += 1
                degree[j] += 1
        n = len(vectors)
        assert len(set(vectors)) == n
        negative = 0
        row_abs = [0] * n
        row_max = [-2] * n
        for u, (i, j, s, t) in enumerate(vectors):
            for v in range(u):
                a, b, x, y = vectors[v]
                # Twice the inner product, also the ordered contribution.
                val = (s*x*(i == a) + s*y*(i == b)
                       + t*x*(j == a) + t*y*(j == b))
                negative += max(-val, 0)
                row_abs[u] += abs(val)
                row_abs[v] += abs(val)
                row_max[u] = max(row_max[u], val)
                row_max[v] = max(row_max[v], val)
        assert min(row_max) == max(row_max) == 1
        assert all(abs(p * z - 4 * n) <= 10*p for z in row_abs)
        assert 6*p*negative >= 8*n*n - (4*p+3)*p*n
        assert abs(sum((d*d-u*u)//4 for d,u in zip(degree,imbalance))
                   -negative) <= n
        if k == 0:
            assert n == p*(p-1)
            assert imbalance == [2*(p-t-1) for t in range(p)]
            ratio = Fraction(p*negative, n*n)
            assert ratio == Fraction(2*(p-2), 3*(p-1))
            return ratio
        rho = Fraction(k+1 if complement else k-1, k)
        assert max(abs(d - 2*p*rho) for d in degree) <= 4
        exact = sum(Fraction(2,k) * (1-Fraction(2*j+1,k))**2
                    for j in range(k//2))
        assert exact == Fraction(k*k-1, 3*k*k)
        assert 1-exact/(rho*rho) == (4*rho-2)/(3*rho)

    p = 12
    ratio = verify(p, 0)
    for k in (2, 3, 4, 6, 12):
        for complement in (False, True):
            verify(p, k, complement)
    print(f"Signed negative mass: 4096 triangles, {equal} tight. "
          f"Ordered p={p} gives {ratio}. Ten block sets checked.")


if __name__ == "__main__":
    polynomial_and_graph()
    projection_and_distances()
    mutually_unbiased()
    signed_edge_check()
    axis_check()
    asymmetric_check()
    signed_incidence_extrema()
    signed_negative_mass_check()
    vertex_projection()
    hebbian_middle()
    matching_signs()
    orthogonal_four_check()

