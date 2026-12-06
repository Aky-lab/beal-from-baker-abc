"""Replay the two matching actions' incidence correspondence."""
from signature_3511_a5_matching import N, PGL, PSL, matching, orbit, orbits

if not __debug__:
    raise SystemExit("Run without python -O; assertions are rejecting checks.")

A,B = map(sorted,orbits)
left = {(a,b) for a in A for b in B}
relations = []
while left:
    a,b = min(left)
    rel = {(matching(g,a),matching(g,b)) for g in PSL}
    assert rel <= left
    left -= rel
    relations.append(rel)
assert sorted(map(len,relations))==[55,66]
R = next(rel for rel in relations if len(rel)==55)
M = [[int((a,b) in R) for b in B] for a in A]
for i in range(11):
    for j in range(11):
        h = 5 if i==j else 2
        assert sum(M[i][k]*M[j][k] for k in range(11))==h
        assert sum(M[k][i]*M[k][j] for k in range(11))==h
assert all((matching(g,b),matching(g,a)) in R for g in PGL-PSL for a,b in R)

X,Y = (sorted({frozenset(orbit(N,a)) for a in o},key=len) for o in (A,B))
assert list(map(len,X))==list(map(len,Y))==[2,3,6]
for i,row in enumerate([[2,0,1],[0,1,2],[3,4,2]]):
    for j,n in enumerate(row):
        assert all(sum((a,b) in R for a in X[i])==n for b in Y[j])
        assert all(sum((a,b) in R for b in Y[i])==n for a in X[j])
print("PASS symmetric (11,5,2) incidence, both conjugations, all CM orbit coefficients")
