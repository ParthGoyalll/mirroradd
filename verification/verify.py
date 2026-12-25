"""MirrorAdd, Paper A 2.6.2. Run with Python 3.10+ (standard library, no -O).
Rebuild the two alternating transfers from the digit equations. All tests use
integers or exact fractions. No network, file writes or third-party modules.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path
import re

if not __debug__:
    raise SystemExit("Run without -O to enable the certificate checks.")

BITS = list(product(range(2), repeat=2))

@lru_cache(None)
def edges(b, side, state):
    u, q, r, t, y = state
    out = []
    for v, p in BITS:
        if side == "S":
            s = y + b*q - p
            z = s - b*v + u
            nxt = (v,p,r,t,z)
        else:
            s = y + b*v - r
            z = s - b*t + p
            nxt = (u,q,v,p,z)
        if 0 <= s <= 2*b-2 and 0 <= z < b:
            out.append((nxt, min(s+1, 2*b-1-s)))
    assert len(set(n[-1] for n,w in out)) == len(out)
    return out

def accept(b, side, state):
    u,q,r,t,y = state
    test, s = (r==t, y+b*q-u) if side=="S" else (u==q, y+b*t-r)
    return test and 0 <= s <= 2*b-2 and s%2 == 0

def transfer(b, limit):
    O = [0,0,b%2]
    A = O.copy()
    row = {}
    for k,w in edges(b,"C",(0,0,0,1,1)):
        # The outermost carry pair uses w_0. Its sum is 1+b*v_c.
        s = 1+b*k[2]
        row[k] = (1,min(s,2*b-1-s))
    if b==2:
        assert row == {(0,0,0,1,0):(1,1)}
    else:
        assert row == {(0,0,1,0,1):(1,b-2),(0,0,1,1,2):(1,b-2)}
    seen = {"S":set(),"C":set()}
    for L in range(3,limit+1):
        side = "S" if L%2 else "C"
        seen[side].update(row)
        O.append(0)
        A.append(0)
        new = defaultdict(lambda:[0,0])
        for k,(count,weight) in row.items():
            if accept(b,side,k):
                O[-1] += count
                A[-1] += weight
            for n,w in edges(b,side,k):
                new[n][0] += count
                new[n][1] += weight*w
        row = new
    assert all(len(x)==(30 if b==2 else 22) for x in seen.values())
    return O,A,seen

def branches(b,L,power=0):
    # power 0 counts distinct images; power 2 gives the pure second moment.
    def one(n,sign):
        if n==0: return 0
        if n==1: return (b-1)//2 if sign==1 else b//2
        beta = sum(k**power for k in range(1,b))
        m=n//2
        z=sign*(b-1)**power
        g=(2*beta-z)*(2*beta+b**power)**(m-1)
        h=z*b**(power*(m-1))
        return (g+h)//2 if n%2==0 else (b*g+(b%2)*h)//2
    return one(L,1),one(L-1,-1)

def direct(b,N,O,A):
    # Literal digit reversal from the definition, independent of the graph.
    prev=Counter()
    for L in range(1,N+1):
        cur,nxt=Counter(),Counter()
        for n in range(b**(L-1),b**L):
            k,z=n,0
            while k:
                k,r=divmod(k,b)
                z=z*b+r
            y=n+z
            (cur if y<b**L else nxt)[y]+=1
        assert (len(cur),len(prev))==branches(b,L)
        assert (sum(v*v for v in cur.values()),sum(v*v for v in prev.values()))==branches(b,L,2)
        if b==10:
            assert sum(y//(10**(L-1))>=2 for y in cur)==(4 if L==1 else 8*19**(L//2-1)*(10 if L%2 else 1))
        assert len(cur.keys() & prev.keys())==O[L]
        assert sum(prev[y]*v for y,v in cur.items())==A[L]
        cap=(b-1)*b**(L//2-1) if L>=2 else int(b>=3)
        assert max((cur+prev).values(),default=0)==cap
        if L>=2:
            y=b**L-1-(b**(L//2) if L%2 and b%2==0 else 0)
            assert cur[y]+prev[y]==cap
        prev=nxt

def convolution(Q,O):
    return [sum(a*O[i-j] for j,a in enumerate(Q) if j<=i) for i in range(len(O))]

def check(b,O,A):
    if b==2:
        Q=[1,0,-3,0,2,0,-2,0,1,0,2,0,0,0,1]
        P=[0,0,0,0,1,0,-2,1,1,-1,-2]
        c=[7,-12,4,12,-64,-32,32]
        assert A[3:17:2]==[0,0,2,8,28,100,420]
        assert A[4:18:2]==[1,2,8,24,92,348,1364]
    else:
        Q,P=([1,-1,-1,0,-1],[0,0,1]) if b%2 else ([1,0,-2,0,-3,0,-1],[0,0,0,1,1])
        c=[b*b+3*b-5,-b**3+5*b-4,-b**4-3*b**3+13*b*b-10*b+4,
           -4*b**5+21*b**4-38*b**3+28*b*b-8*b,2*b*b*(b-1)**3*(b-2)]
    assert convolution(Q,O)==P+[0]*(len(O)-len(P)), b
    for a in (A[3::2], A[4::2]):
        for i in range(len(c),len(a)):
            assert a[i]==sum(d*a[i-j] for j,d in enumerate(c,1)), (b,i+1)
    if b==10:
        nums=[0]+[sum(branches(b,L))-O[L] for L in range(1,len(O))]
        p=[0,4,18,23,-29,-58,-34,-81,-45,-32,-9]
        assert convolution([1,1],convolution([1,0,-19],convolution(Q,nums)))==p+[0]*(len(nums)-len(p))
        # Decimal values tabulated in Griswold, Versum Numbers, p. 2.
        assert nums[1:11]==[4,14,93,256,1793,4872,34107,92590,648154,1759313]
        for L in range(1,11):
            cells=[L,*branches(b,L),O[L],nums[L],nums[L]]
            assert ' & '.join(map(str,cells))+' '+chr(92)*2 in APP
    if b<=6:
        assert ('$b='+str(b)+'$ & '+' & '.join(map(str,O[1:13]))) in APP

def printed_graph(b,seen):
    def number(v):
        if v=='b': return b
        return b-int(v[2:]) if v.startswith("b-") else int(v)
    st,adj={},{}
    for line in APP.splitlines():
        match=re.match(r'\$([SC]_\{\d+\})\$ & \$\((.*?)\)\$ & (.*)',line)
        if match:
            name,coord,rest=match.groups()
            st[name]=tuple(map(number,coord.split(',')))
            adj[name]=re.findall(r'\$([SC]_\{\d+\})\$ \(\$(.*?)\$\)',rest)
    assert len(st)==44
    for side in "SC":
        assert {v for k,v in st.items() if k[0]==side}==seen[side]
    for k,v in st.items():
        assert sorted((st[n],number(w)) for n,w in adj[k])==sorted(edges(b,k[0],v)),(b,k)

def reduced(O,odd):
    tables = APP.split("State & Side & Accept")[1:]
    assert len(tables)==2
    mat=[]
    for line in tables[0 if odd else 1].split('bottomrule')[0].splitlines():
        if re.match(r'^\d+ & ',line):
            idx,side,a,rest=line.split(' & ')
            assert int(idx)==len(mat)
            mat.append((int(a),[(int(i),int(w)) for i,w in re.findall(r'(\d+):(\d+)',rest)]))
    assert len(mat)==(16 if odd else 14)
    V=[a for a,out in mat]
    for val in O[3:]:
        V=[sum(w*V[i] for i,w in out) for a,out in mat]
        assert V[0]==val

def digit_sums(L):
    # Independent check for Table 5. A middle position permits only even sums.
    def sums(n):
        def walk(i,y):
            j=n-1-i
            if i>j:
                if 10**(L-1)<=y<10**L: yield y
            elif i==j:
                for d in range(int(i==0),10):
                    yield from walk(i+1,y+2*d*10**i)
            else:
                for s in range(int(i==0),19):
                    yield from walk(i+1,y+s*(10**i+10**j))
        return set(walk(0,0)) if n else set()
    a,c=sums(L),sums(L-1)
    return len(a),len(c),len(a.intersection(c))

def main():
    for b in range(2,117):
        # Check the length-preservation witness for lengths two through ten.
        for L in range(2,11):
            n=b**(L-1)
            for j in range(1,(b-1).bit_length()+2):
                k,z=n,0
                while k:
                    k,r=divmod(k,b)
                    z=z*b+r
                n+=z
                assert (n<b**L)==(j<=(b-1).bit_length())
        O,A,seen=transfer(b,220 if b<=35 else 56)
        check(b,O,A)
        if b>=7: printed_graph(b,seen)
        if b in (7,8): reduced(O,b%2)
        if b<=10: direct(b,6,O,A)
        if b==10:
            for L in range(1,11):
                assert digit_sums(L)==(*branches(10,L),O[L])
        edges.cache_clear()
    def f(q):
        t=1/q**2
        return 1-3*t+t*t+t**3+t**5
    assert f(Fraction("1.5386013322"))<0<f(Fraction("1.53860133225"))
    print("PASS: Tables 1-6, direct reversals (b=2..10, L=1..6), decimal paired sums L=1..10.")
    print("PASS: overlaps and cross recurrences through L=220 for b=2..35, L=56 for b=36..116.")
    print("PASS: interpolation nodes, binary rational identity, root bracket and decimal numerator.")

if __name__=="__main__":
    _app = Path(__file__).with_name("appendices_generated.tex")
    if not _app.exists():
        _app = Path(__file__).resolve().parent.parent / "paper" / "appendices_generated.tex"
    APP = _app.read_text(encoding="utf-8")
    main()

