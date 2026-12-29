"""Exact scalar cross-checks for the new comparisons, independent of witnesses."""
from fractions import Fraction as F
from specs import TESTS, PARENT, CHILD, SMALL, BRIDGE, powers
from rowlaw import require


def score(key,x):
    return sum(k*terms[0]**4 for k,terms in powers(key,x,x))


def main():
    eps = F(1,10**9)
    lo,hi = PARENT
    require(1/lo-1==SMALL[1] and 1/hi-1==SMALL[0], "parent map")
    require(score("parent",lo)==F(".2566") and score("parent",hi)==F(659,2401),
            "parent endpoints")
    # The derivative is at least the stated left-end expression.
    db = 4*lo**3-8*(1-lo)**3-28*(5-7*lo)**3
    require(db>1 and db>2*(hi-F(".26")), "parent derivatives")
    C = F(".444")
    require(lo-score("parent",lo)+eps<C<lo and C/(3+lo)<=F(".12"),
            "parent prefix")
    require(2+lo>F("3.25")*C, "monotone Z bound")
    require((C-F(".26"))/(2+lo-F("3.25")*F(".26"))<F(".1"), "parent Z")
    for e in (F(".26"),C):
        require(score("parent",lo)-eps-F(".22")*e>(lo-e)**2, "parent spectrum")
    print("PASS parent prefix and spectral split at .26")

    lo,hi = SMALL
    require(score("small",lo)==F(34,625) and score("small",hi)==F(165,2401),
            "small endpoints")
    require(8*lo**3-16*(1-2*lo)**3>0, "small score increasing")
    require(8*hi**3+20*(5*hi-2)**3<1, "small shortfall increasing")
    C = F(".361")
    require(hi-score("small",hi)+eps<C<lo and C/(3+lo)<F(1,8), "small prefix")
    require(2+lo>F("3.25")*C, "monotone Z bound")
    require((C-F(".33"))/(2+lo-F("3.25")*F(".33"))<F(".024"), "small Z")
    require(score("small",lo)-eps-2*F(".024")*F("1.024")*C>(hi-F(".33"))**2,
            "small spectrum")
    print("PASS smaller prefix and spectral split at .33")

    for key in ("low","smallLow","res","sub1000","coarse","fine2"):
        spec = TESTS[key]
        end = spec.corners()[0][-1]
        require(2*end+F(8,3)*end**2<spec.rate, ("prefix slope",key))
    for key in ("smallHigh","highB","highC"):
        spec = TESTS[key]
        zmax = spec.corners()[1][-1]
        require(2*(1+zmax)<=spec.mixed, ("mixed slope",key))
    for left,right in (("smallLow","smallHigh"),("fine2","coarse"),("low","highB"),
                       ("highB","highC"),("sub1000","res")):
        require(TESTS[left].corners()[0][-1]==TESTS[right].corners()[0][0],
                ("deficit gap",left,right))
    print("PASS slopes and shared deficit endpoints")

    lo,hi = BRIDGE
    # The derivative of 2z^4+(1-2z)^4 is at most 8*hi^3.
    require(8*hi**3<1 and 1-2*hi>=0 and hi-score("bridge",hi)<F(".11")*(3+lo),
            "bridge initial cap")
    spec = TESTS["bridge2"]
    for e in spec.corners()[0]:
        require(spec.penalty(e,0)==2*e**2*(1+e), "bridge chord")
        require(spec.reduction(e,0)==e, "bridge cap")
    require(F(2,5)<=CHILD[0]<=CHILD[1]<=F(1,2), "deep construction")
    print("PASS bridge kernel reduction and convex chord, deep construction range")


if __name__=="__main__":
    main()
