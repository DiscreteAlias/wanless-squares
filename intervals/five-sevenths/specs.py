"""Exact declarations for the comparison theorem. No witness inputs."""
from dataclasses import dataclass
from fractions import Fraction as F


def endpoints(s):
    return tuple(F(v) for v in s.split())


PARENT = endpoints("7/10 5/7")
CHILD = endpoints("2/5 .433")
SMALL = endpoints("2/5 3/7")
BRIDGE = endpoints("1/3 3/7")


@dataclass(frozen=True)
class Test:
    # N = q + x. The penalty subtracted from q plus the benchmark is
    # loss + rate*e + mixed*e*z. A blank z omits the kernel test.
    # "e" means the changing kernel cap 1-e, with shared cap weights.
    domain: tuple
    q: int
    e: str
    z: str = ""
    loss: F = F(0)
    rate: F = F(0)
    mixed: F = F(0)
    benchmark: str = "parent"

    def corners(self):
        return endpoints(self.e),endpoints("0" if self.z=="e" else self.z)

    def penalty(self,e,z):
        return self.loss+e*(self.rate+self.mixed*z)

    def reduction(self,e,z):
        return e if self.z=="e" else z


TESTS = {
    "highB": Test(PARENT,2,".02 .11","0 .12",mixed=F(9,4)),
    "highC": Test(PARENT,2,".11 .26","0 .12",mixed=F(9,4)),
    "low": Test(PARENT,2,"0 .02",".024",rate=F(".042")),
    "res": Test(PARENT,1,".0015 .046",rate=F(".1")),
    "sub1000": Test(PARENT,1,".001 .0015",rate=F(".0031")),
    "deep": Test(CHILD,2,"0",".031",loss=F(".0029"),benchmark="child"),
    "smallHigh": Test(SMALL,2,".02 .33","0 .125",mixed=F(9,4),benchmark="small"),
    "smallLow": Test(SMALL,2,"0 .02",".024",rate=F(".042"),benchmark="small"),
    "coarse": Test(SMALL,1,".005 .046",rate=F(".1"),benchmark="small"),
    "fine2": Test(SMALL,1,".0026 .005",rate=F(".011"),benchmark="small"),
    "bridge2": Test(BRIDGE,2,".02 .11","e",loss=F("-.004972"),
                    rate=F(".2894"),benchmark="bridge"),
}


def powers(key,lo,hi):
    """List of terms coefficient*(a*(1-t)+b*t)^4 in the benchmark."""
    x = lo,hi
    if key=="parent":
        s = 1-lo,1-hi
        t = lo-2*s[0],hi-2*s[1]
        u = s[0]-2*t[0],s[1]-2*t[1]
        return [(1,x),(2,s),(2,t),(1,u)]
    t = 1-2*lo,1-2*hi
    if key=="child":
        return [(2,x),(2,t)]
    if key=="small":
        u = lo-2*t[0],hi-2*t[1]
        return [(2,x),(2,t),(1,u)]
    if key=="bridge":
        return [(2,x),(1,t)]
    raise ValueError(("no such benchmark",key))
