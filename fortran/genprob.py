import sympy as sp
x=sp.symbols('x')
d=lambda y,k: sp.diff(y,x,k)
P=[(2,x*sp.exp(-x)+sp.sin(2*x),lambda y:d(y,2)+d(y,1)+4*y),
   (3,sp.exp(-x)*sp.cos(x)+x,lambda y:d(y,3)+y*d(y,1)+2*d(y,2)+y),
   (4,sp.exp(-x)*(1+2*x-x**2+x**3/2),lambda y:d(y,4)+4*d(y,3)+6*d(y,2)+4*d(y,1)+y),
   (4,1+sp.exp(-x)*sp.sin(2*x),lambda y:d(y,4)+y*d(y,2)+y)]
L=["C  由 sympy 產生：各題精確解的各階導數 exact() 與強迫項 forc()  (題 1~4)",
   "      SUBROUTINE exact(ip,x,ex)","      INTEGER ip","      REAL x,ex(4)"]
for i,(m,y,lhs) in enumerate(P,1):
    L.append(f"      IF (ip.eq.{i}) THEN")
    for k in range(m):
        s=sp.fcode(d(y,k),assign_to=f"ex({k+1})",source_format='fixed',standard=77)
        L+= s.split("\n")
    L.append("      ENDIF")
L+=["      RETURN","      END","","      REAL FUNCTION forc(ip,x)","      INTEGER ip","      REAL x","      forc=0."]
for i,(m,y,lhs) in enumerate(P,1):
    f=sp.simplify(lhs(y))
    s=sp.fcode(f,assign_to="forc",source_format='fixed',standard=77)
    L.append(f"      IF (ip.eq.{i}) THEN")
    L+=s.split("\n")
    L.append("      ENDIF")
L+=["      RETURN","      END"]
open('problems.f','w').write("\n".join(L)+"\n")
