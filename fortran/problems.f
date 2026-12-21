C  由 sympy 產生：各題精確解的各階導數 exact() 與強迫項 forc()  (題 1~4)
      SUBROUTINE exact(ip,x,ex)
      INTEGER ip
      REAL x,ex(4)
      IF (ip.eq.1) THEN
      ex(1) = x*exp(-x) + sin(2.0d0*x)
      ex(2) = -x*exp(-x) + 2*cos(2.0d0*x) + exp(-x)
      ENDIF
      IF (ip.eq.2) THEN
      ex(1) = x + exp(-x)*cos(x)
      ex(2) = 1 - exp(-x)*sin(x) - exp(-x)*cos(x)
      ex(3) = 2*exp(-x)*sin(x)
      ENDIF
      IF (ip.eq.3) THEN
      ex(1) = ((1.0d0/2.0d0)*x**3 - x**2 + 2*x + 1)*exp(-x)
      ex(2) = ((3.0d0/2.0d0)*x**2 - 2*x + 2)*exp(-x) - ((1.0d0/2.0d0)*x
     @ **3 - x**2 + 2*x + 1)*exp(-x)
      ex(3) = ((1.0d0/2.0d0)*x**3 - 4*x**2 + 9*x - 5)*exp(-x)
      ex(4) = (-1.0d0/2.0d0*x**3 + (11.0d0/2.0d0)*x**2 - 17*x + 14)*exp(
     @ -x)
      ENDIF
      IF (ip.eq.4) THEN
      ex(1) = 1 + exp(-x)*sin(2.0d0*x)
      ex(2) = -exp(-x)*sin(2.0d0*x) + 2*exp(-x)*cos(2.0d0*x)
      ex(3) = -(3*sin(2.0d0*x) + 4*cos(2.0d0*x))*exp(-x)
      ex(4) = (11*sin(2.0d0*x) - 2*cos(2.0d0*x))*exp(-x)
      ENDIF
      RETURN
      END

      REAL FUNCTION forc(ip,x)
      INTEGER ip
      REAL x
      forc=0.
      IF (ip.eq.1) THEN
      forc = (4*x + 2*exp(x)*cos(2.0d0*x) - 1)*exp(-x)
      ENDIF
      IF (ip.eq.2) THEN
      forc = (x*exp(2.0d0*x) - (x*exp(x) + cos(x))*(-exp(x) + sqrt(2.0d0
     @ )*sin(x + 0.78539816339744831d0)) + (2*sin(x) + 3*cos(x))*exp(x))
     @ *exp(-2.0d0*x)
      ENDIF
      IF (ip.eq.3) THEN
      forc = 0
      ENDIF
      IF (ip.eq.4) THEN
      forc = (-(exp(x) + sin(2.0d0*x))*(3*sin(2.0d0*x) + 4*cos(2.0d0*x
     @ )) + 6*(-sin(2.0d0*x) + 4*cos(2.0d0*x))*exp(x) + exp(2.0d0*x))*
     @ exp(-2.0d0*x)
      ENDIF
      RETURN
      END
