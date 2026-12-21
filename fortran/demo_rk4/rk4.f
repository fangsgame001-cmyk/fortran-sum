C  第二題示範：x, rk4, exact, error 對照表（單精度 REAL）
C  四道題各積分 10 步，列出 y 的 RK4 值、精確值與誤差
      PROGRAM rk4tab
      INTEGER ip,m,k,nstep,nord(4),jp
      REAL tend(4),h,x,y(4),dydx(4),ex(4)
      COMMON /prob/ jp
      EXTERNAL derivs
      DATA nord /2,3,4,4/, tend /3.,3.,4.,3./
      nstep=10
      DO 30 ip=1,4
        jp=ip
        m=nord(ip)
        h=tend(ip)/nstep
        CALL exact(jp,0.,y)
        WRITE(*,'(/,A,I1,A,I1,A)') 'Problem ',ip,'  (order ',m,')'
        WRITE(*,'(A8,3A12)') 'x','rk4','exact','error'
        DO 20 k=0,nstep
          x=k*h
          CALL exact(jp,x,ex)
          WRITE(*,'(F8.3,2F12.6,E12.3)') x,y(1),ex(1),ABS(y(1)-ex(1))
          CALL derivs(x,y,dydx)
          CALL rk4(y,dydx,m,x,h,y,derivs)
20      CONTINUE
30    CONTINUE
      END

      SUBROUTINE derivs(x,y,dydx)
      REAL x,y(*),dydx(*),f,forc
      INTEGER jp
      COMMON /prob/ jp
      f=forc(jp,x)
      IF (jp.eq.1) THEN
        dydx(1)=y(2)
        dydx(2)=f-y(2)-4.*y(1)
      ELSEIF (jp.eq.2) THEN
        dydx(1)=y(2)
        dydx(2)=y(3)
        dydx(3)=f-y(1)*y(2)-2.*y(3)-y(1)
      ELSEIF (jp.eq.3) THEN
        dydx(1)=y(2)
        dydx(2)=y(3)
        dydx(3)=y(4)
        dydx(4)=-4.*y(4)-6.*y(3)-4.*y(2)-y(1)
      ELSE
        dydx(1)=y(2)
        dydx(2)=y(3)
        dydx(3)=y(4)
        dydx(4)=f-y(1)*y(3)-y(1)
      ENDIF
      RETURN
      END

      SUBROUTINE rk4(y,dydx,n,x,h,yout,derivs)
C  經典四階 Runge-Kutta：由 (x,y) 前進一步 h，結果放在 yout。
C  dydx 是 x 處已算好的導數 (即 k1)。yout 可以和 y 是同一個陣列。
      INTEGER n,i
      REAL y(n),dydx(n),yout(n),x,h,hh
      REAL yt(50),k2(50),k3(50),k4(50)
      EXTERNAL derivs
      hh=0.5*h
      DO 10 i=1,n
        yt(i)=y(i)+hh*dydx(i)
10    CONTINUE
      CALL derivs(x+hh,yt,k2)
      DO 20 i=1,n
        yt(i)=y(i)+hh*k2(i)
20    CONTINUE
      CALL derivs(x+hh,yt,k3)
      DO 30 i=1,n
        yt(i)=y(i)+h*k3(i)
30    CONTINUE
      CALL derivs(x+h,yt,k4)
      DO 40 i=1,n
        yout(i)=y(i)+h/6.*(dydx(i)+2.*k2(i)+2.*k3(i)+k4(i))
40    CONTINUE
      RETURN
      END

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
