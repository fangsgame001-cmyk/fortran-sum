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
