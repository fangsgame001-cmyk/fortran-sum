C  第二題：以 Numerical Recipes 的 rk4 / rkdumb 求解二、三、四階 ODE 並驗算
C  需連結 NR 的 rk4.f、rkdumb.f，以及 problems.f (精確解與強迫項)
      PROGRAM xrk4
      INTEGER NMAX,NSTPMX
      PARAMETER (NMAX=50,NSTPMX=200)
      INTEGER ip,m,nb,n,kk,i,jp,nord(4),nbase(4)
      REAL tend(4),T,h,u0(4),ex(4),vk(4),dv(4),tmp(4)
      REAL k1(4),k2(4),k3(4),k4(4),u1(4),un(4,0:5),e(0:5)
      REAL xx(NSTPMX),y(NMAX,NSTPMX),err,rich,ord,res,fa(4),fb(4)
      CHARACTER*30 nm(4)
      COMMON /path/ xx,y
      COMMON /prob/ jp
      EXTERNAL derivs
      DATA nord /2,3,4,4/, nbase /15,15,20,15/, tend /3.,3.,4.,3./
      DATA nm /'Q1 2nd order','Q2 3rd order nonlinear',
     *         'Q3 4th order repeated root','Q4 4th order nonlinear'/
      DO 90 ip=1,4
        jp=ip
        m=nord(ip)
        nb=nbase(ip)
        T=tend(ip)
        CALL exact(jp,0.,u0)
        WRITE(*,'(/,A)') '=========================================='
        WRITE(*,'(A,I1,A,A,A,F4.1)') 'Problem ',ip,'  ',nm(ip),
     *       '   T = ',T
        WRITE(*,'(A,4F10.5)') 'initial values u0 = ',(u0(i),i=1,m)
C ---- (A) 第一步詳解 n=10
        h=T/10.
        CALL derivs(0.,u0,k1)
        DO 11 i=1,m
          tmp(i)=u0(i)+0.5*h*k1(i)
11      CONTINUE
        CALL derivs(0.5*h,tmp,k2)
        DO 12 i=1,m
          tmp(i)=u0(i)+0.5*h*k2(i)
12      CONTINUE
        CALL derivs(0.5*h,tmp,k3)
        DO 13 i=1,m
          tmp(i)=u0(i)+h*k3(i)
13      CONTINUE
        CALL derivs(h,tmp,k4)
        DO 14 i=1,m
          u1(i)=u0(i)+h/6.*(k1(i)+2.*k2(i)+2.*k3(i)+k4(i))
14      CONTINUE
        CALL derivs(0.,u0,dv)
        CALL rk4(u0,dv,m,0.,h,vk,derivs)
        CALL exact(jp,h,ex)
        WRITE(*,'(/,A,F7.4)') '-- first step, h = ',h
        WRITE(*,'(A12,4F16.8)') 'k1',(k1(i),i=1,m)
        WRITE(*,'(A12,4F16.8)') 'k2',(k2(i),i=1,m)
        WRITE(*,'(A12,4F16.8)') 'k3',(k3(i),i=1,m)
        WRITE(*,'(A12,4F16.8)') 'k4',(k4(i),i=1,m)
        WRITE(*,'(A12,4F16.8)') 'u1',(u1(i),i=1,m)
        WRITE(*,'(A12,4F16.8)') 'exact u(h)',(ex(i),i=1,m)
        err=0.
        DO 15 i=1,m
          err=MAX(err,ABS(u1(i)-vk(i)))
15      CONTINUE
        WRITE(*,'(A,ES10.2)') 'max|my u1 - NR rk4 u1| = ',err
C ---- (B) rkdumb 逐步表 n=10
        CALL rkdumb(u0,m,0.,T,10,derivs)
        WRITE(*,*)
        WRITE(*,'(A)') '-- rkdumb, 10 steps: i t RK4y exact |err|'
        DO 21 i=1,11
          CALL exact(jp,xx(i),ex)
          WRITE(*,'(I4,F10.4,2F16.8,ES12.3)') i-1,xx(i),y(1,i),ex(1),
     *         ABS(y(1,i)-ex(1))
21      CONTINUE
C ---- (C) 步長減半收斂實驗
        DO 31 kk=0,5
          n=nb*2**kk
          CALL integ(m,0.,T,n,u0,tmp)
          DO 32 i=1,m
            un(i,kk)=tmp(i)
32        CONTINUE
          CALL exact(jp,T,ex)
          e(kk)=0.
          DO 33 i=1,m
            e(kk)=MAX(e(kk),ABS(un(i,kk)-ex(i)))
33        CONTINUE
31      CONTINUE
        WRITE(*,*)
        WRITE(*,'(A)') '-- convergence (max err over all components)'
        WRITE(*,'(A)') '     n        h          y(T)           max err'
     *       //'     order    Richardson est.'
        DO 34 kk=0,4
          n=nb*2**kk
          IF (kk.eq.0) THEN
            ord=0.
          ELSE
            ord=LOG(e(kk-1)/e(kk))/LOG(2.)
          ENDIF
          rich=0.
          DO 35 i=1,m
            rich=MAX(rich,ABS(un(i,kk+1)-un(i,kk))/15.)
35        CONTINUE
          WRITE(*,'(I6,F10.5,F16.10,ES12.3,F9.2,ES14.3)') n,T/n,
     *         un(1,kk),e(kk),ord,rich
34      CONTINUE
C ---- (D) 答案與殘差
        CALL exact(jp,T,ex)
        CALL derivs(T,ex,fa)
        DO 41 i=1,m
          tmp(i)=un(i,4)
41      CONTINUE
        CALL derivs(T,tmp,fb)
        res=0.
        DO 42 i=1,m
          res=MAX(res,ABS(fa(i)-fb(i)))
42      CONTINUE
        WRITE(*,'(/,A,F16.10)') 'ANSWER  y(T) RK4 (n=16*nb) = ',un(1,4)
        WRITE(*,'(A,F16.10)')   '        y(T) exact         = ',ex(1)
        WRITE(*,'(A,ES10.3)')   '        max error          = ',e(4)
        WRITE(*,'(A,ES10.3)')   '        residual |F(u)-F(ex)| = ',res
90    CONTINUE
      END

      SUBROUTINE integ(m,x1,x2,n,v0,vout)
C  以 NR 的 rk4 連續推進 n 步
      INTEGER m,n,i,k
      REAL x1,x2,v0(m),vout(m),v(4),dv(4),h,x
      EXTERNAL derivs
      DO 11 i=1,m
        v(i)=v0(i)
11    CONTINUE
      h=(x2-x1)/n
      x=x1
      DO 13 k=1,n
        CALL derivs(x,v,dv)
        CALL rk4(v,dv,m,x,h,v,derivs)
        x=x1+k*h
13    CONTINUE
      DO 14 i=1,m
        vout(i)=v(i)
14    CONTINUE
      RETURN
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
