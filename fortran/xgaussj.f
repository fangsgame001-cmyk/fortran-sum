C  第一題：以 gaussj 求 4x4 反矩陣並驗算
C  需連結 gaussj.f
      PROGRAM xgaussj
      INTEGER n,np,mp,i,j,k
      PARAMETER (n=4,np=4,mp=1)
      REAL a(np,np),ai(np,np),b(np,mp),p1(np,np),p2(np,np)
      REAL rhs(np),s,r1,r2,r3,r4,d1,d2,det4
      INTEGER iprint
      COMMON /gjopt/ iprint
      DATA rhs /1.,2.,3.,4./
      a(1,1)=0.
      a(1,2)=2.
      a(1,3)=1.
      a(1,4)=-1.
      a(2,1)=3.
      a(2,2)=1.
      a(2,3)=2.
      a(2,4)=0.
      a(3,1)=1.
      a(3,2)=-1.
      a(3,3)=4.
      a(3,4)=2.
      a(4,1)=2.
      a(4,2)=0.
      a(4,3)=-1.
      a(4,4)=5.
      WRITE(*,'(A)') '=== A ==='
      WRITE(*,'(4F16.10)') ((a(i,j),j=1,n),i=1,n)
      DO 12 i=1,n
        DO 11 j=1,n
          ai(i,j)=a(i,j)
11      CONTINUE
        b(i,1)=rhs(i)
12    CONTINUE
      iprint=1
      WRITE(*,'(A)') '=== gaussj pivots ==='
      CALL gaussj(ai,n,np,b,1,mp)
      WRITE(*,'(A)') '=== inverse (gaussj) ==='
      WRITE(*,'(4F16.10)') ((ai(i,j),j=1,n),i=1,n)
      DO 23 i=1,n
        DO 22 j=1,n
          s=0.
          r1=0.
          DO 21 k=1,n
            s=s+a(i,k)*ai(k,j)
            r1=r1+ai(i,k)*a(k,j)
21        CONTINUE
          p1(i,j)=s
          p2(i,j)=r1
22      CONTINUE
23    CONTINUE
      WRITE(*,'(A)') '=== A * Ainv ==='
      WRITE(*,'(4F16.10)') ((p1(i,j),j=1,n),i=1,n)
      WRITE(*,'(A)') '=== Ainv * A ==='
      WRITE(*,'(4F16.10)') ((p2(i,j),j=1,n),i=1,n)
      r1=0.
      r2=0.
      DO 32 i=1,n
        DO 31 j=1,n
          s=0.
          IF (i.eq.j) s=1.
          r1=MAX(r1,ABS(p1(i,j)-s))
          r2=MAX(r2,ABS(p2(i,j)-s))
31      CONTINUE
32    CONTINUE
      r3=0.
      DO 34 i=1,n
        s=-rhs(i)
        DO 33 k=1,n
          s=s+a(i,k)*b(k,1)
33      CONTINUE
        r3=MAX(r3,ABS(s))
34    CONTINUE
      WRITE(*,'(A,ES11.3)') 'max|A*Ainv - I| = ',r1
      WRITE(*,'(A,ES11.3)') 'max|Ainv*A - I| = ',r2
      WRITE(*,'(A,4F14.8)') 'x (A x=b, b=[1,2,3,4]) = ',(b(i,1),i=1,n)
      WRITE(*,'(A,ES11.3)') 'max|A x - b|    = ',r3
      d1=det4(a)
      d2=det4(ai)
      WRITE(*,'(A,F14.8)') 'det(A)          = ',d1
      WRITE(*,'(A,F14.8)') 'det(A)*det(Ainv)= ',d1*d2
      END

      REAL FUNCTION det4(m)
C  獨立的行列式算法：部分主元高斯消去
      REAL m(4,4),w(4,4),f,t
      INTEGER i,j,k,p
      DO 12 i=1,4
        DO 11 j=1,4
          w(i,j)=m(i,j)
11      CONTINUE
12    CONTINUE
      det4=1.
      DO 25 k=1,4
        p=k
        DO 21 i=k+1,4
          IF (ABS(w(i,k)).gt.ABS(w(p,k))) p=i
21      CONTINUE
        IF (p.ne.k) THEN
          DO 22 j=1,4
            t=w(k,j)
            w(k,j)=w(p,j)
            w(p,j)=t
22        CONTINUE
          det4=-det4
        ENDIF
        det4=det4*w(k,k)
        DO 24 i=k+1,4
          f=w(i,k)/w(k,k)
          DO 23 j=1,4
            w(i,j)=w(i,j)-f*w(k,j)
23        CONTINUE
24      CONTINUE
25    CONTINUE
      RETURN
      END
