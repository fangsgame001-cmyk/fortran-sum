      SUBROUTINE gaussj(a,n,np,b,m,mp)
C  Gauss-Jordan 消去法（全主元）。
C  a(np,np) 的前 n x n 就地變成反矩陣；
C  b(np,mp) 的前 n x m 就地變成 A x = b 的解。
C  COMMON /gjopt/ iprint = 1 時，印出每一步選到的主元。
      INTEGER n,np,m,mp
      REAL a(np,np),b(np,mp)
      INTEGER NMAX
      PARAMETER (NMAX=50)
      INTEGER used(NMAX),rowp(NMAX),colp(NMAX)
      INTEGER step,i,j,l,r,c,iprint
      REAL amax,piv,fac,tmp
      COMMON /gjopt/ iprint
      DO 10 j=1,n
        used(j)=0
10    CONTINUE
      DO 100 step=1,n
C       (1) 在尚未用過的列、行中找絕對值最大的元素
        amax=-1.
        r=0
        c=0
        DO 30 i=1,n
          IF (used(i).eq.1) GOTO 30
          DO 20 j=1,n
            IF (used(j).eq.1) GOTO 20
            IF (ABS(a(i,j)).ge.amax) THEN
              amax=ABS(a(i,j))
              r=i
              c=j
            ENDIF
20        CONTINUE
30      CONTINUE
        used(c)=1
C       (2) 換列，使主元落在對角線 (c,c)
        IF (r.ne.c) THEN
          DO 40 l=1,n
            tmp=a(r,l)
            a(r,l)=a(c,l)
            a(c,l)=tmp
40        CONTINUE
          DO 50 l=1,m
            tmp=b(r,l)
            b(r,l)=b(c,l)
            b(c,l)=tmp
50        CONTINUE
        ENDIF
        rowp(step)=r
        colp(step)=c
        piv=a(c,c)
        IF (iprint.eq.1) WRITE(*,'(A,I1,A,I1,A,I1,A,F12.8)')
     *       'step ',step,': pivot at (row ',r,', col ',c,
     *       ') value = ',piv
        IF (piv.eq.0.) STOP 'gaussj: singular matrix'
C       (3) 主元列除以主元
        a(c,c)=1.
        DO 60 l=1,n
          a(c,l)=a(c,l)/piv
60      CONTINUE
        DO 70 l=1,m
          b(c,l)=b(c,l)/piv
70      CONTINUE
C       (4) 其餘各列在第 c 行消成 0
        DO 95 i=1,n
          IF (i.eq.c) GOTO 95
          fac=a(i,c)
          a(i,c)=0.
          DO 80 l=1,n
            a(i,l)=a(i,l)-fac*a(c,l)
80        CONTINUE
          DO 90 l=1,m
            b(i,l)=b(i,l)-fac*b(c,l)
90        CONTINUE
95      CONTINUE
100   CONTINUE
C     (5) 依序反向還原因換列造成的行交換
      DO 130 step=n,1,-1
        IF (rowp(step).ne.colp(step)) THEN
          DO 120 l=1,n
            tmp=a(l,rowp(step))
            a(l,rowp(step))=a(l,colp(step))
            a(l,colp(step))=tmp
120       CONTINUE
        ENDIF
130   CONTINUE
      RETURN
      END
