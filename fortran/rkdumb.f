      SUBROUTINE rkdumb(vstart,nvar,x1,x2,nstep,derivs)
C  用固定步長的 rk4 從 x1 積分到 x2，共 nstep 步 (最多 199 步)，
C  每一步的 x 與全部狀態存在 COMMON /path/ 的 xx(k)、y(i,k)。
      INTEGER nvar,nstep,NMAX,NSTPMX
      PARAMETER (NMAX=50,NSTPMX=200)
      REAL vstart(nvar),x1,x2
      REAL xx(NSTPMX),y(NMAX,NSTPMX)
      COMMON /path/ xx,y
      INTEGER i,k
      REAL h,x,v(NMAX),dv(NMAX)
      EXTERNAL derivs
      DO 10 i=1,nvar
        v(i)=vstart(i)
        y(i,1)=v(i)
10    CONTINUE
      xx(1)=x1
      h=(x2-x1)/nstep
      x=x1
      DO 30 k=1,nstep
        CALL derivs(x,v,dv)
        CALL rk4(v,dv,nvar,x,h,v,derivs)
        x=x1+k*h
        xx(k+1)=x
        DO 20 i=1,nvar
          y(i,k+1)=v(i)
20      CONTINUE
30    CONTINUE
      RETURN
      END
