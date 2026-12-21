! 第一題：以 Gauss-Jordan 消去法 (gaussj, 全主元) 求 4x4 矩陣的反矩陣並驗算
program gaussj_inverse
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  integer, parameter :: n = 4
  real(dp) :: a(n,n), ainv(n,n), b(n,1), rhs(n), x(n)
  real(dp) :: prod1(n,n), prod2(n,n), id(n,n)
  integer :: i

  ! 原矩陣 A (a11 = 0，必須靠主元選取才能算)
  a = reshape([ 0.0_dp, 3.0_dp, 1.0_dp, 2.0_dp, &
                2.0_dp, 1.0_dp,-1.0_dp, 0.0_dp, &
                1.0_dp, 2.0_dp, 4.0_dp,-1.0_dp, &
               -1.0_dp, 0.0_dp, 2.0_dp, 5.0_dp ], [n,n])
  rhs = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp]      ! 另外解 A x = rhs 當額外驗算

  id = 0.0_dp
  do i = 1, n
     id(i,i) = 1.0_dp
  end do

  print '(a)', '=== 原矩陣 A ==='
  call show(a)

  ainv = a                    ! gaussj 會就地改寫，所以先複製
  b(:,1) = rhs
  print '(a)', '=== gaussj 主元選取過程 ==='
  call gaussj(ainv, n, b, 1)
  x = b(:,1)

  print '(a)', '=== 反矩陣 A^-1 ==='
  call show(ainv)

  prod1 = matmul(a, ainv)
  prod2 = matmul(ainv, a)
  print '(a)', '=== 驗算 1：A * A^-1 ==='
  call show(prod1)
  print '(a)', '=== 驗算 2：A^-1 * A ==='
  call show(prod2)
  print '(a,es12.4)', 'max|A*Ainv - I| = ', maxval(abs(prod1 - id))
  print '(a,es12.4)', 'max|Ainv*A - I| = ', maxval(abs(prod2 - id))
  print '(a,4f12.8)', '解 x (A x = b, b=[1,2,3,4]) = ', x
  print '(a,es12.4)', 'max|A x - b|    = ', maxval(abs(matmul(a, x) - rhs))
  print '(a,f14.8)',  'det(A) (獨立算法) = ', det4(a)
  print '(a,f14.8)',  'det(A)*det(Ainv) = ', det4(a)*det4(ainv)

contains

  subroutine show(m)
    real(dp), intent(in) :: m(:,:)
    integer :: r
    do r = 1, size(m,1)
       print '(4f16.10)', m(r,:)
    end do
  end subroutine show

  ! 獨立的行列式算法：部分主元高斯消去
  function det4(m) result(d)
    real(dp), intent(in) :: m(n,n)
    real(dp) :: d, w(n,n), f, tmp(n)
    integer :: k, r, p
    w = m
    d = 1.0_dp
    do k = 1, n
       p = k - 1 + maxloc(abs(w(k:n,k)), 1)
       if (p /= k) then
          tmp = w(k,:); w(k,:) = w(p,:); w(p,:) = tmp
          d = -d
       end if
       d = d * w(k,k)
       do r = k+1, n
          f = w(r,k) / w(k,k)
          w(r,:) = w(r,:) - f * w(k,:)
       end do
    end do
  end function det4

  ! Gauss-Jordan 消去法（全主元），a 就地變成反矩陣，b 就地變成解
  subroutine gaussj(a, n, b, m)
    integer, intent(in) :: n, m
    real(dp), intent(inout) :: a(n,n), b(n,m)
    integer :: ipiv(n), indxr(n), indxc(n)
    integer :: i, j, k, l, ll, irow, icol
    real(dp) :: big, dum, pivinv, tmp(n)

    ipiv = 0
    irow = 1; icol = 1
    do i = 1, n
       big = 0.0_dp
       do j = 1, n                          ! 在尚未用過的行列中找絕對值最大者
          if (ipiv(j) /= 1) then
             do k = 1, n
                if (ipiv(k) == 0) then
                   if (abs(a(j,k)) >= big) then
                      big = abs(a(j,k)); irow = j; icol = k
                   end if
                end if
             end do
          end if
       end do
       ipiv(icol) = ipiv(icol) + 1
       if (irow /= icol) then               ! 換列，使主元落在對角線
          tmp = a(irow,:); a(irow,:) = a(icol,:); a(icol,:) = tmp
          do l = 1, m
             dum = b(irow,l); b(irow,l) = b(icol,l); b(icol,l) = dum
          end do
       end if
       indxr(i) = irow; indxc(i) = icol
       print '(a,i1,a,i1,a,i1,a,f12.8)', '步驟 ', i, ': 主元位置 (列 ', irow, ', 行 ', icol, '), 主元值 = ', a(icol,icol)
       if (a(icol,icol) == 0.0_dp) stop 'gaussj: 奇異矩陣'
       pivinv = 1.0_dp / a(icol,icol)
       a(icol,icol) = 1.0_dp
       a(icol,:) = a(icol,:) * pivinv        ! 主元列除以主元
       b(icol,:) = b(icol,:) * pivinv
       do ll = 1, n                          ! 其餘各列消去該行
          if (ll /= icol) then
             dum = a(ll,icol)
             a(ll,icol) = 0.0_dp
             a(ll,:) = a(ll,:) - a(icol,:) * dum
             b(ll,:) = b(ll,:) - b(icol,:) * dum
          end if
       end do
    end do
    do l = n, 1, -1                          ! 還原因換列造成的行交換
       if (indxr(l) /= indxc(l)) then
          do k = 1, n
             dum = a(k,indxr(l)); a(k,indxr(l)) = a(k,indxc(l)); a(k,indxc(l)) = dum
          end do
       end if
    end do
  end subroutine gaussj

end program gaussj_inverse
