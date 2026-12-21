! 第一題示範：用 gaussj 解 A x = b 並求 A 的反矩陣（單精度 REAL）
program main
  implicit none
  integer, parameter :: n = 4
  real :: a(n,n), ainv(n,n), b(n,1), rhs(n)
  integer :: i, iprint
  common /gjopt/ iprint

  iprint = 0                      ! 不印主元選取過程
  a(1,:) = [ 0.0,  2.0,  1.0, -1.0 ]
  a(2,:) = [ 3.0,  1.0,  2.0,  0.0 ]
  a(3,:) = [ 1.0, -1.0,  4.0,  2.0 ]
  a(4,:) = [ 2.0,  0.0, -1.0,  5.0 ]
  rhs    = [ 1.0, 2.0, 3.0, 4.0 ]

  ainv = a
  b(:,1) = rhs
  call gaussj(ainv, n, n, b, 1, 1)   ! ainv 變成反矩陣，b 變成解 x

  print *, 'Solution x:'
  do i = 1, n
     print *, b(i,1)
  end do
  print *, 'Inverse of A:'
  do i = 1, n
     print *, ainv(i,:)
  end do
end program main
