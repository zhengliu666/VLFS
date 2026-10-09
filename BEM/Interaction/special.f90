
function envj ( n, x )

!*****************************************************************************80
!
!! ENVJ is a utility function used by MSTA1 and MSTA2.
!
!  Discussion:
!
!    ENVJ estimates -log(Jn(x)) from the estimate
!    Jn(x) approx 1/sqrt(2*pi*n) * ( e*x/(2*n))^n
!
!  Licensing:
!
!    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
!    they give permission to incorporate this routine into a user program 
!    provided that the copyright is acknowledged.
!
!  Modified:
!
!    14 January 2016
!
!  Author:
!
!    Shanjie Zhang, Jianming Jin
!    Modifications suggested by Vincent Lafage, 11 January 2016.
!
!  Reference:
!
!    Shanjie Zhang, Jianming Jin,
!    Computation of Special Functions,
!    Wiley, 1996,
!    ISBN: 0-471-11963-6,
!    LC: QA351.C45.
!
!  Parameters:
!
!    Input, integer  N, the order of the Bessel function.
!
!    Input, real  X, the absolute value of the argument.
!
!    Output, real  ENVJ, the value.
!
  implicit none

  real  envj
  real  logten
  integer  n
  real  n_r8
  real  r8_gamma_log
  real  x
!
!  Original code
!
  if ( .true. ) then

    envj = 0.5E+00 * log10 ( 6.28E+00 * n ) &
      - n * log10 ( 1.36E+00 * x / n )
!
!  Modification suggested by Vincent Lafage.
!
  else

    n_r8 = real ( n )
    logten = log ( 10.0E+00 )
    !envj = r8_gamma_log ( n_r8 + 1.0E+00 ) / logten - n_r8 * log10 ( x )
    envj = log ( n_r8 + 1.0E+00 ) / logten - n_r8 * log10 ( x )

  end if

  return
end function


function msta1 ( x, mp )

!*****************************************************************************80
!
!! MSTA1 determines a backward recurrence starting point for Jn(x).
!
!  Discussion:
!
!    This procedure determines the starting point for backward  
!    recurrence such that the magnitude of    
!    Jn(x) at that point is about 10^(-MP).
!
!  Licensing:
!
!    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
!    they give permission to incorporate this routine into a user program 
!    provided that the copyright is acknowledged.
!
!  Modified:
!
!    08 July 2012
!
!  Author:
!
!    Shanjie Zhang, Jianming Jin
!
!  Reference:
!
!    Shanjie Zhang, Jianming Jin,
!    Computation of Special Functions,
!    Wiley, 1996,
!    ISBN: 0-471-11963-6,
!    LC: QA351.C45.
!
!  Parameters:
!
!    Input, real  X, the argument.
!
!    Input, integer  MP, the negative logarithm of the 
!    desired magnitude.
!
!    Output, integer  MSTA1, the starting point.
!
  implicit none

  real  a0
  real  envj
  real  f
  real  f0
  real  f1
  integer  it
  integer  mp
  integer  msta1
  integer  n0
  integer  n1
  integer  nn
  real  x

  a0 = abs ( x )
  n0 = int ( 1.1E+00 * a0 ) + 1
  f0 = envj ( n0, a0 ) - mp
  n1 = n0 + 5
  f1 = envj ( n1, a0 ) - mp
  do it = 1, 20       
    nn = n1 - ( n1 - n0 ) / ( 1.0E+00 - f0 / f1 )                  
    f = envj ( nn, a0 ) - mp
    if ( abs ( nn - n1 ) < 1 ) then
      exit
    end if
    n0 = n1
    f0 = f1
    n1 = nn
    f1 = f
  end do

  msta1 = nn

  return
end function

subroutine ch12n ( n, z, nm, chf1, chd1, chf2, chd2 )

!*****************************************************************************80
!
!! CH12N computes Hankel functions of first and second kinds, complex argument.
!
!  Discussion:
!
!    Both the Hankel functions and their derivatives are computed.
!
!  Licensing:
!
!    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
!    they give permission to incorporate this routine into a user program 
!    provided that the copyright is acknowledged.
!
!  Modified:
!
!    26 July 2012
!
!  Author:
!
!    Shanjie Zhang, Jianming Jin
!
!  Reference:
!
!    Shanjie Zhang, Jianming Jin,
!    Computation of Special Functions,
!    Wiley, 1996,
!    ISBN: 0-471-11963-6,
!    LC: QA351.C45.
! 
!  Parameters:
!
!    Input, integer  N, the order of the functions.
!
!    Input, complex  Z, the argument.
!
!    Output, integer  NM, the highest order computed.
!
!    Output, complex  CHF1(0:n), CHD1(0:n), CHF2(0:n), CHD2(0:n), 
!    the values of Hn(1)(z), Hn(1)'(z), Hn(2)(z), Hn(2)'(z).
!
  implicit none

  integer  n

  complex  cbi(0:250)
  complex  cbj(0:250)
  complex  cbk(0:250)
  complex  cby(0:250)
  complex  cdi(0:250)
  complex  cdj(0:250)
  complex  cdk(0:250)
  complex  cdy(0:250)
  complex  chd1(0:n)
  complex  chd2(0:n)
  complex  cf1
  complex  cfac
  complex  chf1(0:n)
  complex  chf2(0:n)
  complex  ci
  integer  k
  integer  nm
  real  pi
  complex  z
  complex  zi

  ci = cmplx ( 0.0E+00, 1.0E+00)
  pi = 3.141592653589793E+00

  if ( imag ( z ) < 0.0E+00 ) then

    call cjynb ( n, z, nm, cbj, cdj, cby, cdy )

    do k = 0, nm
      chf1(k) = cbj(k) + ci * cby(k)
      chd1(k) = cdj(k) + ci * cdy(k)
    end do

    zi = ci * z
    call ciknb ( n, zi, nm, cbi, cdi, cbk, cdk )
    cfac = -2.0E+00 / ( pi * ci )

    do k = 0, nm
      chf2(k) = cfac * cbk(k)
      chd2(k) = cfac * ci * cdk(k)
      cfac = cfac * ci
    end do

  else if ( 0.0E+00 < imag ( z ) ) then

    zi = - ci * z
    call ciknb ( n, zi, nm, cbi, cdi, cbk, cdk )
    cf1 = -ci
    cfac = 2.0E+00 / ( pi * ci )

    do k = 0, nm
      chf1(k) = cfac * cbk(k)
      chd1(k) = -cfac * ci * cdk(k)
      cfac = cfac * cf1
    end do

    call cjynb ( n, z, nm, cbj, cdj, cby, cdy )

    do k = 0, nm
      chf2(k) = cbj(k) - ci * cby(k)
      chd2(k) = cdj(k) - ci * cdy(k)
    end do

  else

    call cjynb ( n, z, nm, cbj, cdj, cby, cdy )

    do k = 0, nm
      chf1(k) = cbj(k) + ci * cby(k)
      chd1(k) = cdj(k) + ci * cdy(k)
      chf2(k) = cbj(k) - ci * cby(k)
      chd2(k) = cdj(k) - ci * cdy(k)
    end do

  end if

  return
end subroutine


subroutine cjk ( km, a )

!*****************************************************************************80
!
!! CJK: asymptotic expansion coefficients for Bessel functions of large order.
!
!  Licensing:
!
!    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
!    they give permission to incorporate this routine into a user program 
!    provided that the copyright is acknowledged.
!
!  Modified:
!
!    01 August 2012
!
!  Author:
!
!    Shanjie Zhang, Jianming Jin
!
!  Reference:
!
!    Shanjie Zhang, Jianming Jin,
!    Computation of Special Functions,
!    Wiley, 1996,
!    ISBN: 0-471-11963-6,
!    LC: QA351.C45.
!
!  Parameters:
!
!    Input, integer  KM, the maximum value of K.
!
!    Output, real  A(L), the value of Cj(k) where j and k are 
!    related to L by L = j+1+[k*(k+1)]/2; j,k = 0,1,...,Km.
!
  implicit none

  real  a(*)
  real  f
  real  f0
  real  g
  real  g0
  integer  j
  integer  k
  integer  km
  integer  l1
  integer  l2
  integer  l3
  integer  l4

  a(1) = 1.0E+00
  f0 = 1.0E+00
  g0 = 1.0E+00
  do k = 0, km - 1
    l1 = ( k + 1 ) * ( k + 2 ) / 2 + 1
    l2 = ( k + 1 ) * ( k + 2 ) / 2 + k + 2
    f = ( 0.5E+00 * k + 0.125E+00 / ( k + 1 ) ) * f0
    g = - ( 1.5E+00 * k + 0.625E+00 &
      / ( 3.0E+00 * ( k + 1.0E+00 ) ) ) * g0
    a(l1) = f
    a(l2) = g
    f0 = f
    g0 = g
  end do

  do k = 1, km - 1
    do j = 1, k
      l3 = k * ( k + 1 ) / 2 + j + 1
      l4 = ( k + 1 ) * ( k + 2 ) / 2 + j + 1
      a(l4) = ( j + 0.5E+00 * k + 0.125E+00 &
        / ( 2.0E+00 * j + k + 1.0E+00 ) ) * a(l3) &
        - ( j + 0.5E+00 * k - 1.0E+00 + 0.625E+00 &
        / ( 2.0E+00 * j + k + 1.0E+00 ) ) * a(l3-1)
    end do
  end do

  return
end subroutine

subroutine cjylv ( v, z, cbjv, cdjv, cbyv, cdyv )

!*****************************************************************************80
!
!! CJYLV: Bessel functions Jv(z), Yv(z) of complex argument and large order v.
!
!  Licensing:
!
!    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
!    they give permission to incorporate this routine into a user program 
!    provided that the copyright is acknowledged.
!
!  Modified:
!
!    25 July 2012
!
!  Author:
!
!    Shanjie Zhang, Jianming Jin
!
!  Reference:
!
!    Shanjie Zhang, Jianming Jin,
!    Computation of Special Functions,
!    Wiley, 1996,
!    ISBN: 0-471-11963-6,
!    LC: QA351.C45.
!
!  Parameters:
!
!    Input, real  V, the order of Jv(z) and Yv(z).
!
!    Input, complex  Z, the argument.
!
!    Output, complex  CBJV, CDJV, CBYV, CDYV, the values of Jv(z), 
!    Jv'(z), Yv(z), Yv'(z).
!
  implicit none

  real  a(91)
  complex  cbjv
  complex  cbyv
  complex  cdjv
  complex  cdyv
  complex  ceta
  complex  cf(12)
  complex  cfj
  complex  cfy
  complex  csj
  complex  csy
  complex  ct
  complex  ct2
  complex  cws
  integer  i
  integer  k
  integer  km
  integer  l
  integer  l0
  integer  lf
  real  pi
  real  v
  real  v0
  real  vr
  complex  z

  km = 12
  call cjk ( km, a )
  pi = 3.141592653589793E+00

  do l = 1, 0, -1

    v0 = v - l
    cws = sqrt ( 1.0E+00 - ( z / v0 ) * ( z / v0 ) )
    ceta = cws + log ( z / v0 / ( 1.0E+00 + cws ) )
    ct = 1.0E+00 / cws
    ct2 = ct * ct

    do k = 1, km
      l0 = k * ( k + 1 ) / 2 + 1
      lf = l0 + k
      cf(k) = a(lf)
      do i = lf - 1, l0, -1
        cf(k) = cf(k) * ct2 + a(i)
      end do
      cf(k) = cf(k) * ct ** k
    end do

    vr = 1.0E+00 / v0
    csj = cmplx ( 1.0E+00, 0.0E+00, kind = 8 )
    do k = 1, km
      csj = csj + cf(k) * vr ** k
    end do
    cbjv = sqrt ( ct / ( 2.0E+00 * pi * v0 ) ) * exp ( v0 * ceta ) * csj
    if ( l == 1 ) then
      cfj = cbjv
    end if
    csy = cmplx ( 1.0E+00, 0.0E+00, kind = 8 )
    do k = 1, km
      csy = csy + ( -1.0E+00 ) ** k * cf(k) * vr ** k
    end do
    cbyv = - sqrt ( 2.0E+00 * ct / ( pi * v0 ) ) * exp ( - v0 * ceta ) * csy
    if ( l == 1 ) then
      cfy = cbyv
    end if

  end do

  cdjv = - v / z * cbjv + cfj
  cdyv = - v / z * cbyv + cfy

  return
end subroutine



subroutine cjynb ( n, z, nm, cbj, cdj, cby, cdy )

!*****************************************************************************80
!
!! CJYNB: Bessel functions, derivatives, Jn(z) and Yn(z) of complex argument.
!
!  Licensing:
!
!    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
!    they give permission to incorporate this routine into a user program 
!    provided that the copyright is acknowledged.
!
!  Modified:
!
!    03 August 2012
!
!  Author:
!
!    Shanjie Zhang, Jianming Jin
!
!  Reference:
!
!    Shanjie Zhang, Jianming Jin,
!    Computation of Special Functions,
!    Wiley, 1996,
!    ISBN: 0-471-11963-6,
!    LC: QA351.C45.
! 
!  Parameters:
!
!    Input, integer  N, the order of Jn(z) and Yn(z).
!
!    Input, complex  Z, the argument of Jn(z) and Yn(z).
!
!    Output, integer  NM, the highest order computed.
!
!    Output, complex  CBJ(0:N), CDJ(0:N), CBY(0:N), CDY(0:N), 
!    the values of Jn(z), Jn'(z), Yn(z), Yn'(z).
!
  implicit none

  integer  n

  real , save, dimension ( 4 ) :: a = (/ &
    -0.7031250000000000E-01, 0.1121520996093750E+00, &
    -0.5725014209747314E+00, 0.6074042001273483E+01 /)
  real  a0
  real , save, dimension ( 4 ) :: a1 = (/ &
    0.1171875000000000E+00,-0.1441955566406250E+00, &
    0.6765925884246826E+00,-0.6883914268109947E+01 /)
  real , save, dimension ( 4 ) :: b = (/  &
    0.7324218750000000E-01,-0.2271080017089844E+00, &
    0.1727727502584457E+01,-0.2438052969955606E+02 /)
  real , save, dimension ( 4 ) :: b1 = (/ &
   -0.1025390625000000E+00,0.2775764465332031E+00, &
   -0.1993531733751297E+01,0.2724882731126854E+02 /)
  complex  cbj(0:n)
  complex  cbj0
  complex  cbj1
  complex  cbjk
  complex  cbs
  complex  cby(0:n)
  complex  cby0
  complex  cby1
  complex  cdj(0:n)
  complex  cdy(0:n)
  complex  ce
  complex  cf
  complex  cf1
  complex  cf2
  complex  cp0
  complex  cp1
  complex  cq0
  complex  cq1
  complex  cs0
  complex  csu
  complex  csv
  complex  ct1
  complex  ct2
  complex  cu
  complex  cyy
  real  el
  integer  k
  integer  m
  integer  msta1
  integer  msta2
  integer  nm
  real  pi
  real  r2p
  real  y0
  complex  z

  el = 0.5772156649015329E+00
  pi = 3.141592653589793E+00
  r2p = 0.63661977236758E+00
  y0 = abs ( imag ( z ) )
  a0 = abs ( z )
  nm = n

  if ( a0 < 1.0E-20 ) then
    do k = 0, n
      cbj(k) = cmplx ( 0.0E+00, 0.0E+00 )
      cdj(k) = cmplx ( 0.0E+00, 0.0E+00 )
      cby(k) = - cmplx ( 1.0E+30, 0.0E+00 )
      cdy(k) = cmplx ( 1.0E+30, 0.0E+00 )
    end do
    cbj(0) = cmplx ( 1.0E+00, 0.0E+00 )
    cdj(1) = cmplx ( 0.5E+00, 0.0E+00 )
    return
  end if

  if ( a0 <= 300.0E+00 .or. 80 < n ) then

    if ( n == 0 ) then
      nm = 1
    end if
    m = msta1 ( a0, 200 )
    if ( m < nm ) then
      nm = m
    else
      m = msta2 ( a0, nm, 15 )
    end if

    cbs = cmplx ( 0.0E+00, 0.0E+00 )
    csu = cmplx ( 0.0E+00, 0.0E+00 )
    csv = cmplx ( 0.0E+00, 0.0E+00 )
    cf2 = cmplx ( 0.0E+00, 0.0E+00 )
    cf1 = cmplx ( 1.0E-30, 0.0E+00 )

    do k = m, 0, -1
      cf = 2.0E+00 * ( k + 1.0E+00 ) / z * cf1 - cf2
      if ( k <= nm ) then
        cbj(k) = cf
      end if
      if ( k == 2 * int ( k / 2 ) .and. k .ne. 0 ) then
        if ( y0 <= 1.0E+00 ) then
          cbs = cbs + 2.0E+00 * cf
        else
          cbs = cbs + ( -1.0E+00 ) ** ( k / 2 ) * 2.0E+00 * cf
        end if
        csu = csu + ( -1.0E+00 ) ** ( k / 2 ) * cf / k
      else if ( 1 < k ) then
        csv = csv + ( -1.0E+00 ) ** ( k / 2 ) * k / ( k * k - 1.0E+00 ) * cf
      end if
      cf2 = cf1
      cf1 = cf
    end do

    if ( y0 <= 1.0E+00 ) then
      cs0 = cbs + cf
    else
      cs0 = ( cbs + cf ) / cos ( z )
    end if

    do k = 0, nm
      cbj(k) = cbj(k) / cs0
    end do

    ce = log ( z / 2.0E+00 ) + el
    cby(0) = r2p * ( ce * cbj(0) - 4.0E+00 * csu / cs0 )
    cby(1) = r2p * ( - cbj(0) / z + ( ce - 1.0E+00 ) * cbj(1) &
      - 4.0E+00 * csv / cs0 )

  else

    ct1 = z - 0.25E+00 * pi
    cp0 = cmplx ( 1.0E+00, 0.0E+00 )
    do k = 1, 4
      cp0 = cp0 + a(k) * z ** ( - 2 * k )
    end do
    cq0 = -0.125E+00 / z
    do k = 1, 4
      cq0 = cq0 + b(k) * z ** ( - 2 * k - 1 )
    end do
    cu = sqrt ( r2p / z )
    cbj0 = cu * ( cp0 * cos ( ct1 ) - cq0 * sin ( ct1 ) )
    cby0 = cu * ( cp0 * sin ( ct1 ) + cq0 * cos ( ct1 ) )
    cbj(0) = cbj0
    cby(0) = cby0
    ct2 = z - 0.75E+00 * pi
    cp1 = cmplx ( 1.0E+00, 0.0E+00 )
    do k = 1, 4
      cp1 = cp1 + a1(k) * z ** ( - 2 * k )
    end do
    cq1 = 0.375E+00 / z
    do k = 1, 4
      cq1 = cq1 + b1(k) * z ** ( - 2 * k - 1 )
    end do
    cbj1 = cu * ( cp1 * cos ( ct2 ) - cq1 * sin ( ct2 ) )
    cby1 = cu * ( cp1 * sin ( ct2 ) + cq1 * cos ( ct2 ) )
    cbj(1) = cbj1
    cby(1) = cby1
    do k = 2, nm
      cbjk = 2.0E+00 * ( k - 1.0E+00 ) / z * cbj1 - cbj0
      cbj(k) = cbjk
      cbj0 = cbj1
      cbj1 = cbjk
    end do
  end if

  cdj(0) = -cbj(1)
  do k = 1, nm
    cdj(k) = cbj(k-1) - k / z * cbj(k)
  end do

  if ( 1.0E+00 < abs ( cbj(0) ) ) then
    cby(1) = ( cbj(1) * cby(0) - 2.0E+00 / ( pi * z ) ) / cbj(0)
  end if

  do k = 2, nm
    if ( abs ( cbj(k-2) ) <= abs ( cbj(k-1) ) ) then
      cyy = ( cbj(k) * cby(k-1) - 2.0E+00 / ( pi * z ) ) / cbj(k-1)
    else
      cyy = ( cbj(k) * cby(k-2) - 4.0E+00 * ( k - 1.0E+00 ) &
        / ( pi * z * z ) ) / cbj(k-2)
    end if
    cby(k) = cyy
  end do

  cdy(0) = -cby(1)
  do k = 1, nm
    cdy(k) = cby(k-1) - k / z * cby(k)
  end do

  return
end subroutine


subroutine cjyva ( v, z, vm, cbj, cdj, cby, cdy )

!*****************************************************************************80
!
!! CJYVA: Bessel functions and derivatives, Jv(z) and Yv(z) of complex argument.
!
!  Licensing:
!
!    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
!    they give permission to incorporate this routine into a user program 
!    provided that the copyright is acknowledged.
!
!  Modified:
!
!    03 August 2012
!
!  Author:
!
!    Shanjie Zhang, Jianming Jin
!
!  Reference:
!
!    Shanjie Zhang, Jianming Jin,
!    Computation of Special Functions,
!    Wiley, 1996,
!    ISBN: 0-471-11963-6,
!    LC: QA351.C45.
!
!  Parameters:
!
!    Input, real  V, the order of Jv(z) and Yv(z).
!
!    Input, complex , the argument.
!
!    Output, real  VM, the highest order computed.
!
!    Output, real  CBJ(0:*), CDJ(0:*), CBY(0:*), CDY(0:*), 
!    the values of Jn+v0(z), Jn+v0'(z), Yn+v0(z), Yn+v0'(z).
!
  implicit none

  real  a0
  complex  ca
  complex  ca0
  complex  cb
  complex  cbj(0:*)
  complex  cby(0:*)
  complex  cck
  complex  cdj(0:*)
  complex  cdy(0:*)
  complex  cec
  complex  cf
  complex  cf0
  complex  cf1
  complex  cf2
  complex  cfac0
  complex  cfac1
  complex  cg0
  complex  cg1
  complex  ch0
  complex  ch1
  complex  ch2
  complex  ci
  complex  cju0
  complex  cju1
  complex  cjv0
  complex  cjv1
  complex  cjvl
  complex  cp11
  complex  cp12
  complex  cp21
  complex  cp22
  complex  cpz
  complex  cqz
  complex  cr
  complex  cr0
  complex  cr1
  complex  crp
  complex  crq
  complex  cs
  complex  cs0
  complex  cs1
  complex  csk
  complex  cyk
  complex  cyl1
  complex  cyl2
  complex  cylk
  complex  cyv0
  complex  cyv1
  real  ga
  real  gb
  integer  j
  integer  k
  integer  k0
  integer  l
  integer  lb
  integer  lb0
  integer  m
  integer  msta1
  integer  msta2
  integer  n
  real  pi
  real  pv0
  real  pv1
  real  rp2
  real  v
  real  v0
  real  vg
  real  vl
  real  vm
  real  vv
  real  w0
  real  w1
  real  wa
  real  ya0
  real  ya1
  real  yak
  complex  z
  complex  z1
  complex  z2
  complex  zk

  pi = 3.141592653589793E+00
  rp2 = 0.63661977236758E+00
  ci = cmplx ( 0.0E+00, 1.0E+00 )
  a0 = abs ( z )
  z1 = z
  z2 = z * z
  n = int ( v )
  v0 = v - n
  pv0 = pi * v0
  pv1 = pi * ( 1.0E+00 + v0 )

  if ( a0 < 1.0E-20 ) then

    do k = 0, n
      cbj(k) = cmplx ( 0.0E+00, 0.0E+00 )
      cdj(k) = cmplx ( 0.0E+00, 0.0E+00 )
      cby(k) = - cmplx ( 1.0E+30, 0.0E+00 )
      cdy(k) = cmplx ( 1.0E+30, 0.0E+00 )
    end do

    if ( v0 == 0.0E+00 ) then
      cbj(0) = cmplx ( 1.0E+00, 0.0E+00 )
      cdj(1) = cmplx ( 0.5E+00, 0.0E+00 )
    else
      cdj(0) = cmplx ( 1.0E+30, 0.0E+00 )
    end if

    vm = v                     
    return

  end if

  if ( real ( z ) < 0.0E+00 ) then
    z1 = -z
  end if

  if ( a0 <= 12.0E+00 ) then

    do l = 0, 1
      vl = v0 + l
      cjvl = cmplx ( 1.0E+00, 0.0E+00 )
      cr = cmplx ( 1.0E+00, 0.0E+00 )
      do k = 1, 40
        cr = -0.25E+00 * cr * z2 / ( k * ( k + vl ) )
        cjvl = cjvl + cr
        if ( abs ( cr ) < abs ( cjvl ) * 1.0E-15 ) then
          exit
        end if
      end do

      vg = 1.0E+00 + vl
      call gamma ( vg, ga )
      ca = ( 0.5E+00 * z1 ) ** vl / ga

      if ( l == 0 ) then
        cjv0 = cjvl * ca
      else
        cjv1 = cjvl * ca
      end if

    end do

  else

    if ( a0 < 35.0E+00 ) then
      k0 = 11
    else if ( a0 <50.0E+00 ) then
      k0 = 10
    else
      k0 = 8
    end if

    do j = 0, 1
      vv = 4.0E+00 * ( j + v0 ) * ( j + v0 )
      cpz = cmplx ( 1.0E+00, 0.0E+00 )
      crp = cmplx ( 1.0E+00, 0.0E+00 )
      do k = 1, k0
        crp = - 0.78125E-02 * crp &
          * ( vv - ( 4.0E+00 * k - 3.0E+00 ) ** 2 ) &
          * ( vv - ( 4.0E+00 * k - 1.0E+00 ) ** 2 )  &
          / ( k * ( 2.0E+00 * k - 1.0E+00 ) * z2 )
        cpz = cpz + crp
      end do
      cqz = cmplx ( 1.0E+00, 0.0E+00 )
      crq = cmplx ( 1.0E+00, 0.0E+00 )
      do k = 1, k0
        crq = -0.78125E-02 * crq &
          * ( vv - ( 4.0E+00 * k - 1.0E+00 ) ** 2 ) &
          * ( vv - ( 4.0E+00 * k + 1.0E+00 ) ** 2 ) &
          / ( k * ( 2.0E+00 * k + 1.0E+00 ) * z2 )
        cqz = cqz + crq
      end do
      cqz = 0.125E+00 * ( vv - 1.0E+00 ) * cqz / z1
      zk = z1 - ( 0.5E+00 * ( j + v0 ) + 0.25E+00 ) * pi
      ca0 = sqrt ( rp2 / z1 )
      cck = cos ( zk )
      csk = sin ( zk )
      if ( j == 0 ) then
        cjv0 = ca0 * ( cpz * cck - cqz * csk )
        cyv0 = ca0 * ( cpz * csk + cqz * cck )
      else if ( j == 1 ) then
        cjv1 = ca0 * ( cpz * cck - cqz * csk )
        cyv1 = ca0 * ( cpz * csk + cqz * cck )
      end if
    end do

  end if

  if ( a0 <= 12.0E+00 ) then

    if ( v0 .ne. 0.0E+00 ) then

      do l = 0, 1
        vl = v0 + l
        cjvl = cmplx ( 1.0E+00, 0.0E+00 )
        cr = cmplx ( 1.0E+00, 0.0E+00 )
        do k = 1, 40
          cr = -0.25E+00 * cr * z2 / ( k * ( k - vl ) )
          cjvl = cjvl + cr
          if ( abs ( cr ) < abs ( cjvl ) * 1.0E-15 ) then
            exit
          end if
        end do

        vg = 1.0E+00 - vl
        call gamma ( vg, gb )
        cb = ( 2.0E+00 / z1 ) ** vl / gb
        if ( l == 0 ) then
          cju0 = cjvl * cb
        else
          cju1 = cjvl * cb
        end if
      end do
      cyv0 = ( cjv0 * cos ( pv0 ) - cju0 ) / sin ( pv0 )
      cyv1 = ( cjv1 * cos ( pv1 ) - cju1 ) / sin ( pv1 )

    else

      cec = log ( z1 / 2.0E+00 ) + 0.5772156649015329E+00
      cs0 = cmplx ( 0.0E+00, 0.0E+00 )
      w0 = 0.0E+00
      cr0 = cmplx ( 1.0E+00, 0.0E+00 )
      do k = 1, 30
        w0 = w0 + 1.0E+00 / k
        cr0 = -0.25E+00 * cr0 / ( k * k ) * z2
        cs0 = cs0 + cr0 * w0
      end do
      cyv0 = rp2 * ( cec * cjv0 - cs0 )
      cs1 = cmplx ( 1.0E+00, 0.0E+00 )
      w1 = 0.0E+00
      cr1 = cmplx ( 1.0E+00, 0.0E+00 )
      do k = 1, 30
        w1 = w1 + 1.0E+00 / k
        cr1 = -0.25E+00 * cr1 / ( k * ( k + 1 ) ) * z2
        cs1 = cs1 + cr1 * ( 2.0E+00 * w1 + 1.0E+00 / ( k + 1.0E+00 ) )
      end do
      cyv1 = rp2 * ( cec * cjv1 - 1.0E+00 / z1 - 0.25E+00 * z1 * cs1 )

    end if

  end if

  if ( real ( z ) < 0.0E+00 ) then

    cfac0 = exp ( pv0 * ci )
    cfac1 = exp ( pv1 * ci )

    if ( imag ( z ) < 0.0E+00 ) then
      cyv0 = cfac0 * cyv0 - 2.0E+00 * ci * cos ( pv0 ) * cjv0
      cyv1 = cfac1 * cyv1 - 2.0E+00 * ci * cos ( pv1 ) * cjv1
      cjv0 = cjv0 / cfac0
      cjv1 = cjv1 / cfac1
    else if ( 0.0E+00 < imag ( z ) ) then
      cyv0 = cyv0 / cfac0 + 2.0E+00 * ci * cos ( pv0 ) * cjv0
      cyv1 = cyv1 / cfac1 + 2.0E+00 * ci * cos ( pv1 ) * cjv1
      cjv0 = cfac0 * cjv0
      cjv1 = cfac1 * cjv1
    end if

  end if

  cbj(0) = cjv0
  cbj(1) = cjv1

  if ( 2 <= n .and. n <= int ( 0.25E+00 * a0 ) ) then

    cf0 = cjv0
    cf1 = cjv1
    do k = 2, n
      cf = 2.0E+00 * ( k + v0 - 1.0E+00 ) / z * cf1 - cf0
      cbj(k) = cf
      cf0 = cf1
      cf1 = cf
    end do

  else if ( 2 <= n ) then

    m = msta1 ( a0, 200 )
    if ( m < n ) then
      n = m
    else
      m = msta2 ( a0, n, 15 )
    end if
    cf2 = cmplx ( 0.0E+00, 0.0E+00 )
    cf1 = cmplx ( 1.0E-30, 0.0E+00 )
    do k = m, 0, -1
      cf = 2.0E+00 * ( v0 + k + 1.0E+00 ) / z * cf1 - cf2
      if ( k <= n ) then
        cbj(k) = cf
      end if
      cf2 = cf1
      cf1 = cf
    end do
    if ( abs ( cjv1 ) < abs ( cjv0 ) ) then
      cs = cjv0 / cf
    else
      cs = cjv1 / cf2
    end if

    do k = 0, n
      cbj(k) = cs * cbj(k)
    end do

  end if

    cdj(0) = v0 / z * cbj(0) - cbj(1)
    do k = 1, n
      cdj(k) = - ( k + v0 ) / z * cbj(k) + cbj(k-1)
    end do

    cby(0) = cyv0
    cby(1) = cyv1
    ya0 = abs ( cyv0 )
    lb = 0
    cg0 = cyv0
    cg1 = cyv1
    do k = 2, n
      cyk = 2.0E+00 * ( v0 + k - 1.0E+00 ) / z * cg1 - cg0
      if ( abs ( cyk ) <= 1.0E+30 ) then
        yak = abs ( cyk )
        ya1 = abs ( cg0 )
        if ( yak < ya0 .and. yak < ya1 ) then
          lb = k
        end if
        cby(k) = cyk
        cg0 = cg1
        cg1 = cyk
      end if
    end do

    if ( 4 < lb .and. imag ( z ) /= 0.0E+00 ) then

      do

        if ( lb == lb0 ) then
          exit
        end if

        ch2 = cmplx ( 1.0E+00, 0.0E+00 )
        ch1 = cmplx ( 0.0E+00, 0.0E+00 )
        lb0 = lb
        do k = lb, 1, -1
          ch0 = 2.0E+00 * ( k + v0 ) / z * ch1 - ch2
          ch2 = ch1
          ch1 = ch0
        end do
        cp12 = ch0
        cp22 = ch2
        ch2 = cmplx ( 0.0E+00, 0.0E+00 )
        ch1 = cmplx ( 1.0E+00, 0.0E+00 )
        do k = lb, 1, -1
          ch0 = 2.0E+00 * ( k + v0 ) / z * ch1 - ch2
          ch2 = ch1
          ch1 = ch0
        end do
        cp11 = ch0
        cp21 = ch2

        if ( lb == n ) then
          cbj(lb+1) = 2.0E+00 * ( lb + v0 ) / z * cbj(lb) - cbj(lb-1)
        end if

        if ( abs ( cbj(1) ) < abs ( cbj(0) ) ) then
          cby(lb+1) = ( cbj(lb+1) * cyv0 - 2.0E+00 * cp11 / ( pi * z ) ) &
            / cbj(0)
          cby(lb) = ( cbj(lb) * cyv0 + 2.0E+00 * cp12 / ( pi * z ) ) / cbj(0)
        else
          cby(lb+1) = ( cbj(lb+1) * cyv1 - 2.0E+00 * cp21 / ( pi * z ) ) &
            / cbj(1)
          cby(lb) = ( cbj(lb) * cyv1 + 2.0E+00 * cp22 / ( pi * z ) ) / cbj(1)
        end if

        cyl2 = cby(lb+1)
        cyl1 = cby(lb)
        do k = lb - 1, 0, -1
          cylk = 2.0E+00 * ( k + v0 + 1.0E+00 ) / z * cyl1 - cyl2
          cby(k) = cylk
          cyl2 = cyl1
          cyl1 = cylk
        end do

      cyl1 = cby(lb)
      cyl2 = cby(lb+1)
      do k = lb + 1, n - 1
        cylk = 2.0E+00 * ( k + v0 ) / z * cyl2 - cyl1
        cby(k+1) = cylk
        cyl1 = cyl2
        cyl2 = cylk
      end do

      do k = 2, n
        wa = abs ( cby(k) )
        if ( wa < abs ( cby(k-1) ) ) then
          lb = k
        end if
      end do

    end do

  end if

  cdy(0) = v0 / z * cby(0) - cby(1)
  do k = 1, n
    cdy(k) = cby(k-1) - ( k + v0 ) / z * cby(k)
  end do
  vm = n + v0

  return
end subroutine

subroutine ciknb ( n, z, nm, cbi, cdi, cbk, cdk )

!*****************************************************************************80
!
!! CIKNB computes complex modified Bessel functions In(z) and Kn(z).
!
!  Discussion:
!
!    This procedure also evaluates the derivatives.
!
!  Licensing:
!
!    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
!    they give permission to incorporate this routine into a user program 
!    provided that the copyright is acknowledged.
!
!  Modified:
!
!    30 July 2012
!
!  Author:
!
!    Shanjie Zhang, Jianming Jin
!
!  Reference:
!
!    Shanjie Zhang, Jianming Jin,
!    Computation of Special Functions,
!    Wiley, 1996,
!    ISBN: 0-471-11963-6,
!    LC: QA351.C45.
!
!  Parameters:
!
!    Input, integer  N, the order of In(z) and Kn(z).
!
!    Input, complex  Z, the argument.
!
!    Output, integer  NM, the highest order computed.
!
!    Output, complex  CB((0:N), CDI(0:N), CBK(0:N), CDK(0:N), 
!    the values of In(z), In'(z), Kn(z), Kn'(z).
!
  implicit none

  integer  n

  real  a0
  complex  c
  complex  ca0
  complex  cbi(0:n)
  complex  cbkl
  complex  cbs
  complex  cdi(0:n)
  complex  cbk(0:n)
  complex  cdk(0:n)
  complex  cf
  complex  cf0
  complex  cf1
  complex  cg
  complex  cg0
  complex  cg1
  complex  ci
  complex  cr
  complex  cs0
  complex  csk0
  real  el
  real  fac
  integer  k
  integer  k0
  integer  l
  integer  m
  integer  msta1
  integer  msta2
  integer  nm
  real  pi
  real  vt
  complex  z
  complex  z1

  pi = 3.141592653589793E+00
  el = 0.57721566490153E+00
  a0 = abs ( z )
  nm = n

  if ( a0 < 1.0E-20 ) then
    do k = 0, n
      cbi(k) = cmplx ( 0.0E+00, 0.0E+00 )
      cbk(k) = cmplx ( 1.0E+30, 0.0E+00 )
      cdi(k) = cmplx ( 0.0E+00, 0.0E+00 )
      cdk(k) = - cmplx ( 1.0E+30, 0.0E+00 )
    end do
    cbi(0) = cmplx ( 1.0E+00, 0.0E+00 )
    cdi(1) = cmplx ( 0.5E+00, 0.0E+00 ) 
    return
  end if

  ci = cmplx ( 0.0E+00, 1.0E+00 )

  if ( real ( z ) < 0.0E+00 ) then
    z1 = -z
  else
    z1 = z
  end if

  if ( n == 0 ) then
    nm = 1
  end if

  m = msta1 ( a0, 200 )

  if ( m < nm ) then
    nm = m
  else
    m = msta2 ( a0, nm, 15 )
  end if

  cbs = 0.0E+00
  csk0 = 0.0E+00
  cf0 = 0.0E+00
  cf1 = 1.0E-20

  do k = m, 0, -1
    cf = 2.0E+00 * ( k + 1.0E+00 ) * cf1 / z1 + cf0
    if ( k <= nm ) then
      cbi(k) = cf
    end if
    if ( k /= 0 .and. k == 2 * int ( k / 2 ) ) then
      csk0 = csk0 + 4.0E+00 * cf / k
    end if
    cbs = cbs + 2.0E+00 * cf
    cf0 = cf1
    cf1 = cf
  end do

  cs0 = exp ( z1 ) / ( cbs - cf )

  do k = 0, nm
    cbi(k) = cs0 * cbi(k)
  end do

  if ( a0 <= 9.0E+00 ) then

    cbk(0) = - ( log ( 0.5E+00 * z1 ) + el ) * cbi(0) + cs0 * csk0
    cbk(1) = ( 1.0E+00 / z1 - cbi(1) * cbk(0) ) / cbi(0)

  else

    ca0 = sqrt ( pi / ( 2.0E+00 * z1 ) ) * exp ( -z1 )

    if ( a0 < 25.0E+00 ) then
      k0 = 16
    else if ( a0 < 80.0E+00 ) then
      k0 = 10
    else if ( a0 < 200.0E+00 ) then
      k0 = 8
    else
      k0 = 6
    end if

    do l = 0, 1
      cbkl = 1.0E+00
      vt = 4.0E+00 * l
      cr = cmplx ( 1.0E+00, 0.0E+00 )
      do k = 1, k0
        cr = 0.125E+00 * cr &
          * ( vt - ( 2.0E+00 * k - 1.0E+00 ) ** 2 ) / ( k * z1 )
        cbkl = cbkl + cr
      end do
      cbk(l) = ca0 * cbkl
    end do
  end if

  cg0 = cbk(0)
  cg1 = cbk(1)
  do k = 2, nm
    cg = 2.0E+00 * ( k - 1.0E+00 ) / z1 * cg1 + cg0
    cbk(k) = cg
    cg0 = cg1
    cg1 = cg
  end do

  if ( real ( z ) < 0.0E+00 ) then
    fac = 1.0E+00
    do k = 0, nm
      if ( imag ( z ) < 0.0E+00 ) then
        cbk(k) = fac * cbk(k) + ci * pi * cbi(k)
      else
        cbk(k) = fac * cbk(k) - ci * pi * cbi(k)
      end if
      cbi(k) = fac * cbi(k)
      fac = - fac
    end do
  end if

  cdi(0) = cbi(1)
  cdk(0) = -cbk(1)
  do k = 1, nm
    cdi(k) = cbi(k-1) - k / z * cbi(k)
    cdk(k) = - cbk(k-1) - k / z * cbk(k)
  end do

  return
end subroutine

subroutine gamma ( x, ga )

!*****************************************************************************80
!
!! GAMMA evaluates the Gamma function.
!
!  Licensing:
!
!    The original FORTRAN77 version of this routine is copyrighted by 
!    Shanjie Zhang and Jianming Jin.  However, they give permission to 
!    incorporate this routine into a user program that the copyright 
!    is acknowledged.
!
!  Modified:
!
!    08 September 2007
!
!  Author:
!
!    Original FORTRAN77 version by Shanjie Zhang, Jianming Jin.
!    FORTRAN90 version by John Burkardt.
!
!  Reference:
!
!    Shanjie Zhang, Jianming Jin,
!    Computation of Special Functions,
!    Wiley, 1996,
!    ISBN: 0-471-11963-6,
!    LC: QA351.C45
!
!  Parameters:
!
!    Input, real  X, the argument.
!    X must not be 0, or any negative integer.
!
!    Output, real  GA, the value of the Gamma function.
!
  implicit none

  real , dimension ( 26 ) :: g = (/ &
    1.0E+00, &
    0.5772156649015329E+00, &
   -0.6558780715202538E+00, &
   -0.420026350340952E-01, &
    0.1665386113822915E+00, &
   -0.421977345555443E-01, &
   -0.96219715278770E-02, &
    0.72189432466630E-02, &
   -0.11651675918591E-02, &
   -0.2152416741149E-03, &
    0.1280502823882E-03, & 
   -0.201348547807E-04, &
   -0.12504934821E-05, &
    0.11330272320E-05, &
   -0.2056338417E-06, & 
    0.61160950E-08, &
    0.50020075E-08, &
   -0.11812746E-08, &
    0.1043427E-09, & 
    0.77823E-11, &
   -0.36968E-11, &
    0.51E-12, &
   -0.206E-13, &
   -0.54E-14, &
    0.14E-14, &
    0.1E-15 /)
  real  ga
  real  gr
  integer  k
  integer  m
  integer  m1
  real , parameter :: pi = 3.141592653589793E+00
  real  r
  real  x
  real  z

  if ( x == aint ( x ) ) then

    if ( 0.0E+00 < x ) then
      ga = 1.0E+00
      m1 = int ( x ) - 1
      do k = 2, m1
        ga = ga * k
      end do
    else
      ga = 1.0E+30
    end if

  else

    if ( 1.0E+00 < abs ( x ) ) then
      z = abs ( x )
      m = int ( z )
      r = 1.0E+00
      do k = 1, m
        r = r * ( z - real ( k ) )
      end do
      z = z - real ( m )
    else
      z = x
    end if

    gr = g(26)
    do k = 25, 1, -1
      gr = gr * z + g(k)
    end do

    ga = 1.0E+00 / ( gr * z )

    if ( 1.0E+00 < abs ( x ) ) then
      ga = ga * r
      if ( x < 0.0E+00 ) then
        ga = - pi / ( x* ga * sin ( pi * x ) )
      end if
    end if

  end if

  return
end subroutine



function r8_gamma_log ( x )

!*****************************************************************************80
!
!! R8_GAMMA_LOG evaluates the logarithm of the gamma function.
!
!  Discussion:
!
!    This routine calculates the LOG(GAMMA) function for a positive real
!    argument X.  Computation is based on an algorithm outlined in
!    references 1 and 2.  The program uses rational functions that
!    theoretically approximate LOG(GAMMA) to at least 18 significant
!    decimal digits.  The approximation for X > 12 is from reference
!    3, while approximations for X < 12.0 are similar to those in
!    reference 1, but are unpublished.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    15 April 2013
!
!  Author:
!
!    Original FORTRAN77 version by William Cody, Laura Stoltz.
!    FORTRAN90 version by John Burkardt.
!
!  Reference:
!
!    William Cody, Kenneth Hillstrom,
!    Chebyshev Approximations for the Natural Logarithm of the
!    Gamma Function,
!    Mathematics of Computation,
!    Volume 21, Number 98, April 1967, pages 198-203.
!
!    Kenneth Hillstrom,
!    ANL/AMD Program ANLC366S, DGAMMA/DLGAMA,
!    May 1969.
!
!    John Hart, Ward Cheney, Charles Lawson, Hans Maehly,
!    Charles Mesztenyi, John Rice, Henry Thatcher,
!    Christoph Witzgall,
!    Computer Approximations,
!    Wiley, 1968,
!    LC: QA297.C64.
!
!  Parameters:
!
!    Input, real  X, the argument of the function.
!
!    Output, real  R8_GAMMA_LOG, the value of the function.
!
  implicit none

  real , dimension ( 7 ) :: c = (/ &
    -1.910444077728E-03, &
     8.4171387781295E-04, &
    -5.952379913043012E-04, &
     7.93650793500350248E-04, &
    -2.777777777777681622553E-03, &
     8.333333333333333331554247E-02, &
     5.7083835261E-03 /)
  real  corr
  real  :: d1 = -5.772156649015328605195174E-01
  real  :: d2 = 4.227843350984671393993777E-01
  real  :: d4 = 1.791759469228055000094023E+00
  real , parameter :: frtbig = 2.25E+30
  integer  i
  real , dimension ( 8 ):: p1 = (/ &
    4.945235359296727046734888E+00, &
    2.018112620856775083915565E+02, &
    2.290838373831346393026739E+03, &
    1.131967205903380828685045E+04, &
    2.855724635671635335736389E+04, &
    3.848496228443793359990269E+04, &
    2.637748787624195437963534E+04, &
    7.225813979700288197698961E+03 /)
  real , dimension ( 8 ):: p2 = (/ &
    4.974607845568932035012064E+00, &
    5.424138599891070494101986E+02, &
    1.550693864978364947665077E+04, &
    1.847932904445632425417223E+05, &
    1.088204769468828767498470E+06, &
    3.338152967987029735917223E+06, &
    5.106661678927352456275255E+06, &
    3.074109054850539556250927E+06 /)
  real , dimension ( 8 ):: p4 = (/ &
    1.474502166059939948905062E+04, &
    2.426813369486704502836312E+06, &
    1.214755574045093227939592E+08, &
    2.663432449630976949898078E+09, &
    2.940378956634553899906876E+10, &
    1.702665737765398868392998E+11, &
    4.926125793377430887588120E+11, &
    5.606251856223951465078242E+11 /)
  real , dimension ( 8 ):: q1 = (/ &
    6.748212550303777196073036E+01, &
    1.113332393857199323513008E+03, &
    7.738757056935398733233834E+03, &
    2.763987074403340708898585E+04, &
    5.499310206226157329794414E+04, &
    6.161122180066002127833352E+04, &
    3.635127591501940507276287E+04, &
    8.785536302431013170870835E+03 /)
  real , dimension ( 8 ):: q2 = (/ &
    1.830328399370592604055942E+02, &
    7.765049321445005871323047E+03, &
    1.331903827966074194402448E+05, &
    1.136705821321969608938755E+06, &
    5.267964117437946917577538E+06, &
    1.346701454311101692290052E+07, &
    1.782736530353274213975932E+07, &
    9.533095591844353613395747E+06 /)
  real , dimension ( 8 ):: q4 = (/ &
    2.690530175870899333379843E+03, &
    6.393885654300092398984238E+05, &
    4.135599930241388052042842E+07, &
    1.120872109616147941376570E+09, &
    1.488613728678813811542398E+10, &
    1.016803586272438228077304E+11, &
    3.417476345507377132798597E+11, &
    4.463158187419713286462081E+11 /)
  real  r8_gamma_log
  real  res
  real , parameter :: sqrtpi = 0.9189385332046727417803297E+00
  real  x
  real , parameter :: xbig = 2.55E+30
  real  xden
  real , parameter :: xinf = 1.79E+30
  real  xm1
  real  xm2
  real  xm4
  real  xnum
  real  y
  real  ysq

  y = x

  if ( 0.0E+00 < y .and. y <= xbig ) then

    if ( y <= epsilon ( y ) ) then

      res = - log ( y )
!
!  EPS < X <= 1.5.
!
    else if ( y <= 1.5E+00 ) then

      if ( y < 0.6796875E+00 ) then
        corr = -log ( y )
        xm1 = y
      else
        corr = 0.0E+00
        xm1 = ( y - 0.5E+00 ) - 0.5E+00
      end if

      if ( y <= 0.5E+00 .or. 0.6796875E+00 <= y ) then

        xden = 1.0E+00
        xnum = 0.0E+00
        do i = 1, 8
          xnum = xnum * xm1 + p1(i)
          xden = xden * xm1 + q1(i)
        end do

        res = corr + ( xm1 * ( d1 + xm1 * ( xnum / xden ) ) )

      else

        xm2 = ( y - 0.5E+00 ) - 0.5E+00
        xden = 1.0E+00
        xnum = 0.0E+00
        do i = 1, 8
          xnum = xnum * xm2 + p2(i)
          xden = xden * xm2 + q2(i)
        end do

        res = corr + xm2 * ( d2 + xm2 * ( xnum / xden ) )

      end if
!
!  1.5 < X <= 4.0.
!
    else if ( y <= 4.0E+00 ) then

      xm2 = y - 2.0E+00
      xden = 1.0E+00
      xnum = 0.0E+00
      do i = 1, 8
        xnum = xnum * xm2 + p2(i)
        xden = xden * xm2 + q2(i)
      end do

      res = xm2 * ( d2 + xm2 * ( xnum / xden ) )
!
!  4.0 < X <= 12.0.
!
    else if ( y <= 12.0E+00 ) then

      xm4 = y - 4.0E+00
      xden = -1.0E+00
      xnum = 0.0E+00
      do i = 1, 8
        xnum = xnum * xm4 + p4(i)
        xden = xden * xm4 + q4(i)
      end do

      res = d4 + xm4 * ( xnum / xden )
!
!  Evaluate for 12 <= argument.
!
    else

      res = 0.0E+00

      if ( y <= frtbig ) then

        res = c(7)
        ysq = y * y

        do i = 1, 6
          res = res / ysq + c(i)
        end do

      end if

      res = res / y
      corr = log ( y )
      res = res + sqrtpi - 0.5E+00 * corr
      res = res + y * ( corr - 1.0E+00 )

    end if
!
!  Return for bad arguments.
!
  else

    res = xinf

  end if
!
!  Final adjustments and return.
!
  r8_gamma_log = res

  return
end function






function msta2 ( x, n, mp )

!*****************************************************************************80
!
!! MSTA2 determines a backward recurrence starting point for Jn(x).
!
!  Discussion:
!
!    This procedure determines the starting point for a backward
!    recurrence such that all Jn(x) has MP significant digits.
!
!    Jianming Jin supplied a modification to this code on 12 January 2016.
!
!  Licensing:
!
!    This routine is copyrighted by Shanjie Zhang and Jianming Jin.  However, 
!    they give permission to incorporate this routine into a user program 
!    provided that the copyright is acknowledged.
!
!  Modified:
!
!    14 January 2016
!
!  Author:
!
!    Shanjie Zhang, Jianming Jin
!
!  Reference:
!
!    Shanjie Zhang, Jianming Jin,
!    Computation of Special Functions,
!    Wiley, 1996,
!    ISBN: 0-471-11963-6,
!    LC: QA351.C45.
!
!  Parameters:
!
!    Input, real  X, the argument of Jn(x).
!
!    Input, integer  N, the order of Jn(x).
!
!    Input, integer  MP, the number of significant digits.
!
!    Output, integer  MSTA2, the starting point.
!
  implicit none

  real  a0
  real  ejn
  real  envj
  real  f
  real  f0
  real  f1
  real  hmp
  integer  it
  integer  mp
  integer  msta2
  integer  n
  integer  n0
  integer  n1
  integer  nn
  real  obj
  real  x

  a0 = abs ( x )
  hmp = 0.5E+00 * mp
  ejn = envj ( n, a0 )

  if ( ejn <= hmp ) then
    obj = mp
!
!  Original code:
!
!   n0 = int ( 1.1E+00 * a0 )
!
!  Updated code:
!
    n0 = int ( 1.1E+00 * a0 ) + 1
  else
    obj = hmp + ejn
    n0 = n
  end if

  f0 = envj ( n0, a0 ) - obj
  n1 = n0 + 5
  f1 = envj ( n1, a0 ) - obj

  do it = 1, 20
    nn = n1 - ( n1 - n0 ) / ( 1.0E+00 - f0 / f1 )
    f = envj ( nn, a0 ) - obj
    if ( abs ( nn - n1 ) < 1 ) then
      exit
    end if
    n0 = n1
    f0 = f1
    n1 = nn
    f1 = f
  end do

  msta2 = nn + 10

  return
end function
