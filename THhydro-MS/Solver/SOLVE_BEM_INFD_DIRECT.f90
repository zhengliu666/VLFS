!--------------------------------------------------------------------------------------
!
!   Copyright 2014 Ecole Centrale de Nantes, 1 rue de la Noë, 44300 Nantes, France
!
!   Licensed under the Apache License, Version 2.0 (the "License");
!   you may not use this file except in compliance with the License.
!   You may obtain a copy of the License at
!
!       http://www.apache.org/licenses/LICENSE-2.0
!
!   Unless required by applicable law or agreed to in writing, software
!   distributed under the License is distributed on an "AS IS" BASIS,
!   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
!   See the License for the specific language governing permissions and
!   limitations under the License. 
!
!   Contributors list:
!   - G. Delhommeau
!   - J. Singh
!   - P. Guével
!   - J.C. Daubisse 
!
!--------------------------------------------------------------------------------------
! THhydro-MS local derivative: formatting, interfaces, organization and/or numerical implementation adapted.
! Upstream file(s): Solver/Core/SOLVE_BEM_INFD_DIRECT.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
!   @author: Xiaoqiang Wang
!
!--------------------------------------------------------------------------------------
MODULE SOLVE_BEM_INFD_DIRECT

  USE COM_VAR
  USE BEMTypes
  USE COMPUTE_GREEN_INFD
  USE ELEMENTARY_FNS
  USE M_SOLVER
  IMPLICIT NONE

  CONTAINS
!--------------------------------------------------------------------------!
  SUBROUTINE SOLVE_POTENTIAL_INFD_DIRECT(NVEL,Solver)
!In this subroutine the linear system Ax=b is constructed

    COMPLEX,DIMENSION(*) :: NVEL    ! 输入：面板法向速度（复数）
    TYPE(TBEMSolver),INTENT(INOUT) :: Solver
    INTEGER :: BX,ISYM,NJJ,N
    INTEGER ::I,J,ISP,IFP
    INTEGER:: NP1,I1,JJ,K
    REAL:: W,tdepth,BETA,BJ,GM,DIJ,AKK
    REAL:: CB,SB,CP,CR,COEFB,COEFS,PCOS,PSIN
    REAL:: AKAD,AM0,SD1B,SD1S,SD2B,SD2S,PI,DPI,ZERO
    COMPLEX:: ZOL(IMX,2),B(IMX) ! ZOL：源强度解；B：右端向量


      NJJ=NSYMY+1   ! NJJ=1或2，NSYMY=0或1
      PI=4.*ATAN(1.)
      DPI=2.*PI
      W=DPI/Solver%T       ! 周期T在全局变量中COM_VAR
      ZERO=0.0
      AM0=W**2/G    ! 深水波数 k = ω²/g
      tdepth=1.E+20 ! 无限水深标志（近似为极大值）
!--------------Initilizations---------------
      CQ=0.0
      QQ=0.0
      VSXP=0.
      VSXM=0.
      VSYP=0.
      VSYM=0.
      VSZP=0.
      VSZM=0.
      ZOL=CMPLX(0.,0.)
      Solver%ZIJ=CMPLX(0.,0.)
!--------------------------------------------                                                                                                                    
      GM=0.
      NP1=NP-1
      DO 7100 I=1,NP1
	    I1=I+1
	    DO 7200 JJ=1,NJJ    ! NJJ=1或2，无对称循环1次，有对称循环2次
	        BJ=(-1.)**(JJ+1)    ! JJ=1时，无对称，BJ=1；JJ=2时，有对称，BJ=-1
	        DO 7200 J=I1,NP
	            DIJ=SQRT((X(J)-X(I))**2+(Y(I)-Y(J)*BJ)**2)  ! 求两个点对的距离
	    	    GM=AMAX1(DIJ,GM)    ! 不断更新最大距离GM
    7200 CONTINUE
 7100 CONTINUE                                               
      AKK=AM0*GM    ! 无量纲化的波数
      CALL CINT_INFD(AKK,N)	! 在Solver文件夹中的COMPUTE_GREEN_INFD.f90文件中
      NQ=N  ! 原代码为N=NQ，感觉有误

!   Construction of the influence matrix 
    IF (w.NE.Solver%w_previous) THEN
        call build_square_rows(Solver)
        Solver%w_previous=w
        DO ISYM=1,NJJ   ! NJJ=1或2，1代表没有对称，2代表有对称
            BX=(-1)**(ISYM+1)
	        DO 1 ISP=1,IMX  ! IMX为面板总数
	            IF(ISYM.EQ.1)THEN
	                DO 31 IFP=1,IMX
              	        if (allocated(Solver%deep_k)) then
                          Solver%ZIJ(ISP,IFP)=Solver%deep_k(nint(abs(XG(ISP)-XG(IFP))/Solver%deep_h), &
                                                           nint(abs(YG(ISP)-YG(IFP))/Solver%deep_h))
                          cycle
                        endif
                        call VAVINFD(1,XG(ISP),YG(ISP),ZG(ISP),ISP,IFP)  ! 1/r+1/r1 在Solver文件夹中的COMPUTE_GREEN_INFD.f90文件中
                        call VNSINFD(1,ISP,IFP,XG(ISP),YG(ISP),ZG(ISP))  ! ! 在Solver文件夹中的COMPUTE_GREEN_INFD.f90文件中
                        PCOS=VSXP1*XN(ISP)+VSYP1*YN(ISP)+VSZP1*ZN(ISP)
	                    PSIN=VSXP2*XN(ISP)+VSYP2*YN(ISP)+VSZP2*ZN(ISP)
	                    Solver%ZIJ(ISP,IFP)=CMPLX(PCOS,PSIN)
	                31 CONTINUE
	            ELSE
	                DO 32 IFP=1,IMX
	                    call VAVINFD(1,XG(ISP),YG(ISP),ZG(ISP),ISP,IFP)	! 在Solver文件夹中的COMPUTE_GREEN_INFD.f90文件中
                        call VNSINFD(1,ISP,IFP,XG(ISP),YG(ISP),ZG(ISP))	! 在Solver文件夹中的COMPUTE_GREEN_INFD.f90文件中
	                    PCOS=VSXM1*XN(ISP)+VSYM1*YN(ISP)+VSZM1*ZN(ISP)
	                    PSIN=VSXM2*XN(ISP)+VSYM2*YN(ISP)+VSZM2*ZN(ISP)
	                    Solver%ZIJ(ISP,IFP)=CMPLX(PCOS,PSIN)           
	                32 CONTINUE
	            ENDIF
            1 CONTINUE
	        DO I=1,IMX
    	        DO J=1,IMX
    	            Solver%ZIJ(I,J+IMX)=CMPLX(0.,0.)
    	        END DO
    	        Solver%ZIJ(I,I+IMX)=CMPLX(1.,0.)
    	    END DO
!------------------------------------------------!
           CALL GAUSSZ(Solver%ZIJ,NFA,IMX,2*IMX)	! ! 在Solver文件夹中的M_SOLVER.f90文件中
!------------------------------------------------!
    	    DO I=1,IMX
    	        DO J=1,IMX
    	            Solver%AInv(I,J,(ISYM-1)+1)=Solver%ZIJ(I,IMX+J)
    	        END DO
    	    END DO
        END DO
    END IF

!   Solution of the linear problem A*ZOL=B and calculation of source distribution (ZI)
    DO ISYM=1,NJJ
        BX=(-1)**(ISYM+1)
        DO I=1,IMX
    	    IF (NSYMY.EQ.1) THEN
    	        B(I)=(NVEL(I)+BX*NVEL(I+NFA))*0.5
    	    ELSE
    	        B(I)=NVEL(I)
    	    END IF
    	END DO
    	DO I=1,IMX
    	    ZOL(I,(ISYM-1)+1)=(0.,0.)
    	    DO K=1,IMX
    	        ZOL(I,(ISYM-1)+1)=ZOL(I,(ISYM-1)+1)+Solver%AInv(I,K,(ISYM-1)+1)*B(K)    
    	    END DO
    	   
    	END DO
    END DO
    Solver%ZIGB=(0.,0.)
	Solver%ZIGS=(0.,0.)
	DO I=1,IMX
	    IF(NSYMY .EQ. 0)THEN
	        Solver%ZIGB(I)=ZOL(I,1)    ! Factor 2 is removed in comparison with previous version of Nemoh because
	                            ! Normal velocity is halved in Nemoh (because of symmetry)
	        Solver%ZIGS(I)=0.0
	    ELSE
	        Solver%ZIGB(I)=(ZOL(I,1)+ZOL(I,2))
	        Solver%ZIGS(I)=(ZOL(I,1)-ZOL(I,2))
        ENDIF
    END DO 
    
!   Computation of potential phi=S*sigma on the boundary
    Solver%ZPB=(0.,0.)
    Solver%ZPS=(0.,0.)
    DO I=1,IMX
	    DO J=1,IMX
	        if (allocated(Solver%deep_s)) then
                Solver%ZPB(I)=Solver%ZPB(I)+Solver%ZIGB(J)*Solver%deep_s(nint(abs(XG(I)-XG(J))/Solver%deep_h), &
                                                                      nint(abs(YG(I)-YG(J))/Solver%deep_h))
                cycle
            endif
call VAVINFD(1,XG(I),YG(I),ZG(I),I,J)	! 在Solver文件夹中的COMPUTE_GREEN_INFD.f90文件中
            call VNSINFD(1,I,J,XG(I),YG(I),ZG(I)) 	! 在Solver文件夹中的COMPUTE_GREEN_INFD.f90文件中
	        Solver%ZPB(I)=Solver%ZPB(I)+0.5*(Solver%ZIGB(J)*CMPLX(SP1+SM1,SP2+SM2)+Solver%ZIGS(J)*CMPLX(SP1-SM1,SP2-SM2))
	        Solver%ZPS(I)=Solver%ZPS(I)+0.5*(Solver%ZIGS(J)*CMPLX(SP1+SM1,SP2+SM2)+Solver%ZIGB(J)*CMPLX(SP1-SM1,SP2-SM2))
        END DO
    END DO

END SUBROUTINE



  subroutine build_square_rows(solver)
    type(TBEMSolver), intent(inout) :: solver
    integer :: jj,ii,ix,iy,jx,jy,nx,ny,corner(4),m
    real :: xmin,ymin,h,tol
    real(8) :: sums(4),weight
    logical, allocatable :: seen(:,:)
    real(8), parameter :: a(24)=[-9.95187219997021311e-01_8, &
-9.74728555971309474e-01_8, &
-9.38274552002732798e-01_8, &
-8.86415527004401071e-01_8, &
-8.20001985973902947e-01_8, &
-7.40124191578554358e-01_8, &
-6.48093651936975546e-01_8, &
-5.45421471388839563e-01_8, &
-4.33793507626045127e-01_8, &
-3.15042679696163397e-01_8, &
-1.91118867473616311e-01_8, &
-6.40568928626056300e-02_8, &
6.40568928626056300e-02_8, &
1.91118867473616311e-01_8, &
3.15042679696163397e-01_8, &
4.33793507626045127e-01_8, &
5.45421471388839563e-01_8, &
6.48093651936975546e-01_8, &
7.40124191578554358e-01_8, &
8.20001985973902947e-01_8, &
8.86415527004401071e-01_8, &
9.38274552002732798e-01_8, &
9.74728555971309474e-01_8, &
9.95187219997021311e-01_8], wg(24)=[1.23412297999886903e-02_8, &
2.85313886289335593e-02_8, &
4.42774388174194122e-02_8, &
5.92985849154363601e-02_8, &
7.33464814110801611e-02_8, &
8.61901615319532050e-02_8, &
9.76186521041139260e-02_8, &
1.07444270115965565e-01_8, &
1.15505668053725516e-01_8, &
1.21670472927803294e-01_8, &
1.25837456346828247e-01_8, &
1.27938195346752021e-01_8, &
1.27938195346752021e-01_8, &
1.25837456346828247e-01_8, &
1.21670472927803294e-01_8, &
1.15505668053725516e-01_8, &
1.07444270115965565e-01_8, &
9.76186521041139260e-02_8, &
8.61901615319532050e-02_8, &
7.33464814110801611e-02_8, &
5.92985849154363601e-02_8, &
4.42774388174194122e-02_8, &
2.85313886289335593e-02_8, &
1.23412297999886903e-02_8]
    if (allocated(solver%deep_s)) deallocate(solver%deep_s,solver%deep_k)
    if (NSYMY/=0 .or. any(abs(ZN(1:imx)+1.)>1.e-6)) return
    h=sqrt(AIRE(1))
    tol=1.e-5*h
    if (maxval(ZG(1:imx))>=-tol .or. any(abs(ZG(1:imx)-ZG(1))>tol)) return
    if (any(abs(AIRE(1:imx)-h*h)>tol*h)) return
    xmin=minval(XG(1:imx)); ymin=minval(YG(1:imx))
    nx=nint((maxval(XG(1:imx))-xmin)/h)
    ny=nint((maxval(YG(1:imx))-ymin)/h)
    if ((nx+1)*(ny+1)/=imx) return
    allocate(seen(0:nx,0:ny)); seen=.false.
    do jj=1,imx
      jx=nint((XG(jj)-xmin)/h); jy=nint((YG(jj)-ymin)/h)
      if (seen(jx,jy)) return
      if (abs(xmin+jx*h-XG(jj))>tol .or. abs(ymin+jy*h-YG(jj))>tol) return
      corner=[M1(jj),M2(jj),M3(jj),M4(jj)]
      do m=1,4
        if (abs(abs(X(corner(m))-XG(jj))-h/2)>tol .or. abs(abs(Y(corner(m))-YG(jj))-h/2)>tol) return
        if (abs(Z(corner(m))-ZG(jj))>tol) return
      enddo
      seen(jx,jy)=.true.
      if (jx==0.and.jy==0) ii=jj
    enddo
    solver%deep_h=h
    allocate(solver%deep_s(0:nx,0:ny),solver%deep_k(0:nx,0:ny))
    do jj=1,imx
      jx=nint((XG(jj)-xmin)/h); jy=nint((YG(jj)-ymin)/h)
      ! Static panel integral and exterior jump are already included by VAVINFD.
      call VAVINFD(1,xmin,ymin,ZG(ii),ii,jj)
      sums=0.d0
      do ix=1,24
        do iy=1,24
          ! Horizontal translation samples the wave kernel over the source square.
          call VNSINFD(1,ii,jj,xmin-real(a(ix))*h/2,ymin-real(a(iy))*h/2,ZG(ii))
          weight=wg(ix)*wg(iy)/4.d0
          sums=sums+weight*[SP1,SP2,VSZP1*ZN(ii),VSZP2*ZN(ii)]
        enddo
      enddo
      solver%deep_s(jx,jy)=cmplx(sums(1),sums(2))
      solver%deep_k(jx,jy)=cmplx(sums(3),sums(4))
    enddo
  end subroutine build_square_rows

END MODULE