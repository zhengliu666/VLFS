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
! Upstream file(s): Solver/Core/SOLVE_BEM_FD_DIRECT.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
!   @author: Xiaoqiang Wang
!
!--------------------------------------------------------------------------------------
MODULE SOLVE_BEM_FD_DIRECT

  USE COM_VAR
  USE BEMTypes
  USE COMPUTE_GREEN_FD
  USE ELEMENTARY_FNS
  USE M_SOLVER

  CONTAINS
!--------------------------------------------------------------------------!
  SUBROUTINE SOLVE_POTENTIAL_FD_DIRECT(NVEL,AMH,NEXP,Solver)
!In this subroutine the linear system Ax=b is constructed

!    LOGICAL:: RHS
    COMPLEX,DIMENSION(*) :: NVEL
    TYPE(TBEMSolver),INTENT(INOUT) :: Solver
    INTEGER:: BX,ISYM,NJJ,N
    INTEGER:: I,J,ISP,IFP
    INTEGER:: NP1,I1,JJ,NEXP
    REAL:: W,BETA,BJ,GM,DIJ,AKK 
    REAL:: CB,SB,CP,CR,COEFB,COEFS,PCOS,PSIN
    REAL:: AKAD,AM0,AKH,AMH,SD1B,SD1S,SD2B,SD2S,PI,DPI,ZERO
    COMPLEX:: ZOL(IMX,2),B(IMX)
    


      NJJ=NSYMY+1
      PI=4.*ATAN(1.)
      DPI=2.*PI
      W=DPI/Solver%T
      ZERO=0.0
      AKH=W**2*Depth/G                                                 
!       AMH=X0(AKH)
      AKH=AMH*TANH(AMH)                                                                                                    
      AM0=AMH/Depth 


      IF(ABS(W).LT.1.E-4)THEN
	WRITE(*,*)'ABS(WR)  = ',ABS(W),' < 1.E-4'
	STOP     
      ENDIF
      IF(AMH-AKH-1.E-03)7106,7106,7101                                          
 7106 CONTINUE !WRITE(*,7102)                                                            
 7102 FORMAT(/5X,'PROFONDEUR QUASI-INFINIE'/5X, &                                
     & 'LE PROGRAMME EN PROFONDEUR INFINIE SERAIT PLUS ADAPTE')                  
      GOTO 7104                                                                 
 7101 IF(AKH-0.1)7103,7103,7104                                                 
 7103 CONTINUE !WRITE(*,7105)                                                            
 7105 FORMAT(/5X,'PROFONDEUR TROP FAIBLE POUR LA LONGUEUR D''ONDE')             
 7104 CONTINUE 
!--------------Initilizations---------------
      CQ=0.0
      QQ=0.0
      AMBDA=0.0
      AR=0.0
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
	    DO 7200 JJ=1,NJJ
	        BJ=(-1.)**(JJ+1)
	        DO 7200 J=I1,NP
	            DIJ=SQRT((X(J)-X(I))**2+(Y(I)-Y(J)*BJ)**2)
	            GM=AMAX1(DIJ,GM)
        7200 CONTINUE
    7100 CONTINUE                                              
    AKK=AM0*GM     
    CALL CINT_FD(AKK,N)	! 在Solver文件夹中的COMPUTE_GREEN_FD.f90文件中
    NQ=N
    CALL LISC(AKH,AMH,NEXP)	! 在Solver文件夹中的COMPUTE_GREEN_FD.f90文件中

        if (Solver%w_previous/=w) then
          block
            integer :: ii,jj0,ix,iy,jx,jy,nx,ny
            real :: xmin,ymin,halfside
            real(8), parameter :: xa(24)=[-9.9518721999702131e-01_8, &
              -9.7472855597130947e-01_8, &
              -9.3827455200273280e-01_8, &
              -8.8641552700440107e-01_8, &
              -8.2000198597390295e-01_8, &
              -7.4012419157855436e-01_8, &
              -6.4809365193697555e-01_8, &
              -5.4542147138883956e-01_8, &
              -4.3379350762604513e-01_8, &
              -3.1504267969616340e-01_8, &
              -1.9111886747361631e-01_8, &
              -6.4056892862605630e-02_8, &
              6.4056892862605630e-02_8, &
              1.9111886747361631e-01_8, &
              3.1504267969616340e-01_8, &
              4.3379350762604513e-01_8, &
              5.4542147138883956e-01_8, &
              6.4809365193697555e-01_8, &
              7.4012419157855436e-01_8, &
              8.2000198597390295e-01_8, &
              8.8641552700440107e-01_8, &
              9.3827455200273280e-01_8, &
              9.7472855597130947e-01_8, &
              9.9518721999702131e-01_8]
            real(8), parameter :: wa(24)=[1.2341229799988690e-02_8, &
              2.8531388628933559e-02_8, &
              4.4277438817419412e-02_8, &
              5.9298584915436360e-02_8, &
              7.3346481411080161e-02_8, &
              8.6190161531953205e-02_8, &
              9.7618652104113926e-02_8, &
              1.0744427011596556e-01_8, &
              1.1550566805372552e-01_8, &
              1.2167047292780329e-01_8, &
              1.2583745634682825e-01_8, &
              1.2793819534675202e-01_8, &
              1.2793819534675202e-01_8, &
              1.2583745634682825e-01_8, &
              1.2167047292780329e-01_8, &
              1.1550566805372552e-01_8, &
              1.0744427011596556e-01_8, &
              9.7618652104113926e-02_8, &
              8.6190161531953205e-02_8, &
              7.3346481411080161e-02_8, &
              5.9298584915436360e-02_8, &
              4.4277438817419412e-02_8, &
              2.8531388628933559e-02_8, &
              1.2341229799988690e-02_8]
            real(8) :: acc(4),weight
            logical, allocatable :: seen(:,:)
            xmin=minval(XG(1:IMX))
            ymin=minval(YG(1:IMX))
            ii=minloc((XG(1:IMX)-xmin)**2+(YG(1:IMX)-ymin)**2,dim=1)
            Solver%grid_h=sqrt(AIRE(ii))
            halfside=Solver%grid_h/2.
            if(NSYMY/=0.or.any(abs(ZN(1:IMX)+1.)>1.e-6)) error stop 'flat mesh only'
            if(any(abs(ZG(1:IMX)-ZG(ii))>1.e-6).or.any(abs(AIRE(1:IMX)-Solver%grid_h**2)>1.e-4)) error stop 'uniform coplanar mesh only'
            nx=nint((maxval(XG(1:IMX))-xmin)/Solver%grid_h)
            ny=nint((maxval(YG(1:IMX))-ymin)/Solver%grid_h)
            if(allocated(Solver%flat_s)) deallocate(Solver%flat_s,Solver%flat_k)
            allocate(Solver%flat_s(0:nx,0:ny),Solver%flat_k(0:nx,0:ny),seen(0:nx,0:ny))
            seen=.false.
            do jj0=1,imx
              jx=nint((XG(jj0)-xmin)/Solver%grid_h)
              jy=nint((YG(jj0)-ymin)/Solver%grid_h)
              if(seen(jx,jy)) error stop 'duplicate regular grid index'
              if(abs(XG(jj0)-xmin-jx*Solver%grid_h)>1.e-4.or.abs(YG(jj0)-ymin-jy*Solver%grid_h)>1.e-4) error stop 'unexpected panel position'
              seen(jx,jy)=.true.
              call VAVFD(2,XG(ii),YG(ii),ZG(ii),ii,jj0)
              acc=0.d0
              do ix=1,24
                do iy=1,24
                  call VNSFD(AM0,AMH,NEXP,ii,jj0,XG(ii)-real(xa(ix))*halfside,YG(ii)-real(xa(iy))*halfside,ZG(ii))
                  weight=wa(ix)*wa(iy)*0.25d0
                  acc=acc+weight*[SP1,SP2,VSZP1*ZN(ii),VSZP2*ZN(ii)]
                enddo
              enddo
              Solver%flat_s(jx,jy)=cmplx(acc(1),acc(2))
              Solver%flat_k(jx,jy)=cmplx(acc(3),acc(4))
            enddo
            if(.not.all(seen)) error stop 'incomplete rectangular mesh'
          end block
        end if
!   Construction of the influence matrix 
    IF (w.NE.Solver%w_previous) THEN   ! 检查当前频率w是否与上一次计算的频率w_previous不同。
        Solver%w_previous=w    ! 将当前频率保存为上一次的频率，用于下一次比较。
        DO ISYM=1,NJJ
            BX=(-1)**(ISYM+1)
	        DO 1 ISP=1,IMX
    	        IF(ISYM.EQ.1)THEN
    	            DO 31 IFP=1,IMX
    	                Solver%ZIJ(ISP,IFP)=Solver%flat_k(nint(abs(XG(ISP)-XG(IFP))/Solver%grid_h),nint(abs(YG(ISP)-YG(IFP))/Solver%grid_h))
                31 CONTINUE
           	    ELSE
    	            DO 32 IFP=1,IMX
    	                call VAVFD(2,XG(ISP),YG(ISP),ZG(ISP),ISP,IFP)	! 在Solver文件夹中的COMPUTE_GREEN_FD.f90文件中
                       call VNSFD(AM0,AMH,NEXP,ISP,IFP,XG(ISP),YG(ISP),ZG(ISP))	! 在Solver文件夹中的COMPUTE_GREEN_FD.f90文件中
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
           CALL GAUSSZ(Solver%ZIJ,NFA,IMX,2*IMX)	! 在Solver文件夹中的M_SOLVER.f90文件中
!------------------------------------------------!
    	    DO I=1,IMX
    	        DO J=1,IMX
    	            Solver%AInv(I,J,(ISYM-1)+1)=Solver%ZIJ(I,J+IMX)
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
	        Solver%ZPB(I)=Solver%ZPB(I)+Solver%ZIGB(J)*Solver%flat_s(nint(abs(XG(I)-XG(J))/Solver%grid_h),nint(abs(YG(I)-YG(J))/Solver%grid_h))
        END DO
    END DO
    
END SUBROUTINE
!-------------------------------------------------
END MODULE