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
!   - A. Babarit  
!
!--------------------------------------------------------------------------------------
! THhydro-MS local derivative: formatting, interfaces, organization and/or numerical implementation adapted.
! Upstream file(s): Common/Environment.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
!  
!
!--------------------------------------------------------------------------------------
MODULE MEnvironment
! Definition of TYPE Environment
TYPE TEnvironment
    REAL :: RHO         ! Sea water density
    REAL :: G           ! Gravity constant
    REAL :: Depth       ! Water depth
    REAL :: XEFF,YEFF   ! Coordinates of point where the incident wave is measured
END TYPE TEnvironment
!
CONTAINS
!   Read Environment data from file 
    SUBROUTINE ReadTEnvironment(Environment,file) 
    IMPLICIT NONE  
    TYPE(TEnvironment) :: Environment
    CHARACTER*(*) :: file
    OPEN(10,FILE=file)	! 打开THhydro.inp文件
    READ(10,*)	! 跳过第一行
    READ(10,*) Environment%RHO	! 读入海水密度
    READ(10,*) Environment%G	! 读入重力加速度
    READ(10,*) Environment%Depth	! 读入海水深度
    READ(10,*) Environment%XEFF,Environment%YEFF	! 读入入射波的位置
    CLOSE(10)    
    END SUBROUTINE
!-----------------------------------------------------------------------------------------
!   Calculate wave number for frequency w and given depth
!   根据波浪的色散关系，用二分法计算波数
!-----------------------------------------------------------------------------------------
    REAL FUNCTION Wavenumber(w,Environment)
    IMPLICIT NONE
    REAL :: w
    TYPE(TEnvironment) :: Environment
    REAL :: k0,x0,xg,xd,xc
    INTEGER,PARAMETER :: Nitemx=10000	! 迭代次数上限
    INTEGER :: Nite	! 迭代次数
    Wavenumber=w*w/Environment%g	! 当水深很大时，tanh(kh)=1，波数k0=w**2/g
    x0=Wavenumber*Environment%Depth	! 无量纲参数x0=k0*h=w**2/g*h
    IF ((x0.LE.20.).AND.(x0.GT.0.)) THEN	! 无量纲参数在0到20之间，需要精确求解有限水深方程
        xg=0.	! 区间左端
        xd=x0	! 区间右端
        Nite=0	! 迭代次数
        DO WHILE ((Nite.LT.Nitemx).AND.((x0-xg*TANH(xg))*(x0-xd*TANH(xd)).GT.0.)) ! 确定搜索区间（倍增法））
            xg=xd
            xd=2.*xd
            Nite=Nite+1
        END DO
        Nite=0
        IF (Nite.GE.Nitemx) THEN
            WRITE(*,*) 'Error: unable to find the wavenumber'
            STOP
        END IF
        xc=0.5*(xd+xg)	! 区间中点
        DO WHILE ((Nite.LT.Nitemx).AND.(ABS(xd-xg)/ABS(xc).GE.1.0E-06))	! 采用二分法精确求解
            xc=0.5*(xd+xg)
            IF ((x0-xg*TANH(xg))*(x0-xc*TANH(xc)).GT.0.) THEN
                xg=xc	! 左端同号，左端缩小区间
            ELSE
                xd=xc	! 否则右端缩小区间
            END IF
            Nite=Nite+1
        END DO
        IF (Nite.GE.Nitemx) THEN
            WRITE(*,*) 'Error: unable to find the wavenumber'
            STOP
        END IF  
        Wavenumber=xc/Environment%Depth	! 计算实际波数k=x/h
    END IF
    END FUNCTION Wavenumber
!------------------------------------------------------------------------------------------------------------------------
!   Calculate the complex potential, pressure and fluid velocities for a regular wave eta=sin(k*wbar-wt)
!   这段Fortran代码是计算规则水波（线性波理论）波场参数的子程序。它基于线性波（Airy波）理论，计算给定位置上的波浪速度势、压力和速度分量
!------------------------------------------------------------------------------------------------------------------------
    SUBROUTINE Compute_Wave(k,w,beta,x,y,z,Phi,p,Vx,Vy,Vz,Environment)
    IMPLICIT NONE
    REAL :: k,w,beta,x,y,z
    COMPLEX :: Phi,p,Vx,Vy,Vz
    TYPE(TEnvironment) :: Environment
    REAL :: wbar,CIH,SIH
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)	! 复数i
    wbar=(x-Environment%XEFF)*COS(Beta)+(y-Environment%YEFF)*SIN(Beta)	! 计算点(x,y)在波浪传播方向上的投影距离
    Phi=-II*Environment%g/w*CIH(k,z,Environment%Depth)*CEXP(II*k*wbar)	! 速度势
    p=Environment%rho*Environment%g*CIH(k,z,Environment%Depth)*CEXP(II*k*wbar)	! 压力公式
    Vx=Environment%g/w*k*COS(beta)*CIH(k,z,Environment%Depth)*CEXP(II*k*wbar)	! x方向速度
    Vy=Environment%g/w*k*SIN(beta)*CIH(k,z,Environment%Depth)*CEXP(II*k*wbar)	! y方向速度
    Vz=-II*Environment%g/w*k*SIH(k,z,Environment%Depth)*CEXP(II*k*wbar)	! z方向速度
    END SUBROUTINE Compute_wave

END MODULE 

!   COSH(k*(z+h))/COSH(kh)
    REAL FUNCTION CIH(k,z,h)
    IMPLICIT NONE
    REAL k,z,h
    IF ((k*h.LE.20).AND.(k*h.GT.0.)) THEN	! 有限水深，精确计算
        CIH=COSH(k*(z+h))/COSH(k*h)
    ELSE	! 水深很深，近似计算
        CIH=EXP(k*z)
    ENDIF
    END FUNCTION CIH
!   SINH(k*(z+h))/COSH(kh)
    REAL FUNCTION SIH(k,z,h)
    IMPLICIT NONE
    REAL k,z,h
    IF ((k*h.LE.20).AND.(k*h.GT.0.)) THEN
        SIH=SINH(k*(z+h))/COSH(k*h)
    ELSE
        SIH=EXP(k*z)
    ENDIF
    END FUNCTION SIH
