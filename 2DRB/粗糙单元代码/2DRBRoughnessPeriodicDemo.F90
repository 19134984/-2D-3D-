! 二维粗糙 Rayleigh–Bénard 小算例。左右周期，顶壁、底壁和底部正方形凸起无滑移。
! 流场 D2Q9 BGK + Guo 浮力，温度 D2Q5 BGK。CPU 版，可单文件编译。
! 编译示例：gfortran -O2 2DRBRoughnessPeriodicDemo.F90 -o 2DRBRoughnessPeriodicDemo
! 执行后输出 rough_rb_periodic_history.dat 和 rough_rb_periodic_field.csv。
! 接口参考 Lagrava et al., JCP 231 (2012), Fig. 4–5 及式 (29)–(39)。
! 上下壁带和凸起外侧逐级加密，同层迁移、粗细接口供体和控制面积均按横向周期布置。
module commondata
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none

    integer, parameter :: nx=144, ny=65                 ! 全域等效最细格数；三级时 nx、ny-1 为 4 的倍数
    integer, parameter :: roughnessSideCells=17          ! 居中正方形边长，以最细格距计；设为 0 可作平板对照
    integer, parameter :: nGridLevels=3                  ! 3 为三级加密；1 为全域均匀最细网格对照
    integer, parameter :: fineLayerCells=8               ! 上下壁和凸起外侧的 4 倍加密带宽，以最细格距计
    integer, parameter :: transitionLayerCells=8         ! 2 倍加密过渡带宽，以最细格距计
    integer, parameter :: itc_max=4800                   ! 最细层累计步数，取最粗层步长倍率的整数倍
    integer, parameter :: outputIntervalItc=400
    real(dp), parameter :: Rayleigh=1.0e4_dp, Prandtl=0.71_dp, Mach=0.08_dp
    real(dp), parameter :: Thot=0.5_dp, Tcold=-0.5_dp, Tref=0.5_dp*(Thot+Tcold)
    real(dp), parameter :: temperaturePerturbation=0.005_dp
    logical, parameter :: enableTempNeqFilter=.true.      ! 细到粗时，温度非平衡分量是否做九点等权滤波

    integer, parameter :: lastLevel=nGridLevels-1, coarseStride=2**lastLevel
    integer, parameter :: centeredSpan=nx-roughnessSideCells
    ! 横向 x=ix，凸起两侧壁位于 roughLeft-0.5 与 roughRight-0.5。
    integer, parameter :: roughLeft=(centeredSpan+mod(centeredSpan,2))/2, roughRight=roughLeft+roughnessSideCells
    integer, parameter :: fluidArea=nx*ny-roughnessSideCells**2
    real(dp), parameter :: lengthUnit=real(ny,dp), deltaT=Thot-Tcold
    real(dp), parameter :: freeFallSpeed=Mach/sqrt(3.0_dp)
    real(dp), parameter :: viscosity=freeFallSpeed*lengthUnit*sqrt(Prandtl/Rayleigh)
    real(dp), parameter :: diffusivity=viscosity/Prandtl
    real(dp), parameter :: gBeta=freeFallSpeed**2/(lengthUnit*deltaT)

    integer, parameter :: ex(0:8)=[0,1,0,-1,0,1,-1,-1,1], ey(0:8)=[0,0,1,0,-1,1,1,-1,-1]
    integer, parameter :: opp(0:8)=[0,3,4,1,2,7,8,5,6]
    real(dp), parameter :: wf(0:8)=[4.0_dp/9,1.0_dp/9,1.0_dp/9,1.0_dp/9,1.0_dp/9, &
        1.0_dp/36,1.0_dp/36,1.0_dp/36,1.0_dp/36]
    real(dp), parameter :: wt(0:4)=[1.0_dp/3,1.0_dp/6,1.0_dp/6,1.0_dp/6,1.0_dp/6]
    integer, parameter :: hotWall=-1, coldWall=-2
    integer, parameter :: fromCoarse=-1, fromFine=1
    integer, parameter :: nPacket=18                      ! rho,u,v,T, 9 个流场残差、5 个温度残差

    type grid_level
        integer :: stride, n
        integer :: yBounds(2), notch(3)                  ! 粗域的上下界与凸起切口，均为全局节点下标
        real(dp) :: tauF, tauT
        integer, allocatable :: nodeAt(:,:), ix(:), iy(:), pullFrom(:,:), receiver(:)
        real(dp), allocatable :: area(:), f(:,:), fPost(:,:), g(:,:), gPost(:,:)
    end type grid_level

    type level_interface
        integer, allocatable :: fineTarget(:), coarseDonor(:,:), coarseTarget(:), fineDonor(:,:)
        real(dp), allocatable :: spaceWeight(:,:), coarseHistory(:,:,:)
    end type level_interface

    type(grid_level) :: grid(0:lastLevel)
    type(level_interface) :: coupling(0:lastLevel-1)
    real(dp) :: heatHot=0.0_dp, heatCold=0.0_dp
end module commondata

module solver
    use commondata
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
contains
    logical function is_fluid(x,y)
        integer, intent(in) :: x,y
        integer :: xp

        xp=modulo(x,nx)
        is_fluid=y>=0.and.y<ny.and..not.(xp>=roughLeft.and.xp<roughRight.and.y<roughnessSideCells)
    end function is_fluid

    logical function in_coarse_region(l,x,y,pad,strict)
        integer, intent(in) :: l,x,y,pad
        logical, intent(in) :: strict
        integer :: xp,yb,yt,rl,rr,rt

        xp=modulo(x,nx)
        yb=grid(l)%yBounds(1)+pad
        yt=grid(l)%yBounds(2)-pad
        rl=grid(l)%notch(1)-pad
        rr=grid(l)%notch(2)+pad
        rt=grid(l)%notch(3)+pad
        if (strict) then
            in_coarse_region=y>yb.and.y<yt
            if (roughnessSideCells>0) in_coarse_region=in_coarse_region.and.(xp<rl.or.xp>rr.or.y>rt)
        else
            in_coarse_region=y>=yb.and.y<=yt
            if (roughnessSideCells>0) in_coarse_region=in_coarse_region.and.(xp<=rl.or.xp>=rr.or.y>=rt)
        end if
    end function in_coarse_region

    logical function is_active(l,x,y)
        integer, intent(in) :: l,x,y
        is_active=.false.
        if (.not.is_fluid(x,y)) return
        if (l<lastLevel) then
            if (.not.in_coarse_region(l,x,y,0,.false.)) return
        end if
        if (l>0) then
            ! 细层伸到粗域内一个粗格距，两个接收轮廓之间就是重叠区。
            if (in_coarse_region(l-1,x,y,grid(l-1)%stride,.true.)) return
        end if
        is_active=.true.
    end function is_active

    integer function node_at(l,x,y) result(node)
        integer, intent(in) :: l,x,y
        integer :: stride

        node=0
        if (y<0.or.y>=ny) return
        stride=grid(l)%stride
        if (mod(x,stride)/=0.or.mod(y,stride)/=0) return
        ! 迁移和双向接口共用这一周期映射，跨接缝时分布函数方向保持原 k。
        node=grid(l)%nodeAt(modulo(x,nx)/stride,y/stride)
    end function node_at

    subroutine build_grid(l)
        integer, intent(in) :: l
        integer :: i,j,n,s,band,nxLevel,nyLevel

        s=2**(lastLevel-l)
        grid(l)%stride=s
        grid(l)%tauF=0.5_dp+3.0_dp*viscosity/s
        grid(l)%tauT=0.5_dp+3.0_dp*diffusivity/s
        if (l<lastLevel) then
            band=fineLayerCells+(lastLevel-1-l)*transitionLayerCells
            band=band+modulo(-band,s)
            grid(l)%yBounds=[band,ny-1-band]
            ! 切口向外对齐本级节点，两侧保持关于 x=nx/2 镜像。
            grid(l)%notch=[roughLeft-modulo(roughLeft,s)-band, &
                roughRight-1+modulo(1-roughRight,s)+band, &
                roughnessSideCells-1+modulo(1-roughnessSideCells,s)+band]
        end if

        nxLevel=nx/s-1                               ! 横向下标只存一个周期，不额外存 x=nx 的副本
        nyLevel=(ny-1)/s
        allocate(grid(l)%nodeAt(0:nxLevel,0:nyLevel),source=0)
        n=0
        do j=0,nyLevel
            do i=0,nxLevel
                if (.not.is_active(l,i*s,j*s)) cycle
                n=n+1
                grid(l)%nodeAt(i,j)=n
            end do
        end do
        if (n==0) error stop 'Empty level. Increase domain size or reduce the refinement widths.'
        grid(l)%n=n
        allocate(grid(l)%ix(n),grid(l)%iy(n),grid(l)%area(n))
        allocate(grid(l)%pullFrom(0:8,n),grid(l)%receiver(n))
        allocate(grid(l)%f(0:8,n),grid(l)%fPost(0:8,n),grid(l)%g(0:4,n),grid(l)%gPost(0:4,n))
        do j=0,nyLevel
            do i=0,nxLevel
                n=grid(l)%nodeAt(i,j)
                if (n==0) cycle
                grid(l)%ix(n)=i*s
                grid(l)%iy(n)=j*s
            end do
        end do
    end subroutine build_grid

    integer function wall_kind(y)
        integer, intent(in) :: y
        if (y>=ny) then
            wall_kind=coldWall
        else
            wall_kind=hotWall                         ! 底板和正方形凸起三个外露面同温
        end if
    end function wall_kind

    subroutine build_links(l)
        integer, intent(in) :: l
        integer :: n,k,x,y,s,src,side

        s=grid(l)%stride
        grid(l)%receiver=0
        do n=1,grid(l)%n
            do k=0,8
                x=grid(l)%ix(n)-s*ex(k)
                y=grid(l)%iy(n)-s*ey(k)
                src=node_at(l,x,y)
                if (.not.is_fluid(x,y)) then
                    if (l/=lastLevel) error stop 'A physical wall is not covered by the finest level.'
                    src=wall_kind(y)
                end if
                grid(l)%pullFrom(k,n)=src
                if (src/=0) cycle
                side=0
                if (l>0) then
                    if (in_coarse_region(l-1,x,y,grid(l-1)%stride,.true.)) side=fromCoarse
                end if
                if (l<lastLevel) then
                    if (.not.in_coarse_region(l,x,y,0,.false.)) then
                        if (side/=0) error stop 'Two neighboring interfaces touch.'
                        side=fromFine
                    end if
                end if
                if (side==0) error stop 'Missing lattice link has no interface owner.'
                if (grid(l)%receiver(n)/=0.and.grid(l)%receiver(n)/=side) &
                    error stop 'An interface node would be written by two levels.'
                grid(l)%receiver(n)=side
            end do
            if (grid(l)%receiver(n)/=0.and.any(grid(l)%pullFrom(:,n)<0)) &
                error stop 'An interface node also has a physical wall link.'
        end do
    end subroutine build_links

    integer function coarse_donor(l,x,y) result(node)
        integer, intent(in) :: l,x,y
        integer :: s

        node=node_at(l,x,y)
        if (node==0) return
        s=grid(l)%stride
        if (grid(l)%receiver(node)/=0.or..not.in_coarse_region(l,x,y,s,.false.).or. &
            in_coarse_region(l,x,y,s,.true.)) node=0
    end function coarse_donor

    subroutine coarse_stencil(l,x,y,donor,w)
        integer, intent(in) :: l,x,y
        integer, intent(out) :: donor(4)
        real(dp), intent(out) :: w(4)
        integer, parameter :: offset(4)=[-3,-1,1,3]
        integer :: s,dx,dy,k

        s=grid(l)%stride
        dx=mod(x,s)
        dy=mod(y,s)
        if (dx==0.and.dy==0) then
            donor=coarse_donor(l,x,y)
            if (donor(1)==0) error stop 'No complete coincident C2F donor.'
            w=[1.0_dp,0.0_dp,0.0_dp,0.0_dp]
            return
        end if
        if (dx+dy/=s/2) error stop 'A hanging node must be on a straight interface segment.'
        do k=1,4
            donor(k)=coarse_donor(l,x+offset(k)*dx,y+offset(k)*dy)
        end do
        if (any(donor(2:3)==0)) error stop 'Missing bracketing C2F donors.'
        if (donor(1)>0.and.donor(4)>0) then
            w=[-1.0_dp,9.0_dp,9.0_dp,-1.0_dp]/16.0_dp   ! JCP 2012 式 (38)
        else if (donor(1)>0) then
            w=[-1.0_dp,6.0_dp,3.0_dp,0.0_dp]/8.0_dp    ! 端点单边三点，式 (39) 的镜像
            donor(4)=donor(2)
        else if (donor(4)>0) then
            w=[0.0_dp,3.0_dp,6.0_dp,-1.0_dp]/8.0_dp
            donor(1)=donor(2)
        else
            error stop 'Interface segment is too short for the three-point end stencil.'
        end if
    end subroutine coarse_stencil

    subroutine build_interface(l)
        integer, intent(in) :: l
        integer :: n,k,m,s,x,y,src,nC2F,nF2C

        nC2F=count(grid(l+1)%receiver==fromCoarse)
        nF2C=count(grid(l)%receiver==fromFine)
        if (min(nC2F,nF2C)==0) error stop 'An adjacent-level interface is empty.'
        allocate(coupling(l)%fineTarget(nC2F),coupling(l)%coarseDonor(4,nC2F))
        allocate(coupling(l)%spaceWeight(4,nC2F),coupling(l)%coarseHistory(nPacket,nC2F,2))
        allocate(coupling(l)%coarseTarget(nF2C),coupling(l)%fineDonor(0:8,nF2C))
        m=0
        do n=1,grid(l+1)%n
            if (grid(l+1)%receiver(n)/=fromCoarse) cycle
            m=m+1
            coupling(l)%fineTarget(m)=n
            x=grid(l+1)%ix(n)
            y=grid(l+1)%iy(n)
            call coarse_stencil(l,x,y,coupling(l)%coarseDonor(:,m),coupling(l)%spaceWeight(:,m))
        end do
        s=grid(l+1)%stride
        m=0
        do n=1,grid(l)%n
            if (grid(l)%receiver(n)/=fromFine) cycle
            m=m+1
            coupling(l)%coarseTarget(m)=n
            x=grid(l)%ix(n)
            y=grid(l)%iy(n)
            do k=0,8
                src=node_at(l+1,x+s*ex(k),y+s*ey(k))
                if (src==0) error stop 'The F2C nine-point stencil intersects an inactive node.'
                if (grid(l+1)%receiver(src)/=0) error stop 'The F2C filter needs nine complete fine nodes.'
                coupling(l)%fineDonor(k,m)=src
            end do
        end do
        write(*,'(a,i0,a,i0,a,i0,a,i0)') 'L',l,' <-> L',l+1,': C2F=',nC2F,', F2C=',nF2C
    end subroutine build_interface

    real(dp) function region_area(l,xa,xb,ya,yb) result(area)
        integer, intent(in) :: l
        real(dp), intent(in) :: xa,xb,ya,yb
        real(dp) :: pad,x1,x2,y1,y2,rl,rr,rt,notchWidth

        ! 积分分界取两条接收轮廓的中线。格心控制面积在该轮廓处切分。
        pad=0.5_dp*grid(l)%stride
        y1=max(ya,grid(l)%yBounds(1)+0.5_dp+pad)
        y2=min(yb,grid(l)%yBounds(2)+0.5_dp-pad)
        area=(xb-xa)*max(0.0_dp,y2-y1)
        if (roughnessSideCells==0) return
        rl=grid(l)%notch(1)-pad
        rr=grid(l)%notch(2)+pad
        rt=grid(l)%notch(3)+0.5_dp+pad
        notchWidth=xb-xa
        if (rr-rl<nx) then
            ! 接缝上的单元横跨两个周期截面，用切口及其右侧周期映像裁剪宽度。
            x1=modulo(xa,real(nx,dp))
            x2=x1+xb-xa
            notchWidth=max(0.0_dp,min(x2,rr)-max(x1,rl))+max(0.0_dp,min(x2,rr+nx)-max(x1,rl+nx))
        end if
        area=area-notchWidth*max(0.0_dp,min(y2,rt)-y1)
    end function region_area

    subroutine build_owned_areas()
        integer :: l,n
        real(dp) :: total,x,y,h,area

        total=0.0_dp
        do l=0,lastLevel
            h=0.5_dp*grid(l)%stride
            do n=1,grid(l)%n
                x=real(grid(l)%ix(n),dp)
                y=grid(l)%iy(n)+0.5_dp
                area=1.0_dp
                if (l<lastLevel) area=region_area(l,x-h,x+h,y-h,y+h)
                if (l>0) area=area-region_area(l-1,x-h,x+h,y-h,y+h)
                if (area<0.0_dp) error stop 'The integration regions must be nested.'
                if (area>0.0_dp.and.grid(l)%receiver(n)/=0) error stop 'An interface receiver owns fluid area.'
                grid(l)%area(n)=area
                total=total+area
            end do
        end do
        if (abs(total-fluidArea)>epsilon(total)*fluidArea) error stop 'Owned areas do not cover the fluid domain.'
    end subroutine build_owned_areas

    pure function equilibrium(rho,u,v) result(feq)
        real(dp), intent(in) :: rho,u,v
        real(dp) :: feq(0:8),cu(0:8)

        cu=ex*u+ey*v
        feq=wf*rho*(1.0_dp+3.0_dp*cu+4.5_dp*cu**2-1.5_dp*(u*u+v*v))
    end function equilibrium

    pure function equilibriumT(T,u,v) result(geq)
        real(dp), intent(in) :: T,u,v
        real(dp) :: geq(0:4)

        geq=wt*T*(1.0_dp+3.0_dp*(ex(0:4)*u+ey(0:4)*v))
    end function equilibriumT

    pure function forcing(u,v,Fy) result(source)
        real(dp), intent(in) :: u,v,Fy
        real(dp) :: source(0:8)

        source=wf*(3.0_dp*(ey-v)+9.0_dp*(ex*u+ey*v)*ey)*Fy
    end function forcing

    pure real(dp) function buoyancy(stride,rho,T) result(Fy)
        integer, intent(in) :: stride
        real(dp), intent(in) :: rho,T

        Fy=rho*gBeta*(T-Tref)*stride                   ! 格子力按本级时间步换算
    end function buoyancy

    pure subroutine macro(stride,f,g,rho,u,v,T,Fy)
        integer, intent(in) :: stride
        real(dp), intent(in) :: f(0:8),g(0:4)
        real(dp), intent(out) :: rho,u,v,T,Fy

        rho=sum(f)
        T=sum(g)
        Fy=buoyancy(stride,rho,T)
        u=sum(ex*f)/rho
        v=(sum(ey*f)+0.5_dp*Fy)/rho
    end subroutine macro

    subroutine initial()
        integer :: l,n
        real(dp), parameter :: pi=acos(-1.0_dp)
        real(dp) :: x,y,T,Fy
        integer :: hotLinks,coldLinks

        if (nGridLevels<1.or.nGridLevels>3) error stop 'Use one, two or three grid levels.'
        if (min(nx,ny)<5.or.roughnessSideCells<0.or.roughnessSideCells>=min(nx,ny)) &
            error stop 'Invalid cavity or roughness size.'
        if (roughnessSideCells>0.and.mod(centeredSpan,2)==0) &
            error stop 'The centered square must end on finest cell faces.'
        if (mod(nx,coarseStride)/=0.or.mod(ny-1,coarseStride)/=0) &
            error stop 'nx and ny-1 must be multiples of the coarsest spacing.'
        if (lastLevel>0.and.nx/coarseStride<4) &
            error stop 'Cubic interpolation requires at least four nodes per periodic coarse row.'
        if (itc_max<1.or.outputIntervalItc<1) error stop 'Run and output intervals must be positive.'
        if (mod(itc_max,coarseStride)/=0.or.mod(outputIntervalItc,coarseStride)/=0) &
            error stop 'Run and output intervals must end at synchronized steps.'

        do l=0,lastLevel
            call build_grid(l)
            call build_links(l)
            if (l>0) call build_interface(l-1)
        end do
        call build_owned_areas()

        hotLinks=count(grid(lastLevel)%pullFrom(1:4,:)==hotWall)
        coldLinks=count(grid(lastLevel)%pullFrom(1:4,:)==coldWall)
        if (hotLinks/=nx+2*roughnessSideCells.or.coldLinks/=nx) &
            error stop 'Thermal wall-link count disagrees with the physical boundary lengths.'
        write(*,'(a,2(i0,1x),a,i0,a,i0)') 'Periodic fine equivalent nx, ny: ',nx,ny, &
            ' square side: ',roughnessSideCells,' fluid area: ',fluidArea
        write(*,'(a,2(1x,i0))') 'Thermal links (hot, cold):',hotLinks,coldLinks
        do l=0,lastLevel
            write(*,'(a,i0,a,i0,a,i0,a,2(1x,f10.6))') 'L',l,' spacing=',grid(l)%stride, &
                ' nodes=',grid(l)%n,' tauF/tauT=',grid(l)%tauF,grid(l)%tauT
            do n=1,grid(l)%n
                x=real(grid(l)%ix(n),dp)/nx
                y=(grid(l)%iy(n)+0.5_dp)/ny
                T=Thot-deltaT*y+temperaturePerturbation*deltaT*cos(2.0_dp*pi*x)*sin(pi*y)
                Fy=buoyancy(grid(l)%stride,1.0_dp,T)
                grid(l)%f(:,n)=equilibrium(1.0_dp,0.0_dp,0.0_dp)-0.5_dp*forcing(0.0_dp,0.0_dp,Fy)
                grid(l)%g(:,n)=equilibriumT(T,0.0_dp,0.0_dp)
            end do
        end do
    end subroutine initial

    subroutine collision(l)
        integer, intent(in) :: l
        integer :: n,s
        real(dp) :: rho,u,v,T,Fy,omegaF,omegaT

        s=grid(l)%stride
        omegaF=1.0_dp/grid(l)%tauF
        omegaT=1.0_dp/grid(l)%tauT
        do n=1,grid(l)%n
            call macro(s,grid(l)%f(:,n),grid(l)%g(:,n),rho,u,v,T,Fy)
            grid(l)%fPost(:,n)=(1.0_dp-omegaF)*grid(l)%f(:,n)+omegaF*equilibrium(rho,u,v) &
                +(1.0_dp-0.5_dp*omegaF)*forcing(u,v,Fy)
            grid(l)%gPost(:,n)=(1.0_dp-omegaT)*grid(l)%g(:,n)+omegaT*equilibriumT(T,u,v)
        end do
    end subroutine collision

    subroutine streaming(l)
        integer, intent(in) :: l
        integer :: n,k,src

        do n=1,grid(l)%n
            if (grid(l)%receiver(n)/=0) cycle             ! 该节点的全部方向稍后由相邻层重建
            do k=0,8
                src=grid(l)%pullFrom(k,n)
                if (src<=0) cycle
                grid(l)%f(k,n)=grid(l)%fPost(k,src)
                if (k<=4) grid(l)%g(k,n)=grid(l)%gPost(k,src)
            end do
        end do
    end subroutine streaming

    subroutine bounceback()
        integer :: n,k,wall
        real(dp) :: outgoing

        heatHot=0.0_dp
        heatCold=0.0_dp
        do n=1,grid(lastLevel)%n
            do k=1,8
                wall=grid(lastLevel)%pullFrom(k,n)
                if (wall<0) grid(lastLevel)%f(k,n)=grid(lastLevel)%fPost(opp(k),n)
            end do
            do k=1,4
                wall=grid(lastLevel)%pullFrom(k,n)
                if (wall>=0) cycle
                outgoing=grid(lastLevel)%gPost(opp(k),n)
                select case (wall)
                case (hotWall)
                    grid(lastLevel)%g(k,n)=2.0_dp*wt(k)*Thot-outgoing
                    heatHot=heatHot+grid(lastLevel)%g(k,n)-outgoing
                case (coldWall)
                    grid(lastLevel)%g(k,n)=2.0_dp*wt(k)*Tcold-outgoing
                    heatCold=heatCold+outgoing-grid(lastLevel)%g(k,n)
                end select
            end do
        end do
    end subroutine bounceback

    function pack_node(l,n) result(packet)
        integer, intent(in) :: l,n
        real(dp) :: packet(nPacket),rho,u,v,T,Fy

        call macro(grid(l)%stride,grid(l)%f(:,n),grid(l)%g(:,n),rho,u,v,T,Fy)
        packet(1:4)=[rho,u,v,T]
        ! Guo 离散分布的非平衡态带有 -F/2 的一阶矩。先补回半步源项，
        ! 再按 tau*dt 缩放零质量、零动量矩的残差，重建时扣除目标层的半步源项。
        packet(5:13)=grid(l)%f(:,n)-equilibrium(rho,u,v)+0.5_dp*forcing(u,v,Fy)
        packet(14:18)=grid(l)%g(:,n)-equilibriumT(T,u,v)
    end function pack_node

    subroutine unpack_node(l,n,packet,scaleF,scaleT)
        integer, intent(in) :: l,n
        real(dp), intent(in) :: packet(nPacket),scaleF,scaleT
        real(dp) :: rho,u,v,T,Fy

        rho=packet(1)
        u=packet(2)
        v=packet(3)
        T=packet(4)
        Fy=buoyancy(grid(l)%stride,rho,T)
        grid(l)%f(:,n)=equilibrium(rho,u,v)+scaleF*packet(5:13)-0.5_dp*forcing(u,v,Fy)
        grid(l)%g(:,n)=equilibriumT(T,u,v)+scaleT*packet(14:18)
    end subroutine unpack_node

    subroutine save_coarse_history(l,slot)
        integer, intent(in) :: l,slot
        integer :: n,k
        real(dp) :: packet(nPacket)

        do n=1,size(coupling(l)%fineTarget)
            packet=0.0_dp
            do k=1,4
                if (abs(coupling(l)%spaceWeight(k,n))<epsilon(1.0_dp)) cycle
                packet=packet+coupling(l)%spaceWeight(k,n)*pack_node(l,coupling(l)%coarseDonor(k,n))
            end do
            ! 时空插值对 packet 都是线性的。先存各细接收点在粗步两端的空间插值。
            coupling(l)%coarseHistory(:,n,slot)=packet
        end do
    end subroutine save_coarse_history

    subroutine coarse_to_fine(l,childStep)
        integer, intent(in) :: l,childStep
        integer :: n
        real(dp) :: a,scaleF,scaleT,packet(nPacket)

        a=0.5_dp*childStep
        scaleF=0.5_dp*grid(l+1)%tauF/grid(l)%tauF
        scaleT=0.5_dp*grid(l+1)%tauT/grid(l)%tauT
        do n=1,size(coupling(l)%fineTarget)
            packet=(1.0_dp-a)*coupling(l)%coarseHistory(:,n,1)+a*coupling(l)%coarseHistory(:,n,2)
            call unpack_node(l+1,coupling(l)%fineTarget(n),packet,scaleF,scaleT)
        end do
    end subroutine coarse_to_fine

    subroutine fine_to_coarse(l)
        integer, intent(in) :: l
        integer :: n,k
        real(dp) :: packet(nPacket),neighbor(nPacket),scaleF,scaleT
        real(dp) :: residualF(9),residualT(5)

        scaleF=2.0_dp*grid(l)%tauF/grid(l+1)%tauF
        scaleT=2.0_dp*grid(l)%tauT/grid(l+1)%tauT
        do n=1,size(coupling(l)%coarseTarget)
            packet=pack_node(l+1,coupling(l)%fineDonor(0,n))
            residualF=packet(5:13)
            residualT=packet(14:18)
            do k=1,8
                neighbor=pack_node(l+1,coupling(l)%fineDonor(k,n))
                residualF=residualF+neighbor(5:13)
                if (enableTempNeqFilter) residualT=residualT+neighbor(14:18)
            end do
            packet(5:13)=residualF/9.0_dp
            if (enableTempNeqFilter) packet(14:18)=residualT/9.0_dp
            call unpack_node(l,coupling(l)%coarseTarget(n),packet,scaleF,scaleT)
        end do
    end subroutine fine_to_coarse

    recursive subroutine advance_multilevel(l)
        integer, intent(in) :: l
        integer :: childStep

        if (l<lastLevel) call save_coarse_history(l,1)
        call collision(l)
        call streaming(l)
        if (l==lastLevel) then
            call bounceback()
        else
            ! 下一级所需的供体已迁移完整。L1 向 L2 供数时不读取 L1 的 L0 接收点。
            call save_coarse_history(l,2)
            do childStep=1,2
                call advance_multilevel(l+1)
                call coarse_to_fine(l,childStep)
            end do
            call fine_to_coarse(l)
        end if
    end subroutine advance_multilevel

    subroutine calNuRe(itc,history)
        integer, intent(in) :: itc,history
        integer :: l,n
        real(dp) :: rho,u,v,T,Fy,area,mass,velocity2,maxSpeed2,Tmin,Tmax,NuHot,NuCold,ReVolRMS,tff

        mass=0.0_dp
        velocity2=0.0_dp
        maxSpeed2=0.0_dp
        Tmin=huge(1.0_dp)
        Tmax=-Tmin
        do l=0,lastLevel
            if (.not.all(ieee_is_finite(grid(l)%f)).or..not.all(ieee_is_finite(grid(l)%g))) &
                error stop 'Nonfinite distribution detected.'
            do n=1,grid(l)%n
                if (sum(grid(l)%f(:,n))<=0.0_dp) error stop 'Nonpositive density detected.'
                area=grid(l)%area(n)
                if (area<=0.0_dp) cycle
                call macro(grid(l)%stride,grid(l)%f(:,n),grid(l)%g(:,n),rho,u,v,T,Fy)
                mass=mass+area*rho
                velocity2=velocity2+area*(u*u+v*v)
                maxSpeed2=max(maxSpeed2,u*u+v*v)
                Tmin=min(Tmin,T)
                Tmax=max(Tmax,T)
            end do
        end do
        tff=itc*freeFallSpeed/lengthUnit
        ! 边界入/出热通量分别含热底板及凸起三面、冷顶板，均用底板投影宽度 nx 归一。
        NuHot=heatHot*lengthUnit/(nx*diffusivity*deltaT)
        NuCold=heatCold*lengthUnit/(nx*diffusivity*deltaT)
        ReVolRMS=lengthUnit*sqrt(velocity2/fluidArea)/viscosity
        write(history,'(i8,8(1x,es23.15e3))') itc,tff,NuHot,NuCold,ReVolRMS,mass/fluidArea-1.0_dp, &
            Tmin,Tmax,sqrt(3.0_dp*maxSpeed2)
        write(*,'(a,i0,a,f8.4,3(a,f9.4),a,es12.4)') 'itc=',itc,' t_ff=',tff, &
            ' NuHot=',NuHot,' NuCold=',NuCold,' ReRMS=',ReVolRMS,' mass drift=',mass/fluidArea-1.0_dp
    end subroutine calNuRe

    subroutine output_field()
        integer :: out,l,n
        real(dp) :: rho,u,v,T,Fy

        ! x,y,dx 与 area 分别以最细格距、最细单元面积为单位；x=0 与 x=nx 是同一截面。
        ! area=0 为重叠区节点。
        open(newunit=out,file='rough_rb_periodic_field.csv',status='replace',action='write')
        write(out,'(a)') 'level,x,y,dx,area,rho,u,v,T'
        do l=0,lastLevel
            do n=1,grid(l)%n
                call macro(grid(l)%stride,grid(l)%f(:,n),grid(l)%g(:,n),rho,u,v,T,Fy)
                write(out,'(i0,8(",",es23.15e3))') l,real(grid(l)%ix(n),dp),grid(l)%iy(n)+0.5_dp, &
                    real(grid(l)%stride,dp),grid(l)%area(n),rho,u,v,T
            end do
        end do
        close(out)
    end subroutine output_field
end module solver

program main
    use solver
    implicit none
    integer :: itc,history

    call initial()
    open(newunit=history,file='rough_rb_periodic_history.dat',status='replace',action='write')
    write(history,'(a)') '# fine_step t_ff NuHot NuCold ReVolRMS mass_relative_drift Tmin Tmax maxMach'
    do itc=coarseStride,itc_max,coarseStride
        call advance_multilevel(0)
        if (mod(itc,outputIntervalItc)==0.or.itc==itc_max) call calNuRe(itc,history)
    end do
    close(history)
    call output_field()
end program main
