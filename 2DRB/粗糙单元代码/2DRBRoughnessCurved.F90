! 二维 Rayleigh–Bénard 对流，下方为恒温正弦/余弦曲面，顶部平直，左右无滑移、绝热。
! CPU 单文件版。沿用 2DRBRoughnessDemo 的 BGK、Guo 浮力与 2:1 网格耦合。
! 下方曲面采用 BFL (2001) 线性反弹与 Li et al. (2013) Dirichlet Scheme 2。
! 热边界的起步稳定性随 q 和 tauT 变化。默认参数已检查正弦、余弦两种相位。
! 编译：gfortran -O2 2DRBRoughnessCurved.F90 -o rough_curved
! 在运行目录写出 rough_rb_curved_history.dat、_field.csv 和 _wall_links.csv。
module commondata
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none

    integer, parameter :: nx=145, ny=65                 ! 全域等效最细格数；三级时 nx-1、ny-1 为 4 的倍数
    real(dp), parameter :: pi=acos(-1.0_dp)
    real(dp), parameter :: bottomMean=0.0_dp              ! 底壁基准高度 y0，以最细格距计
    real(dp), parameter :: roughnessAmplitude=4.25_dp     ! A，波峰到波谷为 2A；A=0 为平底
    real(dp), parameter :: roughnessWavelength=real(nx,dp)/3.0_dp  ! 波长 lambda，默认全宽 3 个波
    real(dp), parameter :: roughnessPhase=0.0_dp           ! phi，0 为余弦，-pi/2 为正弦
    real(dp), parameter :: xOffset=0.5_dp                  ! 首列格心 x；横向范围 [0,nx]
    logical, parameter :: periodicX=.false.             ! 本文件固定的左右边界类型
    integer, parameter :: nGridLevels=3                  ! 3 为三级加密；1 为全域均匀最细网格对照
    integer, parameter :: fineLayerCells=8               ! 波峰以上及平壁的最细带宽，以最细格距计
    integer, parameter :: transitionLayerCells=8         ! 2 倍加密过渡带宽，以最细格距计
    integer, parameter :: itc_max=4800                   ! 最细层累计步数，取最粗层步长倍率的整数倍
    integer, parameter :: outputIntervalItc=400
    real(dp), parameter :: Rayleigh=1.0e4_dp, Prandtl=0.71_dp, Mach=0.15_dp ! 默认令最细层 tauT 约 0.700
    real(dp), parameter :: Thot=0.5_dp, Tcold=-0.5_dp, Tref=0.5_dp*(Thot+Tcold)
    real(dp), parameter :: temperaturePerturbation=0.005_dp
    logical, parameter :: enableTempNeqFilter=.true.      ! 细到粗时，温度非平衡分量是否做九点等权滤波

    integer, parameter :: lastLevel=nGridLevels-1, coarseStride=2**lastLevel
    real(dp), parameter :: topHeight=real(ny,dp), crestHeight=bottomMean+roughnessAmplitude
    integer, parameter :: bottomGridIndex=min(0,floor(bottomMean-roughnessAmplitude)-3) ! 波谷下留三层固体
    real(dp), parameter :: geometryTol=64.0_dp*epsilon(1.0_dp)*max(topHeight,1.0_dp, &
        abs(bottomMean)+abs(roughnessAmplitude))
    real(dp), parameter :: qTol=64.0_dp*epsilon(1.0_dp)
    real(dp), parameter :: lengthUnit=topHeight-bottomMean, deltaT=Thot-Tcold ! Ra、Nu、Re 的 H_ref

    real(dp), parameter :: freeFallSpeed=Mach/sqrt(3.0_dp)
    real(dp), parameter :: viscosity=freeFallSpeed*lengthUnit*sqrt(Prandtl/Rayleigh)
    real(dp), parameter :: diffusivity=viscosity/Prandtl
    real(dp), parameter :: gBeta=freeFallSpeed**2/(lengthUnit*deltaT)

    integer, parameter :: ex(0:8)=[0,1,0,-1,0,1,-1,-1,1], ey(0:8)=[0,0,1,0,-1,1,1,-1,-1]
    integer, parameter :: opp(0:8)=[0,3,4,1,2,7,8,5,6]
    real(dp), parameter :: wf(0:8)=[4.0_dp/9,1.0_dp/9,1.0_dp/9,1.0_dp/9,1.0_dp/9, &
        1.0_dp/36,1.0_dp/36,1.0_dp/36,1.0_dp/36]
    real(dp), parameter :: wt(0:4)=[1.0_dp/3,1.0_dp/6,1.0_dp/6,1.0_dp/6,1.0_dp/6]
    integer, parameter :: hotWall=-1, coldWall=-2, adiabaticWall=-3
    integer, parameter :: fromCoarse=-1, fromFine=1
    integer, parameter :: nPacket=18                      ! rho,u,v,T, 9 个流场残差、5 个温度残差

    type grid_level
        integer :: stride, n
        integer :: box(4)
        real(dp) :: tauF, tauT
        integer, allocatable :: nodeAt(:,:), ix(:), iy(:), pullFrom(:,:), receiver(:)
        real(dp), allocatable :: area(:), f(:,:), fPost(:,:), g(:,:), gPost(:,:)
    end type grid_level

    type level_interface
        integer, allocatable :: fineTarget(:), coarseDonor(:,:), coarseTarget(:), fineDonor(:,:)
        real(dp), allocatable :: spaceWeight(:,:), coarseHistory(:,:,:)
    end type level_interface

    type wall_link
        integer :: node, k, wall, ff                    ! k 是待填入方向；ff=0 表示反向供体不可用
        real(dp) :: q, incoming
    end type wall_link

    type(wall_link), allocatable :: flowWalls(:), thermalWalls(:)
    real(dp) :: fluidArea, previousHeat, wallHeatSinceOutput=0.0_dp
    integer :: previousOutputItc=0
    type(grid_level) :: grid(0:lastLevel)
    type(level_interface) :: coupling(0:lastLevel-1)
    real(dp) :: heatHot=0.0_dp, heatCold=0.0_dp
end module commondata

module solver
    use commondata
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
contains
    pure real(dp) function bottom_height(x)
        real(dp), intent(in) :: x
        real(dp), parameter :: waveNumber=2.0_dp*acos(-1.0_dp)/roughnessWavelength

        bottom_height=bottomMean+roughnessAmplitude*cos(waveNumber*x+roughnessPhase)
    end function bottom_height

    pure real(dp) function bottom_slope(x)
        real(dp), intent(in) :: x
        real(dp), parameter :: waveNumber=2.0_dp*acos(-1.0_dp)/roughnessWavelength

        bottom_slope=-roughnessAmplitude*waveNumber*sin(waveNumber*x+roughnessPhase)
    end function bottom_slope

    subroutine curved_cut(x,y,dx,dy,limit,q)
        integer, intent(in) :: x,y,dx,dy
        real(dp), intent(in) :: limit
        real(dp), intent(out) :: q
        real(dp), parameter :: pi=acos(-1.0_dp), period=2.0_dp*pi, waveNumber=period/roughnessWavelength
        real(dp), parameter :: qTol=64.0_dp*epsilon(1.0_dp)
        real(dp) :: xf,yf,theta,dtheta,derivativeAmplitude,criticalSine,criticalAngle(2),nextCritical(2),step
        real(dp) :: a,b,fa,fb,lo,hi,mid,fmid
        integer :: iteration

        xf=real(x,dp)+xOffset
        yf=real(y,dp)+0.5_dp
        q=0.0_dp
        if (min(yf,yf+limit*dy)>bottomMean+roughnessAmplitude+geometryTol) return

        ! 跨周期端点的连线使用展开的 x。按高度差函数的驻点切分后，每段单调。
        ! 驻点满足 dy+A*dtheta*sin(theta)=0，检查分段端点可识别内部穿越和切触。
        theta=waveNumber*xf+roughnessPhase
        dtheta=waveNumber*dx
        derivativeAmplitude=roughnessAmplitude*dtheta
        nextCritical=huge(1.0_dp)
        step=0.0_dp
        if (abs(derivativeAmplitude)>0.0_dp) then
            if (abs(real(dy,dp))<=abs(derivativeAmplitude)) then
                criticalSine=-real(dy,dp)/derivativeAmplitude
                criticalAngle(1)=asin(criticalSine)
                criticalAngle(2)=pi-criticalAngle(1)
                step=period/abs(dtheta)
                if (dtheta>0.0_dp) then
                    nextCritical=modulo(criticalAngle-theta,period)/dtheta
                else
                    nextCritical=modulo(theta-criticalAngle,period)/abs(dtheta)
                end if
                where (nextCritical<=qTol) nextCritical=nextCritical+step
            end if
        end if

        a=0.0_dp
        fa=link_gap(a)
        if (fa<=geometryTol) call invalid_cut('Start node on or below the wall',a)
        do
            b=min(limit,minval(nextCritical))
            fb=link_gap(b)
            if (abs(fb)<=geometryTol) then
                if (any(abs(b-nextCritical)<=qTol)) call invalid_cut('Tangential or unresolved intersection',b)
                if (limit>=1.0_dp-qTol) call invalid_cut('Neighbor node on the wall',b)
                ! 曲面与侧壁的交点恰在半程时，采用底壁条件。
                if (q>0.0_dp) call invalid_cut('Multiple intersections with the bottom',b)
                q=limit
            else if ((fa>0.0_dp).neqv.(fb>0.0_dp)) then
                if (q>0.0_dp) call invalid_cut('Multiple intersections with the bottom',b)
                if (abs(derivativeAmplitude)<=tiny(1.0_dp)) then
                    q=a+(b-a)*fa/(fa-fb)
                else
                    lo=a
                    hi=b
                    do iteration=1,52
                        mid=0.5_dp*(lo+hi)
                        fmid=link_gap(mid)
                        if (fmid>0.0_dp) then
                            lo=mid
                        else
                            hi=mid
                        end if
                    end do
                    q=0.5_dp*(lo+hi)
                end if
                if (q<=qTol.or.q>=1.0_dp-qTol) call invalid_cut('Intersection too close to a lattice node',q)
            end if
            if (b>=limit) exit
            a=b
            fa=fb
            where (nextCritical<=b+qTol) nextCritical=nextCritical+step
        end do

    contains

        pure real(dp) function link_gap(s)
            real(dp), intent(in) :: s

            link_gap=yf+s*dy-bottom_height(xf+s*dx)
        end function link_gap

        subroutine invalid_cut(reason,s)
            character(len=*), intent(in) :: reason
            real(dp), intent(in) :: s

            write(*,'(a,a,a,4(1x,i0),a,es20.12)') 'Invalid bottom link: ',reason, &
                ' (ix, iy, dx, dy)',x,y,dx,dy,' near q=',s
            error stop 'Adjust the wall phase or resolve the curvature on a finer lattice.'
        end subroutine invalid_cut
    end subroutine curved_cut

    logical function is_fluid(x,y)
        integer, intent(in) :: x,y

        is_fluid=.false.
        if (y<bottomGridIndex.or.y>=ny) return
        if (.not.periodicX.and.(x<0.or.x>=nx)) return
        is_fluid=y+0.5_dp-bottom_height(real(modulo(x,nx),dp)+xOffset)>geometryTol
    end function is_fluid

    logical function in_coarse_region(l,x,y,pad,strict)
        integer, intent(in) :: l,x,y,pad
        logical, intent(in) :: strict
        integer :: xl,xr,yb,yt

        xl=grid(l)%box(1)+pad
        xr=grid(l)%box(2)-pad
        yb=grid(l)%box(3)+pad
        yt=grid(l)%box(4)-pad
        if (strict) then
            in_coarse_region=x>xl.and.x<xr.and.y>yb.and.y<yt
        else
            in_coarse_region=x>=xl.and.x<=xr.and.y>=yb.and.y<=yt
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
        if (y<bottomGridIndex.or.y>=ny) return
        if (.not.periodicX.and.(x<0.or.x>=nx)) return
        stride=grid(l)%stride
        if (mod(x,stride)/=0.or.mod(y,stride)/=0) return
        if (y/stride<lbound(grid(l)%nodeAt,2)) return
        node=grid(l)%nodeAt(x/stride,y/stride)
    end function node_at

    subroutine build_grid(l)
        integer, intent(in) :: l
        integer :: i,j,n,s,band,lowerBand,nxLevel,nyLevel,nyLow

        s=2**(lastLevel-l)
        grid(l)%stride=s
        grid(l)%tauF=0.5_dp+3.0_dp*viscosity/s
        grid(l)%tauT=0.5_dp+3.0_dp*diffusivity/s
        if (l<lastLevel) then
            band=fineLayerCells+(lastLevel-1-l)*transitionLayerCells
            band=band+modulo(-band,s)
            lowerBand=max(0,ceiling(crestHeight))+band
            lowerBand=lowerBand+modulo(-lowerBand,s)
            grid(l)%box=[band,nx-1-band,lowerBand,ny-1-band]
        end if

        nxLevel=(nx-1)/s
        nyLevel=(ny-1)/s
        nyLow=0
        if (l==lastLevel) nyLow=bottomGridIndex
        allocate(grid(l)%nodeAt(0:nxLevel,nyLow:nyLevel),source=0)
        n=0
        do j=nyLow,nyLevel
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
        do j=nyLow,nyLevel
            do i=0,nxLevel
                n=grid(l)%nodeAt(i,j)
                if (n==0) cycle
                grid(l)%ix(n)=i*s
                grid(l)%iy(n)=j*s
            end do
        end do
    end subroutine build_grid

    subroutine classify_link(ix,iy,x,y,wall,q)
        integer, intent(in) :: ix,iy,x,y
        integer, intent(out) :: wall
        real(dp), intent(out) :: q
        real(dp) :: limit

        wall=0
        q=0.0_dp
        limit=1.0_dp
        if (y>=ny) then
            wall=coldWall
            limit=0.5_dp
        else if (.not.periodicX.and.(x<0.or.x>=nx)) then
            wall=adiabaticWall
            limit=0.5_dp
        end if
        if (min(iy,y)+0.5_dp<=crestHeight+geometryTol) then
            ! 侧墙截断在半格距；对角线只有先碰到曲面才用曲面反弹。
            call curved_cut(ix,iy,x-ix,y-iy,limit,q)
            if (q>0.0_dp) then
                wall=hotWall
                return
            end if
            if (wall==0.and..not.is_fluid(x,y)) error stop 'Missing cut on a fluid-to-solid link.'
        end if
        if (wall/=0) q=0.5_dp
    end subroutine classify_link

    subroutine build_links(l)
        integer, intent(in) :: l
        integer :: n,k,x,y,s,src,side,wall
        real(dp) :: q
        real(dp), allocatable :: cutQ(:,:)

        s=grid(l)%stride
        grid(l)%receiver=0
        if (l==lastLevel) allocate(cutQ(0:8,grid(l)%n),source=0.0_dp)
        do n=1,grid(l)%n
            do k=0,8
                x=grid(l)%ix(n)-s*ex(k)
                y=grid(l)%iy(n)-s*ey(k)
                src=node_at(l,x,y)
                if (l==lastLevel.and.k/=0) then
                    call classify_link(grid(l)%ix(n),grid(l)%iy(n),x,y,wall,q)
                    if (wall/=0) then
                        src=wall
                        cutQ(k,n)=q
                    end if
                else if (.not.is_fluid(x,y)) then
                    error stop 'A physical wall is not covered by the finest level.'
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
        if (l==lastLevel) call build_wall_lists(cutQ)
    end subroutine build_links

    subroutine build_wall_lists(cutQ)
        real(dp), intent(in) :: cutQ(0:,:)
        type(wall_link) :: link
        integer :: n,k,i,pt,nt,out
        real(dp) :: x,y,q
        character(len=8) :: boundary

        allocate(flowWalls(count(grid(lastLevel)%pullFrom<0)))
        allocate(thermalWalls(count(grid(lastLevel)%pullFrom(1:4,:)<0)))
        pt=0
        nt=0
        open(newunit=out,file='rough_rb_curved_wall_links.csv',status='replace',action='write')
        write(out,'(a)') 'wall,xf,yf,dir_to_wall,q,xw,yw,has_ff,thermal'
        do n=1,grid(lastLevel)%n
            do k=1,8
                if (grid(lastLevel)%pullFrom(k,n)>=0) cycle
                i=opp(k)
                q=cutQ(k,n)
                link=wall_link(n,k,grid(lastLevel)%pullFrom(k,n),0,q,0.0_dp)
                if (link%wall==hotWall) then
                    ! 反向链路为正常同层迁移时，供体和整个 x_f -> x_ff 线段均在流体内。
                    link%ff=max(0,grid(lastLevel)%pullFrom(i,n))
                end if
                pt=pt+1
                flowWalls(pt)=link
                if (k<=4) then
                    nt=nt+1
                    thermalWalls(nt)=link
                end if
                select case (link%wall)
                case (hotWall)
                    boundary='hot'
                case (coldWall)
                    boundary='cold'
                case default
                    boundary='side'
                end select
                x=grid(lastLevel)%ix(n)+xOffset
                y=grid(lastLevel)%iy(n)+0.5_dp
                write(out,'(a,2(",",es23.15e3),",",i0,3(",",es23.15e3),2(",",l1))') &
                    trim(boundary),x,y,i,q,x+q*ex(i),y+q*ey(i),link%ff>0,k<=4
            end do
        end do
        close(out)
        if (count(thermalWalls%wall==coldWall)/=nx) error stop 'Incomplete cold-wall coverage.'
        if (count(thermalWalls%wall==hotWall)<nx) error stop 'Incomplete hot-wall coverage.'
        call report_bottom_links('D2Q9',flowWalls)
        call report_bottom_links('D2Q5',thermalWalls)
    end subroutine build_wall_lists

    subroutine report_bottom_links(label,links)
        character(len=*), intent(in) :: label
        type(wall_link), intent(in) :: links(:)
        logical :: hot(size(links)), low(size(links)), half(size(links)), high(size(links)), missing(size(links))

        hot=links%wall==hotWall
        low=links%q<0.5_dp-qTol
        high=links%q>0.5_dp+qTol
        half=.not.(low.or.high)
        missing=links%ff==0
        write(*,'(a,a,2(1x,f10.7),a,3(1x,i0),a,2(1x,i0))') label, &
            ' bottom q min/max:',minval(links%q,mask=hot),maxval(links%q,mask=hot), &
            ' low/half/high:',count(hot.and.low),count(hot.and.half),count(hot.and.high), &
            ' missing ff low/high:',count(hot.and.missing.and.low),count(hot.and.missing.and.high)
    end subroutine report_bottom_links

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
        real(dp) :: pad,x1,x2,y1,y2

        ! 积分分界取两条接收轮廓的中线。格心控制面积在该轮廓处切分。
        pad=0.5_dp*grid(l)%stride
        x1=max(xa,grid(l)%box(1)+0.5_dp+pad)
        x2=min(xb,grid(l)%box(2)+0.5_dp-pad)
        y1=max(ya,grid(l)%box(3)+0.5_dp+pad)
        y2=min(yb,grid(l)%box(4)+0.5_dp-pad)
        area=max(0.0_dp,x2-x1)*max(0.0_dp,y2-y1)
    end function region_area

    subroutine build_owned_areas()
        integer :: l,n
        real(dp) :: total,x,y,h,area

        ! 离散流体面积按流体格心统计，用于质量和体均方根速度。
        fluidArea=0.0_dp
        do n=0,nx-1
            fluidArea=fluidArea+ny-floor(bottom_height(real(n,dp)+xOffset)+0.5_dp)
        end do
        total=0.0_dp
        do l=0,lastLevel
            h=0.5_dp*grid(l)%stride
            do n=1,grid(l)%n
                x=grid(l)%ix(n)+0.5_dp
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
        integer :: l,n,j
        real(dp) :: x,y,yb,T,Fy

        if (nGridLevels<1.or.nGridLevels>3) error stop 'Use one, two or three grid levels.'
        if (min(nx,ny)<5.or.roughnessAmplitude<0.0_dp.or.roughnessWavelength<=0.0_dp) &
            error stop 'Invalid cavity dimensions, amplitude or wavelength.'
        if (topHeight-crestHeight<=2.0_dp) error stop 'Need at least two fluid rows above the highest crest.'
        if (periodicX.and.abs(nx/roughnessWavelength-anint(nx/roughnessWavelength))> &
            qTol*max(1.0_dp,nx/roughnessWavelength)) error stop 'Periodic width must contain whole wavelengths.'
        if (periodicX.and.nx/roughnessWavelength<0.5_dp) error stop 'Need at least one wavelength.'
        if (mod(nx-1,coarseStride)/=0.or.mod(ny-1,coarseStride)/=0) &
            error stop 'Horizontal and vertical index spans must match the coarsest spacing.'
        if (nx<4*coarseStride) error stop 'Need at least four nodes per coarse row.'
        if (lastLevel>0.and.(fineLayerCells<3.or.transitionLayerCells<3)) &
            error stop 'Refinement bands must cover wall stencils and keep interfaces separated.'
        if (itc_max<1.or.outputIntervalItc<1) error stop 'Run and output intervals must be positive.'
        if (mod(itc_max,coarseStride)/=0.or.mod(outputIntervalItc,coarseStride)/=0) &
            error stop 'Run and output intervals must end at synchronized steps.'

        do n=0,nx-1
            x=n+xOffset
            yb=bottom_height(x)
            j=floor(yb+0.5_dp)
            if (abs(yb-(j+0.5_dp))<=geometryTol.or.abs(yb-(j-0.5_dp))<=geometryTol) then
                write(*,'(a,2(1x,es23.15e3))') 'Bottom intersects a lattice node near x,y=',x,yb
                error stop 'Shift the wall or refine the lattice.'
            end if
        end do
        do l=0,lastLevel
            call build_grid(l)
            call build_links(l)
            if (l>0) call build_interface(l-1)
        end do
        call build_owned_areas()
        write(*,'(a,2(1x,i0),a,f10.1)') 'Equivalent nx, ny:',nx,ny,' lattice fluid area=',fluidArea
        write(*,'(a,5(1x,f10.4))') 'Bottom mean/amplitude/wavelength/phase and H_ref:', &
            bottomMean,roughnessAmplitude,roughnessWavelength,roughnessPhase,lengthUnit
        do l=0,lastLevel
            write(*,'(a,i0,a,i0,a,i0,a,2(1x,f10.6))') 'L',l,' spacing=',grid(l)%stride, &
                ' nodes=',grid(l)%n,' tauF/tauT=',grid(l)%tauF,grid(l)%tauT
            do n=1,grid(l)%n
                x=grid(l)%ix(n)+xOffset
                yb=bottom_height(x)
                x=x/nx
                y=(grid(l)%iy(n)+0.5_dp-yb)/(topHeight-yb)
                T=Thot-deltaT*y+temperaturePerturbation*deltaT*cos(2.0_dp*pi*x)*sin(pi*y)
                Fy=buoyancy(grid(l)%stride,1.0_dp,T)
                grid(l)%f(:,n)=equilibrium(1.0_dp,0.0_dp,0.0_dp)-0.5_dp*forcing(0.0_dp,0.0_dp,Fy)
                grid(l)%g(:,n)=equilibriumT(T,0.0_dp,0.0_dp)
            end do
        end do
        previousHeat=0.0_dp
        do l=0,lastLevel
            previousHeat=previousHeat+sum(grid(l)%area*sum(grid(l)%g,dim=1))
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
        integer :: j,n,k,i,ff
        real(dp) :: q,a,fp,gp,edTw,gIn

        associate(f=>grid(lastLevel)%f, fPost=>grid(lastLevel)%fPost, &
                  g=>grid(lastLevel)%g, gPost=>grid(lastLevel)%gPost)
        ! 所有连线先计算到缓冲，再写入 f/g。备用式读取的碰前出射值可能也是另一条连线的写入目标。
        do j=1,size(flowWalls)
            n=flowWalls(j)%node
            k=flowWalls(j)%k
            i=opp(k)
            ff=flowWalls(j)%ff
            q=flowWalls(j)%q
            a=2.0_dp*q
            fp=fPost(i,n)
            if (abs(q-0.5_dp)<=qTol) then
                flowWalls(j)%incoming=fp
            else if (q>0.5_dp) then
                flowWalls(j)%incoming=(fp+(a-1.0_dp)*fPost(k,n))/a        ! BFL (5b)
            else if (ff>0) then
                flowWalls(j)%incoming=a*fp+(1.0_dp-a)*fPost(i,ff)         ! BFL (5a)
            else
                flowWalls(j)%incoming=a*fp+(1.0_dp-a)*f(i,n)            ! Zhao–Yong，arXiv:1712.08288 式 (10)
            end if
        end do

        heatHot=0.0_dp
        heatCold=0.0_dp
        do j=1,size(thermalWalls)
            n=thermalWalls(j)%node
            k=thermalWalls(j)%k
            i=opp(k)
            ff=thermalWalls(j)%ff
            q=thermalWalls(j)%q
            a=2.0_dp*q
            gp=gPost(i,n)
            select case (thermalWalls(j)%wall)
            case (hotWall)
                edTw=2.0_dp*wt(k)*Thot
                if (abs(q-0.5_dp)<=qTol) then
                    gIn=edTw-gp
                else if (ff>0) then
                    gIn=(a-2.0_dp)*gp+(-(a-1.0_dp)**2*gPost(i,ff) &
                        +2.0_dp*(a-1.0_dp)*gPost(k,n)+(3.0_dp-a)*edTw)/(1.0_dp+a) ! Li (35b)
                else if (q<0.5_dp) then
                    gIn=edTw-(1.0_dp-a)*g(i,n)-a*gp                     ! Chen et al. (27)，gamma=2q
                else
                    gIn=(edTw-gp+(a-1.0_dp)*gPost(k,n))/a               ! Li (35a)，q>0.5
                end if
                heatHot=heatHot+gIn-gp
            case (coldWall)
                gIn=2.0_dp*wt(k)*Tcold-gp
                heatCold=heatCold+gp-gIn
            case (adiabaticWall)
                gIn=gp
            case default
                error stop 'Unknown thermal wall type.'
            end select
            thermalWalls(j)%incoming=gIn
        end do

        do j=1,size(flowWalls)
            f(flowWalls(j)%k,flowWalls(j)%node)=flowWalls(j)%incoming
        end do
        do j=1,size(thermalWalls)
            g(thermalWalls(j)%k,thermalWalls(j)%node)=thermalWalls(j)%incoming
        end do
        end associate
        wallHeatSinceOutput=wallHeatSinceOutput+heatHot-heatCold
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
        if (l==lastLevel) call bounceback()            ! 须在 streaming 覆盖碰前 f/g 之前重构
        call streaming(l)
        if (l<lastLevel) then
            ! 下一级所需的供体已迁移完整。L1 向 L2 供数时不读取 L1 的 L0 接收点。
            call save_coarse_history(l,2)
            do childStep=1,2
                call advance_multilevel(l+1)
                call coarse_to_fine(l,childStep)
            end do
            call fine_to_coarse(l)
        end if
    end subroutine advance_multilevel

    subroutine wall_gradient_nu(NuHotGrad,NuColdGrad)
        real(dp), intent(out) :: NuHotGrad,NuColdGrad
        integer :: ix,j,n1,n2
        real(dp) :: x,yb,d,T1,T2,dTdy,slope

        NuHotGrad=0.0_dp
        NuColdGrad=0.0_dp
        do ix=0,nx-1
            x=ix+xOffset
            yb=bottom_height(x)
            j=floor(yb+0.5_dp)
            d=j+0.5_dp-yb
            ! 太近的格点会把温度离散误差放大约 1/d 倍；估算热流时改用再向内的两个格点。
            if (d<0.25_dp) then
                j=j+1
                d=d+1.0_dp
            end if
            n1=node_at(lastLevel,ix,j)
            n2=node_at(lastLevel,ix,j+1)
            if (min(n1,n2)<=0) error stop 'Incomplete hot-wall gradient stencil.'
            T1=sum(grid(lastLevel)%g(:,n1))-Thot
            T2=sum(grid(lastLevel)%g(:,n2))-Thot
            ! 曲面定温，切向温度导数为零，所以 (grad T · n) ds=(1+y_b'^2) (dT/dy) dx。
            ! 用壁温及竖直方向两个格点的二次插值估算梯度。
            dTdy=(1.0_dp+d)*(T1/d)-d*T2/(1.0_dp+d)
            slope=bottom_slope(x)
            NuHotGrad=NuHotGrad-(1.0_dp+slope**2)*dTdy

            n1=node_at(lastLevel,ix,ny-1)
            n2=node_at(lastLevel,ix,ny-2)
            if (min(n1,n2)<=0) error stop 'Incomplete cold-wall gradient stencil.'
            T1=sum(grid(lastLevel)%g(:,n1))-Tcold
            T2=sum(grid(lastLevel)%g(:,n2))-Tcold
            NuColdGrad=NuColdGrad+3.0_dp*T1-T2/3.0_dp      ! 从顶壁向下求导，d=0.5
        end do
        NuHotGrad=NuHotGrad*lengthUnit/(nx*deltaT)
        NuColdGrad=NuColdGrad*lengthUnit/(nx*deltaT)
    end subroutine wall_gradient_nu

    subroutine calNuRe(itc,history)
        integer, intent(in) :: itc,history
        integer :: l,n
        real(dp) :: rho,u,v,T,Fy,area,mass,velocity2,maxSpeed2,Tmin,Tmax,NuHot,NuCold,ReVolRMS,tff

        real(dp) :: thermalContent,heatResidual,NuHotGrad,NuColdGrad

        mass=0.0_dp
        thermalContent=0.0_dp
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
                thermalContent=thermalContent+area*T
                velocity2=velocity2+area*(u*u+v*v)
                maxSpeed2=max(maxSpeed2,u*u+v*v)
                Tmin=min(Tmin,T)
                Tmax=max(Tmax,T)
            end do
        end do
        tff=itc*freeFallSpeed/lengthUnit
        ! Link 为分布函数交换量，Grad 为法向温度梯度积分估计；均按水平投影宽度 nx 归一。
        NuHot=heatHot*lengthUnit/(nx*diffusivity*deltaT)
        NuCold=heatCold*lengthUnit/(nx*diffusivity*deltaT)
        call wall_gradient_nu(NuHotGrad,NuColdGrad)
        ! 所有最细子步累计后的热收支余量，按最细步平均，量纲与每步壁面交换量相同。
        heatResidual=(thermalContent-previousHeat-wallHeatSinceOutput)/(itc-previousOutputItc)
        previousHeat=thermalContent
        previousOutputItc=itc
        wallHeatSinceOutput=0.0_dp
        ReVolRMS=lengthUnit*sqrt(velocity2/fluidArea)/viscosity
        if (.not.all(ieee_is_finite([NuHot,NuCold,NuHotGrad,NuColdGrad,ReVolRMS,heatResidual]))) &
            error stop 'Nonfinite flow or thermal diagnostic.'
        write(history,'(i8,11(1x,es23.15e3))') itc,tff,NuHot,NuCold,ReVolRMS,mass/fluidArea-1.0_dp, &
            Tmin,Tmax,sqrt(3.0_dp*maxSpeed2),NuHotGrad,NuColdGrad,heatResidual
        write(*,'(a,i0,a,f8.4,3(a,f9.4),a,es12.4)') 'itc=',itc,' t_ff=',tff, &
            ' NuHotLink=',NuHot,' NuColdLink=',NuCold,' ReRMS=',ReVolRMS,' mass drift=',mass/fluidArea-1.0_dp
    end subroutine calNuRe

    subroutine output_field()
        integer :: out,l,n
        real(dp) :: rho,u,v,T,Fy

        ! x,y,dx 与 area 分别以最细格距、最细单元面积为单位。area=0 为重叠区节点。
        open(newunit=out,file='rough_rb_curved_field.csv',status='replace',action='write')
        write(out,'(a)') 'level,x,y,dx,area,rho,u,v,T'
        do l=0,lastLevel
            do n=1,grid(l)%n
                call macro(grid(l)%stride,grid(l)%f(:,n),grid(l)%g(:,n),rho,u,v,T,Fy)
                write(out,'(i0,8(",",es23.15e3))') l,grid(l)%ix(n)+xOffset,grid(l)%iy(n)+0.5_dp, &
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
    open(newunit=history,file='rough_rb_curved_history.dat',status='replace',action='write')
    write(history,'(a)') '# fine_step t_ff NuHotLink NuColdLink ReVolRMS mass_relative_drift Tmin Tmax maxMach'// &
        ' NuHotGrad NuColdGrad heat_balance_per_step'
    do itc=coarseStride,itc_max,coarseStride
        call advance_multilevel(0)
        if (mod(itc,outputIntervalItc)==0.or.itc==itc_max) call calNuRe(itc,history)
    end do
    close(history)
    call output_field()
end program main
