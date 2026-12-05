! Toppaladoddi, Succi & Wettlaufer, Phys. Rev. Lett. 118, 074503 (2017).
! 上下镜像正弦粗糙壁面，左右周期。参数见 arXiv:1701.05133 附录 2 表 3、表 8。
! GPU 版使用 OpenACC；细层及粗层分布函数、曲壁连线和接口数据均常驻显存。
! nvfortran -O3 -acc -gpu=cc60 -Minfo=accel 2DRBRoughnessToppaladoddi2017OpenaccSingleNodeMassConserving.F90 -o rb2017_acc
! 在独立运行目录执行 rb2017_acc 1；算例编号 1–4，--smoke 短测，--uniform 均匀细网格。
#ifndef _OPENACC
#error "Build this GPU solver with OpenACC enabled."
#endif
module commondata
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64, compiler_version, compiler_options
    implicit none

    integer, parameter :: defaultCase=1                  ! rb2017 不带算例编号时使用的算例
    real(dp), parameter :: Mach=0.15_dp                  ! 名义自由落体 Mach；Ra 与 Pr 由算例决定
    integer, parameter :: fineLayerCells=20             ! 凸峰往主体流体内延伸的最少细网格层数
    real(dp), parameter :: Prandtl=1.0_dp
    real(dp), parameter :: roughnessFraction=0.1_dp     ! h*/Lz，峰谷高差
    real(dp), parameter :: Thot=1.0_dp, Tcold=0.0_dp, Tref=0.5_dp*(Thot+Tcold), deltaT=Thot-Tcold
    real(dp), parameter :: temperaturePerturbation=0.001_dp
    logical, parameter :: enableTempNeqFilter=.true.
    logical, parameter :: useLiScheme2=.false.          ! Li2 在本组 Ra 与壁距下放大温度扰动
    real(dp), parameter :: pi=acos(-1.0_dp)
    real(dp), parameter :: xOffset=0.0_dp, zOffset=0.5_dp ! 格点 x=ix、z=iy+1/2，单位为最细格距
    real(dp), parameter :: roughnessPhase=0.0_dp
    logical, parameter :: periodicX=.true.
    integer, parameter :: bottomGridIndex=0
    real(dp), parameter :: qTol=64.0_dp*epsilon(1.0_dp)

    integer :: caseId,nx,ny,lastLevel,coarseStride
    integer(int64) :: itcMax
    logical :: smokeRun
    real(dp) :: Rayleigh,wavelengthRatio,referenceNu
    real(dp) :: topHeight,lengthUnit,crestHeight,bottomMean,roughnessAmplitude,roughnessWavelength,geometryTol
    real(dp) :: freeFallSpeed,viscosity,diffusivity,gBeta,tffUnit
    real(dp) :: runEndTff,statsStartTff,sampleIntervalTff
    real(dp) :: setupTime,advanceTime=0.0_dp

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
        integer :: yBounds(2)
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
        real(dp) :: heatStep, heatTotal                ! 最近细步及累计单链热交换，流入为正
        real(dp) :: ownedArea                          ! 速度壁面链路所在格点的归属面积
        real(dp) :: massTotal, pendingMass             ! 单链净返流质量，分别累计自起步及上次同步
    end type wall_link

    type(wall_link), allocatable :: flowWalls(:), thermalWalls(:)
    real(dp) :: fluidArea, previousHeat, previousWallHeat=0.0_dp
    real(dp) :: wallDensityShift=0.0_dp, wallCorrectionTotal=0.0_dp
    integer(int64) :: previousOutputItc=0
    type(grid_level), allocatable :: grid(:)
    type(level_interface), allocatable :: coupling(:)
end module commondata

module solver
    use commondata
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, parameter :: nuBlockCount=5, nuWholeWindow=nuBlockCount+3
    integer, parameter :: nuHalf1=nuBlockCount+1, nuHalf2=nuBlockCount+2
    integer, parameter :: nuTotal(3)=[3,6,9]
    integer :: nuHistoryUnit
    integer, allocatable :: nuNode(:,:,:)
    real(dp) :: nuInterp(0:3,3), nuDerivative(0:3,3)
    real(dp) :: nuLower(nuWholeWindow), nuUpper(nuWholeWindow), nuCovered(nuWholeWindow)
    real(dp) :: nuIntegral(9,nuWholeWindow), nuPrev(9), nuPrevTff
contains
    pure real(dp) function bottom_height(x)
        real(dp), intent(in) :: x
        real(dp) :: waveNumber

        waveNumber=2.0_dp*pi/roughnessWavelength
        bottom_height=bottomMean+roughnessAmplitude*cos(waveNumber*x+roughnessPhase)
    end function bottom_height

    pure real(dp) function bottom_slope(x)
        real(dp), intent(in) :: x
        real(dp) :: waveNumber

        waveNumber=2.0_dp*pi/roughnessWavelength
        bottom_slope=-roughnessAmplitude*waveNumber*sin(waveNumber*x+roughnessPhase)
    end function bottom_slope

    pure real(dp) function upper_height(x)
        real(dp), intent(in) :: x

        upper_height=topHeight-bottom_height(x)
    end function upper_height

    subroutine curved_cut(x,y,dx,dy,wall,q)
        integer, intent(in) :: x,y,dx,dy
        integer, intent(in) :: wall
        real(dp), intent(out) :: q
        real(dp), parameter :: period=2.0_dp*pi
        real(dp) :: waveNumber
        real(dp) :: xf,yf,theta,dtheta,derivativeAmplitude,criticalSine,criticalAngle(2),nextCritical(2),step
        real(dp) :: a,b,fa,fb,lo,hi,mid,fmid
        integer :: iteration,dyLocal

        xf=real(x,dp)+xOffset
        yf=real(y,dp)+0.5_dp
        dyLocal=dy
        ! 顶壁关于 z=Lz/2 镜像，翻转 y 及连线的 y 分量后共用底壁求根。
        if (wall==coldWall) then
            yf=real(ny-1-y,dp)+0.5_dp
            dyLocal=-dy
        end if
        q=0.0_dp
        waveNumber=period/roughnessWavelength

        ! 跨周期端点的连线使用展开的 x。按高度差函数的驻点切分后，每段单调。
        ! 驻点满足 dyLocal+A*dtheta*sin(theta)=0，检查分段端点可识别内部穿越和切触。
        theta=waveNumber*xf+roughnessPhase
        dtheta=waveNumber*dx
        derivativeAmplitude=roughnessAmplitude*dtheta
        nextCritical=huge(1.0_dp)
        step=0.0_dp
        if (abs(derivativeAmplitude)>0.0_dp) then
            if (abs(real(dyLocal,dp))<=abs(derivativeAmplitude)) then
                criticalSine=-real(dyLocal,dp)/derivativeAmplitude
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
            b=min(1.0_dp,minval(nextCritical))
            fb=link_gap(b)
            if (abs(fb)<=geometryTol) then
                if (any(abs(b-nextCritical)<=qTol)) call invalid_cut('Tangential or unresolved intersection',b)
                call invalid_cut('Neighbor node on the wall',b)
            else if ((fa>0.0_dp).neqv.(fb>0.0_dp)) then
                if (q>0.0_dp) call invalid_cut('Multiple intersections with a curved wall',b)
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
            if (b>=1.0_dp) exit
            a=b
            fa=fb
            where (nextCritical<=b+qTol) nextCritical=nextCritical+step
        end do

    contains

        pure real(dp) function link_gap(s)
            real(dp), intent(in) :: s

            link_gap=yf+s*dyLocal-bottom_height(xf+s*dx)
        end function link_gap

        subroutine invalid_cut(reason,s)
            character(len=*), intent(in) :: reason
            real(dp), intent(in) :: s

            write(*,'(a,a,a,5(1x,i0),a,es20.12)') 'Invalid curved link: ',reason, &
                ' (wall, ix, iy, dx, dy)',wall,x,y,dx,dy,' near q=',s
            error stop 'Adjust the wall phase or resolve the curvature on a finer lattice.'
        end subroutine invalid_cut
    end subroutine curved_cut

    logical function is_fluid(x,y)
        integer, intent(in) :: x,y
        real(dp) :: wallDistance

        is_fluid=.false.
        if (y<0.or.y>=ny) return
        wallDistance=min(y,ny-1-y)+0.5_dp
        is_fluid=wallDistance-bottom_height(real(modulo(x,nx),dp)+xOffset)>geometryTol
    end function is_fluid

    logical function in_coarse_region(l,x,y,pad,strict)
        integer, intent(in) :: l,x,y,pad
        logical, intent(in) :: strict
        integer :: yb,yt

        yb=grid(l)%yBounds(1)+pad
        yt=grid(l)%yBounds(2)-pad
        if (strict) then
            in_coarse_region=y>yb.and.y<yt
        else
            in_coarse_region=y>=yb.and.y<=yt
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
            band=ceiling(crestHeight)+fineLayerCells
            band=band+modulo(-band,s)
            ! 所有粗格点与细层格点重合；控制面积分界由 region_area 决定。
            grid(l)%yBounds=[band,ny-band]
            if (grid(l)%yBounds(2)-grid(l)%yBounds(1)<6*s) error stop 'Bulk band is too narrow.'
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

    subroutine classify_link(ix,iy,x,y,wall,q)
        integer, intent(in) :: ix,iy,x,y
        integer, intent(out) :: wall
        real(dp), intent(out) :: q

        wall=0
        q=0.0_dp
        ! x 保持原始整数坐标，跨周期端点的连线仍是长度为一个格距的连续线段。
        if (min(iy,y)+0.5_dp<=crestHeight+geometryTol) then
            call curved_cut(ix,iy,x-ix,y-iy,hotWall,q)
            if (q>0.0_dp) wall=hotWall
        else if (ny-1-max(iy,y)+0.5_dp<=crestHeight+geometryTol) then
            call curved_cut(ix,iy,x-ix,y-iy,coldWall,q)
            if (q>0.0_dp) wall=coldWall
        else
            return
        end if
        if (wall==0.and..not.is_fluid(x,y)) error stop 'Missing cut on a fluid-to-solid link.'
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
        open(newunit=out,file='wall_links.csv',status='new',action='write')
        write(out,'(a)') 'wall,xf,yf,dir_to_wall,q,xw,yw,has_ff,thermal'
        do n=1,grid(lastLevel)%n
            do k=1,8
                if (grid(lastLevel)%pullFrom(k,n)>=0) cycle
                i=opp(k)
                q=cutQ(k,n)
                link=wall_link(n,k,grid(lastLevel)%pullFrom(k,n),0,q,0.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp)
                ! 反向链路为正常同层迁移时，供体和整个 x_f -> x_ff 线段均在流体内。
                link%ff=max(0,grid(lastLevel)%pullFrom(i,n))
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
                    error stop 'Unexpected wall in a horizontally periodic domain.'
                end select
                x=grid(lastLevel)%ix(n)+xOffset
                y=grid(lastLevel)%iy(n)+0.5_dp
                write(out,'(a,2(",",es23.15e3),",",i0,3(",",es23.15e3),2(",",l1))') &
                    trim(boundary),x,y,i,q,x+q*ex(i),y+q*ey(i),link%ff>0,k<=4
            end do
        end do
        close(out)
        if (count(thermalWalls%wall==coldWall)<nx) error stop 'Incomplete cold-wall coverage.'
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
        real(dp) :: pad,y1,y2

        ! 积分分界取两条接收轮廓的中线。格心控制面积在该轮廓处切分。
        pad=0.5_dp*grid(l)%stride
        y1=max(ya,grid(l)%yBounds(1)+0.5_dp+pad)
        y2=min(yb,grid(l)%yBounds(2)+0.5_dp-pad)
        area=(xb-xa)*max(0.0_dp,y2-y1)
    end function region_area

    subroutine build_owned_areas()
        integer :: l,n
        real(dp) :: total,x,y,h,area

        ! 离散流体面积按流体格心统计，用于质量和体均方根速度。
        fluidArea=0.0_dp
        do n=0,nx-1
            fluidArea=fluidArea+ny-2*floor(bottom_height(real(n,dp)+xOffset)+0.5_dp)
        end do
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
        !$acc routine seq
        real(dp), intent(in) :: rho,u,v
        real(dp) :: feq(0:8),cu(0:8)

        cu=ex*u+ey*v
        feq=wf*rho*(1.0_dp+3.0_dp*cu+4.5_dp*cu**2-1.5_dp*(u*u+v*v))
    end function equilibrium

    pure function equilibriumT(T,u,v) result(geq)
        !$acc routine seq
        real(dp), intent(in) :: T,u,v
        real(dp) :: geq(0:4)

        geq=wt*T*(1.0_dp+3.0_dp*(ex(0:4)*u+ey(0:4)*v))
    end function equilibriumT

    pure function forcing(u,v,Fy) result(source)
        !$acc routine seq
        real(dp), intent(in) :: u,v,Fy
        real(dp) :: source(0:8)

        source=wf*(3.0_dp*(ey-v)+9.0_dp*(ex*u+ey*v)*ey)*Fy
    end function forcing

    pure real(dp) function buoyancy(stride,coefficient,rho,T) result(Fy)
        !$acc routine seq
        integer, intent(in) :: stride
        real(dp), intent(in) :: coefficient,rho,T

        Fy=rho*coefficient*(T-Tref)*stride                   ! 格子力按本级时间步换算
    end function buoyancy

    pure subroutine macro(stride,coefficient,f,g,rho,u,v,T,Fy)
        !$acc routine seq
        integer, intent(in) :: stride
        real(dp), intent(in) :: coefficient,f(0:8),g(0:4)
        real(dp), intent(out) :: rho,u,v,T,Fy

        rho=sum(f)
        T=sum(g)
        Fy=buoyancy(stride,coefficient,rho,T)
        u=sum(ex*f)/rho
        v=(sum(ey*f)+0.5_dp*Fy)/rho
    end subroutine macro

    subroutine configure_case()
        integer, parameter :: refNz(4)=[400,800,400,800]
        real(dp), parameter :: refRa(4)=[4.0e6_dp,1.0e8_dp,4.0e6_dp,1.0e8_dp]
        real(dp), parameter :: refWavelength(4)=[0.1_dp,0.1_dp,0.5_dp,0.5_dp]
        real(dp), parameter :: refNu(4)=[9.02_dp,29.67_dp,10.38_dp,28.65_dp]
        integer :: i,ios
        logical :: chosenCase
        character(len=32) :: arg

        lastLevel=1
        caseId=defaultCase
        smokeRun=.false.
        chosenCase=.false.
        do i=1,command_argument_count()
            call get_command_argument(i,arg,status=ios)
            if (ios/=0) error stop 'Invalid command-line argument.'
            select case (trim(arg))
            case ('--smoke')
                smokeRun=.true.
            case ('--uniform')
                lastLevel=0
            case ('1','2','3','4')
                if (chosenCase) error stop 'Choose one case ID.'
                read(arg,*) caseId
                chosenCase=.true.
            case default
                error stop 'Usage: rb2017 [1|2|3|4] [--smoke] [--uniform]'
            end select
        end do
        if (caseId<1.or.caseId>4) error stop 'Choose a case ID from 1 to 4.'

        ny=refNz(caseId)
        nx=2*ny
        Rayleigh=refRa(caseId)
        wavelengthRatio=refWavelength(caseId)
        referenceNu=refNu(caseId)
        topHeight=real(ny,dp)
        crestHeight=roughnessFraction*topHeight
        roughnessAmplitude=0.5_dp*crestHeight
        bottomMean=roughnessAmplitude
        roughnessWavelength=wavelengthRatio*topHeight
        geometryTol=64.0_dp*epsilon(1.0_dp)*topHeight
        lengthUnit=topHeight-2.0_dp*crestHeight              ! 文献的 H：两个凸峰之间的净距
        freeFallSpeed=Mach/sqrt(3.0_dp)
        viscosity=freeFallSpeed*lengthUnit*sqrt(Prandtl/Rayleigh)
        diffusivity=viscosity/Prandtl
        gBeta=freeFallSpeed**2/(lengthUnit*deltaT)
        tffUnit=lengthUnit/freeFallSpeed

        runEndTff=700.0_dp
        statsStartTff=200.0_dp
        sampleIntervalTff=0.1_dp
        if (smokeRun) then
            runEndTff=0.06_dp
            statsStartTff=0.015_dp
            sampleIntervalTff=0.008_dp
        end if
        coarseStride=2**lastLevel
        itcMax=coarseStride*ceiling(runEndTff*tffUnit/coarseStride,kind=int64)
        allocate(grid(0:lastLevel),coupling(0:lastLevel-1))
    end subroutine configure_case

    subroutine initial()
        integer :: l,n
        real(dp) :: x,z,zBottom,zTop,eta,T,Fy

        ! 半格高程避免端点计数；必须保持完整波数及 coarse stride 对齐。
        if (mod(nx,coarseStride)/=0.or.mod(ny,coarseStride)/=0) &
            error stop 'Periodic cell counts must match the coarsest spacing.'
        if (abs(nx/roughnessWavelength-anint(nx/roughnessWavelength))>10.0_dp*qTol) &
            error stop 'The periodic width must hold an integer number of wavelengths.'
        if (abs(bottom_height(xOffset)-bottom_height(nx+xOffset))>geometryTol.or. &
            abs(bottom_slope(xOffset)-bottom_slope(nx+xOffset))>geometryTol) error stop 'Periodic geometry mismatch.'

        do n=0,nx-1
            x=n+xOffset
            zBottom=bottom_height(x)
            if (abs(zBottom-(nint(zBottom-0.5_dp)+0.5_dp))<=geometryTol) then
                write(*,'(a,2(1x,es23.15e3))') 'Wall intersects a lattice node near x,z=',x,zBottom
                error stop 'The analytic wall passes through a grid node.'
            end if
        end do
        do l=0,lastLevel
            call build_grid(l)
            call build_links(l)
            if (l>0) call build_interface(l-1)
        end do
        call build_owned_areas()
        flowWalls%ownedArea=grid(lastLevel)%area(flowWalls%node)

        do l=0,lastLevel
            write(*,'(a,i0,a,i0,a,i0,a,2(1x,f11.8))') 'L',l,' stride=',grid(l)%stride,' nodes=',grid(l)%n, &
                ' tauF/tauT=',grid(l)%tauF,grid(l)%tauT
            do n=1,grid(l)%n
                x=grid(l)%ix(n)+xOffset
                z=grid(l)%iy(n)+zOffset
                zBottom=bottom_height(x)
                zTop=upper_height(x)
                eta=(z-zBottom)/(zTop-zBottom)
                T=Thot-deltaT*eta+temperaturePerturbation*deltaT*sin(2.0_dp*pi*x/nx)*sin(pi*eta)
                Fy=buoyancy(grid(l)%stride,gBeta,1.0_dp,T)
                grid(l)%f(:,n)=equilibrium(1.0_dp,0.0_dp,0.0_dp)-0.5_dp*forcing(0.0_dp,0.0_dp,Fy)
                grid(l)%g(:,n)=equilibriumT(T,0.0_dp,0.0_dp)
            end do
        end do
        previousHeat=0.0_dp
        do l=0,lastLevel
            previousHeat=previousHeat+sum(grid(l)%area*sum(grid(l)%g,dim=1))
        end do
    end subroutine initial

    subroutine map_grid(action,n,pullFrom,receiver,f,g,fp,gp)
        integer, intent(in) :: action,n
        integer, intent(in) :: pullFrom(0:8,n),receiver(n)
        real(dp), intent(inout) :: f(0:8,n),g(0:4,n),fp(0:8,n),gp(0:4,n)

        select case(action)
        case(1)
            !$acc enter data copyin(f,g,pullFrom,receiver) create(fp,gp)
        case(0)
            !$acc update self(f,g)
        case(-1)
            !$acc exit data delete(f,g,fp,gp,pullFrom,receiver)
        end select
    end subroutine map_grid

    subroutine map_interface(action,nf,nc,fineTarget,coarseDonor,coarseTarget,fineDonor,weight,history)
        integer, intent(in) :: action,nf,nc
        integer, intent(in) :: fineTarget(nf),coarseDonor(4,nf),coarseTarget(nc),fineDonor(0:8,nc)
        real(dp), intent(in) :: weight(4,nf)
        real(dp), intent(inout) :: history(nPacket,nf,2)

        if (action==1) then
            !$acc enter data copyin(fineTarget,coarseDonor,coarseTarget,fineDonor,weight) create(history)
        else
            !$acc exit data delete(fineTarget,coarseDonor,coarseTarget,fineDonor,weight,history)
        end if
    end subroutine map_interface


    subroutine map_walls(action,nf,nt,fw,tw,densityShift,correctionTotal)
        integer, intent(in) :: action,nf,nt
        type(wall_link), intent(inout) :: fw(nf),tw(nt)
        real(dp), intent(inout) :: densityShift,correctionTotal

        select case(action)
        case(1)
            !$acc enter data copyin(fw,tw,densityShift,correctionTotal)
        case(0)
            !$acc update self(fw,tw,correctionTotal)
        case(-1)
            !$acc exit data delete(fw,tw,densityShift,correctionTotal)
        end select
    end subroutine map_walls

    subroutine device_data(action)
        integer, intent(in) :: action
        integer :: l

        !$acc wait(1)
        do l=0,lastLevel
            call map_grid(action,grid(l)%n,grid(l)%pullFrom,grid(l)%receiver, &
                grid(l)%f,grid(l)%g,grid(l)%fPost,grid(l)%gPost)
            if (action==0.or.l==lastLevel) cycle
            call map_interface(action,size(coupling(l)%fineTarget),size(coupling(l)%coarseTarget), &
                coupling(l)%fineTarget,coupling(l)%coarseDonor,coupling(l)%coarseTarget,coupling(l)%fineDonor, &
                coupling(l)%spaceWeight,coupling(l)%coarseHistory)
        end do
        call map_walls(action,size(flowWalls),size(thermalWalls),flowWalls,thermalWalls, &
            wallDensityShift,wallCorrectionTotal)
    end subroutine device_data

    subroutine collide(n,stride,coefficient,omegaF,omegaT,f,g,fp,gp)
        integer, intent(in) :: n,stride
        real(dp), intent(in) :: coefficient,omegaF,omegaT,f(0:8,n),g(0:4,n)
        real(dp), intent(out) :: fp(0:8,n),gp(0:4,n)
        integer :: i
        real(dp) :: rho,u,v,T,Fy

        !$acc parallel loop async(1) present(f,g,fp,gp) private(rho,u,v,T,Fy)
        do i=1,n
            call macro(stride,coefficient,f(:,i),g(:,i),rho,u,v,T,Fy)
            fp(:,i)=(1.0_dp-omegaF)*f(:,i)+omegaF*equilibrium(rho,u,v) &
                +(1.0_dp-0.5_dp*omegaF)*forcing(u,v,Fy)
            gp(:,i)=(1.0_dp-omegaT)*g(:,i)+omegaT*equilibriumT(T,u,v)
        end do
        !$acc end parallel loop
    end subroutine collide


    subroutine stream(n,pullFrom,receiver,f,g,fp,gp)
        integer, intent(in) :: n,pullFrom(0:8,n),receiver(n)
        real(dp), intent(in) :: fp(0:8,n),gp(0:4,n)
        real(dp), intent(inout) :: f(0:8,n),g(0:4,n)
        integer :: i,k,src

        !$acc parallel loop async(1) present(pullFrom,receiver,f,g,fp,gp) private(k,src)
        do i=1,n
            if (receiver(i)/=0) cycle
            !$acc loop seq
            do k=0,8
                src=pullFrom(k,i)
                if (src>0) f(k,i)=fp(k,src)
            end do
            !$acc loop seq
            do k=0,4
                src=pullFrom(k,i)
                if (src>0) g(k,i)=gp(k,src)
            end do
        end do
        !$acc end parallel loop
    end subroutine stream

    subroutine bounceback(nodes,nf,nt,fw,tw,f,g,fPost,gPost)
        integer, intent(in) :: nodes,nf,nt
        type(wall_link), intent(inout) :: fw(nf),tw(nt)
        real(dp), intent(inout) :: f(0:8,nodes),g(0:4,nodes)
        real(dp), intent(in) :: fPost(0:8,nodes),gPost(0:4,nodes)
        integer :: j,n,k,i,ff
        real(dp) :: q,a,fp,gp,edTw,gIn,wallTemperature,massIncrement

        ! 所有连线先计算到缓冲，再写入 f/g。备用式读取的碰前出射值可能也是另一条连线的写入目标。
        !$acc parallel loop async(1) present(fw,f,fPost) private(n,k,i,q,a,fp,massIncrement)
        do j=1,nf
            n=fw(j)%node
            k=fw(j)%k
            i=opp(k)
            q=fw(j)%q
            a=2.0_dp*q
            fp=fPost(i,n)
            if (abs(q-0.5_dp)<=qTol) then
                fw(j)%incoming=fp
            else if (q>0.5_dp) then
                fw(j)%incoming=(fp+(a-1.0_dp)*fPost(k,n))/a        ! BFL (5b)
            else
                fw(j)%incoming=a*fp+(1.0_dp-a)*f(i,n)            ! Zhao–Yong，arXiv:1712.08288 式 (10)
            end if
            massIncrement=fw(j)%ownedArea*(fw(j)%incoming-fp)
            fw(j)%massTotal=fw(j)%massTotal+massIncrement
            fw(j)%pendingMass=fw(j)%pendingMass+massIncrement
        end do

        !$acc end parallel loop

        !$acc parallel loop async(1) present(tw,g,gPost) private(n,k,i,ff,q,a,gp,edTw,gIn,wallTemperature)
        do j=1,nt
            n=tw(j)%node
            k=tw(j)%k
            i=opp(k)
            ff=tw(j)%ff
            q=tw(j)%q
            a=2.0_dp*q
            gp=gPost(i,n)
            wallTemperature=merge(Thot,Tcold,tw(j)%wall==hotWall)
            edTw=2.0_dp*wt(k)*wallTemperature
            if (abs(q-0.5_dp)<=qTol) then
                gIn=edTw-gp
            else if (useLiScheme2.and.ff>0) then
                gIn=(a-2.0_dp)*gp+(-(a-1.0_dp)**2*gPost(i,ff) &
                    +2.0_dp*(a-1.0_dp)*gPost(k,n)+(3.0_dp-a)*edTw)/(1.0_dp+a) ! Li (35b)
            else if (q<0.5_dp) then
                gIn=edTw-(1.0_dp-a)*g(i,n)-a*gp                         ! Chen et al. (27)，gamma=2q
            else
                gIn=(edTw-gp+(a-1.0_dp)*gPost(k,n))/a                   ! Li (35a)，q>0.5
            end if
            tw(j)%incoming=gIn
            tw(j)%heatStep=gIn-gp
            tw(j)%heatTotal=tw(j)%heatTotal+tw(j)%heatStep
        end do

        !$acc end parallel loop

        !$acc parallel loop async(1) present(fw,f)
        do j=1,nf
            f(fw(j)%k,fw(j)%node)=fw(j)%incoming
        end do
        !$acc end parallel loop
        !$acc parallel loop async(1) present(tw,g)
        do j=1,nt
            g(tw(j)%k,tw(j)%node)=tw(j)%incoming
        end do
        !$acc end parallel loop
    end subroutine bounceback

    subroutine correct_wall_mass(nf,fw,areaTotal,densityShift,correctionTotal)
        integer, intent(in) :: nf
        type(wall_link), intent(inout) :: fw(nf)
        real(dp), intent(in) :: areaTotal
        real(dp), intent(inout) :: densityShift,correctionTotal
        integer :: j,l

        ! 同步后只抵消这段细步的曲壁净返流，剩余质量变化可反映接口收支。
        !$acc serial async(1) present(densityShift)
        densityShift=0.0_dp
        !$acc end serial
        !$acc parallel loop async(1) present(fw,densityShift) reduction(+:densityShift)
        do j=1,nf
            densityShift=densityShift+fw(j)%pendingMass
            fw(j)%pendingMass=0.0_dp
        end do
        !$acc end parallel loop
        !$acc serial async(1) present(densityShift,correctionTotal) firstprivate(areaTotal)
        correctionTotal=correctionTotal-densityShift
        densityShift=-densityShift/areaTotal
        !$acc end serial

        ! 粗细层都施加同一个密度增量，重叠区通过归属面积只计一次。
        do l=0,lastLevel
            call shift_rest_population(grid(l)%n,grid(l)%f,densityShift)
        end do
    end subroutine correct_wall_mass

    subroutine shift_rest_population(nodes,f,densityShift)
        integer, intent(in) :: nodes
        real(dp), intent(inout) :: f(0:8,nodes)
        real(dp), intent(in) :: densityShift
        integer :: n

        ! e_0 为零，修正静止分布只改零阶矩，不直接改离散动量。
        !$acc parallel loop async(1) present(f,densityShift)
        do n=1,nodes
            f(0,n)=f(0,n)+densityShift
        end do
        !$acc end parallel loop
    end subroutine shift_rest_population

    pure subroutine pack_node(stride,coefficient,f,g,packet)
        !$acc routine seq
        integer, intent(in) :: stride
        real(dp), intent(in) :: coefficient,f(0:8),g(0:4)
        real(dp), intent(out) :: packet(nPacket)
        real(dp) :: rho,u,v,T,Fy

        call macro(stride,coefficient,f,g,rho,u,v,T,Fy)
        packet(1:4)=[rho,u,v,T]
        packet(5:13)=f-equilibrium(rho,u,v)+0.5_dp*forcing(u,v,Fy)
        packet(14:18)=g-equilibriumT(T,u,v)
    end subroutine pack_node

    pure subroutine unpack_node(stride,coefficient,packet,scaleF,scaleT,f,g)
        !$acc routine seq
        integer, intent(in) :: stride
        real(dp), intent(in) :: coefficient,packet(nPacket),scaleF,scaleT
        real(dp), intent(out) :: f(0:8),g(0:4)
        real(dp) :: rho,u,v,T,Fy

        rho=packet(1)
        u=packet(2)
        v=packet(3)
        T=packet(4)
        Fy=buoyancy(stride,coefficient,rho,T)
        f=equilibrium(rho,u,v)+scaleF*packet(5:13)-0.5_dp*forcing(u,v,Fy)
        g=equilibriumT(T,u,v)+scaleT*packet(14:18)
    end subroutine unpack_node

    subroutine save_history(n,nf,stride,coefficient,slot,donor,weight,history,f,g)
        integer, intent(in) :: n,nf,stride,slot,donor(4,nf)
        real(dp), intent(in) :: coefficient,weight(4,nf),f(0:8,n),g(0:4,n)
        real(dp), intent(inout) :: history(nPacket,nf,2)
        integer :: i,k,src
        real(dp) :: packet(nPacket),term(nPacket)

        !$acc parallel loop async(1) present(donor,weight,history,f,g) private(packet,term,k,src)
        do i=1,nf
            packet=0.0_dp
            !$acc loop seq
            do k=1,4
                if (abs(weight(k,i))<epsilon(1.0_dp)) cycle
                src=donor(k,i)
                call pack_node(stride,coefficient,f(:,src),g(:,src),term)
                packet=packet+weight(k,i)*term
            end do
            history(:,i,slot)=packet
        end do
        !$acc end parallel loop
    end subroutine save_history

    subroutine c2f(n,nf,stride,coefficient,a,scaleF,scaleT,target,history,f,g)
        integer, intent(in) :: n,nf,stride,target(nf)
        real(dp), intent(in) :: coefficient,a,scaleF,scaleT,history(nPacket,nf,2)
        real(dp), intent(inout) :: f(0:8,n),g(0:4,n)
        integer :: i,dst
        real(dp) :: packet(nPacket)

        !$acc parallel loop async(1) present(target,history,f,g) private(packet,dst)
        do i=1,nf
            dst=target(i)
            packet=(1.0_dp-a)*history(:,i,1)+a*history(:,i,2)
            call unpack_node(stride,coefficient,packet,scaleF,scaleT,f(:,dst),g(:,dst))
        end do
        !$acc end parallel loop
    end subroutine c2f

    subroutine f2c(nc,nf,nt,strideC,strideF,coefficient,scaleF,scaleT,target,donor,fc,gc,ff,gf)
        integer, intent(in) :: nc,nf,nt,strideC,strideF,target(nt),donor(0:8,nt)
        real(dp), intent(in) :: coefficient,scaleF,scaleT,ff(0:8,nf),gf(0:4,nf)
        real(dp), intent(inout) :: fc(0:8,nc),gc(0:4,nc)
        integer :: i,k,dst,src
        real(dp) :: packet(nPacket),neighbor(nPacket),residualF(9),residualT(5)

        !$acc parallel loop async(1) present(target,donor,fc,gc,ff,gf) &
        !$acc& private(packet,neighbor,residualF,residualT,k,dst,src)
        do i=1,nt
            dst=target(i)
            src=donor(0,i)
            call pack_node(strideF,coefficient,ff(:,src),gf(:,src),packet)
            residualF=packet(5:13)
            residualT=packet(14:18)
            !$acc loop seq
            do k=1,8
                src=donor(k,i)
                call pack_node(strideF,coefficient,ff(:,src),gf(:,src),neighbor)
                residualF=residualF+neighbor(5:13)
                if (enableTempNeqFilter) residualT=residualT+neighbor(14:18)
            end do
            packet(5:13)=residualF/9.0_dp
            if (enableTempNeqFilter) packet(14:18)=residualT/9.0_dp
            call unpack_node(strideC,coefficient,packet,scaleF,scaleT,fc(:,dst),gc(:,dst))
        end do
        !$acc end parallel loop
    end subroutine f2c

    subroutine save_coarse_history(l,slot)
        integer, intent(in) :: l,slot

        call save_history(grid(l)%n,size(coupling(l)%fineTarget),grid(l)%stride,gBeta,slot, &
            coupling(l)%coarseDonor,coupling(l)%spaceWeight,coupling(l)%coarseHistory,grid(l)%f,grid(l)%g)
    end subroutine save_coarse_history

    recursive subroutine advance_multilevel(l)
        integer, intent(in) :: l
        integer :: childStep
        real(dp) :: scaleF,scaleT

        if (l<lastLevel) call save_coarse_history(l,1)
        call collide(grid(l)%n,grid(l)%stride,gBeta,1.0_dp/grid(l)%tauF,1.0_dp/grid(l)%tauT, &
            grid(l)%f,grid(l)%g,grid(l)%fPost,grid(l)%gPost)
        ! 同一异步队列保证先碰撞，再用未迁移的分布做曲壁重构，最后迁移并交换接口数据。
        if (l==lastLevel) call bounceback(grid(l)%n,size(flowWalls),size(thermalWalls),flowWalls,thermalWalls, &
            grid(l)%f,grid(l)%g,grid(l)%fPost,grid(l)%gPost)
        call stream(grid(l)%n,grid(l)%pullFrom,grid(l)%receiver, &
            grid(l)%f,grid(l)%g,grid(l)%fPost,grid(l)%gPost)
        if (l==lastLevel) return
        call save_coarse_history(l,2)
        scaleF=0.5_dp*grid(l+1)%tauF/grid(l)%tauF
        scaleT=0.5_dp*grid(l+1)%tauT/grid(l)%tauT
        do childStep=1,2
            call advance_multilevel(l+1)
            call c2f(grid(l+1)%n,size(coupling(l)%fineTarget),grid(l+1)%stride,gBeta,0.5_dp*childStep, &
                scaleF,scaleT,coupling(l)%fineTarget,coupling(l)%coarseHistory,grid(l+1)%f,grid(l+1)%g)
        end do
        call f2c(grid(l)%n,grid(l+1)%n,size(coupling(l)%coarseTarget),grid(l)%stride,grid(l+1)%stride,gBeta, &
            2.0_dp*grid(l)%tauF/grid(l+1)%tauF,2.0_dp*grid(l)%tauT/grid(l+1)%tauT, &
            coupling(l)%coarseTarget,coupling(l)%fineDonor,grid(l)%f,grid(l)%g,grid(l+1)%f,grid(l+1)%g)
    end subroutine advance_multilevel

    subroutine write_case_config(out)
        integer, intent(in) :: out
        integer :: l,s
        real(dp) :: bandLo,bandHi

        write(out,*) 'source = 2DRBRoughnessToppaladoddi2017OpenaccSingleNodeMassConserving.F90'
        write(out,*) 'source_version = 1'
        write(out,*) 'compiler = ',compiler_version()
        write(out,*) 'compiler_options = ',compiler_options()
        write(out,*) 'case = ',caseId,'  smoke = ',smokeRun
        write(out,*) 'Ra_H = ',Rayleigh,'  Pr = ',Prandtl,'  Nu_reference = ',referenceNu
        write(out,*) 'lambda_over_Lz = ',wavelengthRatio,'  peaks_per_wall = ',nint(nx/roughnessWavelength)
        write(out,*) 'h_over_Lz = ',roughnessFraction,'  H_over_Lz = ',lengthUnit/topHeight,'  Lx_over_Lz = ',nx/topHeight
        write(out,*) 'Lx_Lz_H in finest lattice spacing = ',nx,ny,lengthUnit
        write(out,*) 'Thot Tcold Tref = ',Thot,Tcold,Tref
        write(out,*) 'Uff Mach TFF in finest steps = ',freeFallSpeed,Mach,tffUnit
        write(out,*) 'nu kappa gAlpha in finest lattice units = ',viscosity,diffusivity,gBeta
        write(out,*) 'nu kappa in H and Uff units = ',viscosity/(freeFallSpeed*lengthUnit), &
            diffusivity/(freeFallSpeed*lengthUnit)
        write(out,*) 'Initial T = 1-eta + epsilon*sin(2*pi*x/Lx)*sin(pi*eta), epsilon = ',temperaturePerturbation
        write(out,*) 'Thermal wall Li Scheme 2 enabled = ',useLiScheme2
        write(out,*) 'Thermal wall single-node = Chen (2023) eq. 27, gamma=min(2*q,1)'
        write(out,*) 'Velocity wall q < 0.5 = Zhao-Yong single-node eq. 10'
        write(out,*) 'Wall mass correction = area-weighted wall net mass cancelled in f0 at level synchronization'
        write(out,*) 'TFF target/sample/stats_start = ',runEndTff,sampleIntervalTff,statsStartTff
        write(out,*) 'Nu planes z/Lz = 0.25, 0.50, 0.75; periodic dx quadrature and same-level y reconstruction'
        if (lastLevel>0) then
            s=grid(0)%stride
            bandLo=grid(0)%yBounds(1)+zOffset+0.5_dp*s
            bandHi=grid(0)%yBounds(2)+zOffset-0.5_dp*s
            if (min(bandLo,topHeight-bandHi)-crestHeight<fineLayerCells) &
                error stop 'Owned fine-grid band falls short of the requested buffer.'
            write(out,*) 'Coarse ownership interval z/Lz = ',bandLo/topHeight,bandHi/topHeight
            write(out,*) 'Fine buffer beyond lower/upper crest in finest cells = ', &
                bandLo-crestHeight,topHeight-bandHi-crestHeight
            write(out,*) 'Fine/Coarse interface receiver counts = ',size(coupling(0)%fineTarget), &
                size(coupling(0)%coarseTarget)
        end if
        write(out,*) 'Uniform fine-grid fluid nodes = ',nint(fluidArea)
        write(out,*) 'Allocated fluid nodes (including overlap) = ',sum(grid%n)
        write(out,*) 'Allocated fluid node reduction = ',1.0_dp-real(sum(grid%n),dp)/fluidArea
        write(out,*) 'Wall link periodic x coordinates use unwrapped links; geometry seam checks passed.'
        do l=0,lastLevel
            s=grid(l)%stride
            write(out,*) 'Level = ',l,'   Δx/Δx_f, Δt/Δt_f = ',s,s, &
                '   dx/Lz = ',s/topHeight,'   dt/TFF = ',s/tffUnit
            write(out,*) '    active/owning nodes = ',grid(l)%n,count(grid(l)%area>0.0_dp)
            write(out,*) '    nu/kappa lattice = ',viscosity/s,diffusivity/s,' gAlpha lattice = ',gBeta*s
            write(out,*) '    tauF tauT = ',grid(l)%tauF,grid(l)%tauT
        end do
        flush(out)
    end subroutine write_case_config

    subroutine output_mesh()
        integer :: out,l,n
        real(dp) :: x,z

        open(newunit=out,file='wall_geometry.csv',status='new',action='write')
        write(out,'(a)') 'x_over_Lz,z_bottom_over_Lz,z_top_over_Lz'
        do n=0,nx-1
            x=n+xOffset
            write(out,'(es24.16e3,2(",",es24.16e3))') x/topHeight,bottom_height(x)/topHeight,upper_height(x)/topHeight
        end do
        close(out)

        open(newunit=out,file='mesh.csv',status='new',action='write')
        write(out,'(a)') 'level,ix,iy,x_over_Lz,z_over_Lz,dx_over_Lz,owned_area_over_Lz2,interface_receiver'
        do l=0,lastLevel
            do n=1,grid(l)%n
                x=grid(l)%ix(n)+xOffset
                z=grid(l)%iy(n)+zOffset
                write(out,'(i0,2(",",i0),4(",",es24.16e3),",",i0)') l,grid(l)%ix(n),grid(l)%iy(n),x/topHeight, &
                    z/topHeight,grid(l)%stride/topHeight,grid(l)%area(n)/topHeight**2,grid(l)%receiver(n)
            end do
        end do
        close(out)
    end subroutine output_mesh

    subroutine output_field(itc,outTimes)
        integer(int64), intent(in) :: itc
        integer, intent(in) :: outTimes
        integer :: out,l,n
        real(dp) :: rho,u,v,T,Fy
        character(len=40) :: filename

        write(filename,'(a,i0,a)') 'fields_step_',itc,'.csv'
        open(newunit=out,file=trim(filename),status='new',action='write')
        write(out,'(a)') 'level,ix,iy,x_over_Lz,z_over_Lz,area_over_Lz2,rho,T,u_over_Uff,w_over_Uff,speed_over_Uff'
        do l=0,lastLevel
            do n=1,grid(l)%n
                if (grid(l)%area(n)<=0.0_dp) cycle
                call macro(grid(l)%stride,gBeta,grid(l)%f(:,n),grid(l)%g(:,n),rho,u,v,T,Fy)
                write(out,'(i0,2(",",i0),8(",",es24.16e3))') l,grid(l)%ix(n),grid(l)%iy(n), &
                    (grid(l)%ix(n)+xOffset)/topHeight,(grid(l)%iy(n)+zOffset)/topHeight, &
                    grid(l)%area(n)/topHeight**2,rho,T,u/freeFallSpeed,v/freeFallSpeed,hypot(u,v)/freeFallSpeed
            end do
        end do
        close(out)
        write(outTimes,'(i0,",",es24.16e3,",",a)') itc,real(itc,dp)/tffUnit,trim(filename)
        flush(outTimes)
    end subroutine output_field

    subroutine write_diagnostics(itc,out)
        integer(int64), intent(in) :: itc
        integer, intent(in) :: out
        integer :: l,n
        real(dp) :: rho,u,v,T,Fy,area,mass,thermalContent,maxSpeed,Tmin,Tmax,heatResidual
        real(dp) :: wallHeat,heatHot,heatCold
        real(dp) :: wallMassHot,wallMassCold,wallMassNet,correctedWallMassNet

        mass=0.0_dp
        thermalContent=0.0_dp
        maxSpeed=0.0_dp
        Tmin=huge(1.0_dp)
        Tmax=-Tmin
        do l=0,lastLevel
            if (.not.all(ieee_is_finite(grid(l)%f)).or..not.all(ieee_is_finite(grid(l)%g))) &
                error stop 'Nonfinite distribution.'
            do n=1,grid(l)%n
                if (sum(grid(l)%f(:,n))<=0.0_dp) error stop 'Nonpositive density.'
                area=grid(l)%area(n)
                if (area<=0.0_dp) cycle
                call macro(grid(l)%stride,gBeta,grid(l)%f(:,n),grid(l)%g(:,n),rho,u,v,T,Fy)
                mass=mass+area*rho
                thermalContent=thermalContent+area*T
                maxSpeed=max(maxSpeed,hypot(u,v))
                Tmin=min(Tmin,T)
                Tmax=max(Tmax,T)
            end do
        end do
        wallHeat=sum(thermalWalls%heatTotal)
        heatHot=sum(thermalWalls%heatStep,mask=thermalWalls%wall==hotWall)
        heatCold=-sum(thermalWalls%heatStep,mask=thermalWalls%wall==coldWall)
        heatResidual=0.0_dp
        if (itc>0) heatResidual=(thermalContent-previousHeat-(wallHeat-previousWallHeat))/real(itc-previousOutputItc,dp)
        previousHeat=thermalContent
        previousWallHeat=wallHeat
        previousOutputItc=itc
        if (.not.all(ieee_is_finite(flowWalls%massTotal)).or..not.ieee_is_finite(wallCorrectionTotal)) &
            error stop 'Nonfinite cumulative wall mass.'
        wallMassHot=sum(flowWalls%massTotal,mask=flowWalls%wall==hotWall)
        wallMassCold=sum(flowWalls%massTotal,mask=flowWalls%wall==coldWall)
        wallMassNet=wallMassHot+wallMassCold
        correctedWallMassNet=wallMassNet+wallCorrectionTotal
        write(out,'(i0,18(",",es24.16e3))') itc,real(itc,dp)/tffUnit,mass,mass/fluidArea-1.0_dp, &
            Tmin,Tmax,maxSpeed/freeFallSpeed,sqrt(3.0_dp)*maxSpeed,heatHot,heatCold,heatResidual, &
            wallMassHot,wallMassCold,wallMassNet,wallMassNet/fluidArea,mass-fluidArea-wallMassNet, &
            wallCorrectionTotal,correctedWallMassNet,mass-fluidArea-correctedWallMassNet
        flush(out)
    end subroutine write_diagnostics

    subroutine initialize_nu(zOffset)
        real(dp), intent(in) :: zOffset ! 0 级全局 y 下标为 0 时的实际格心坐标，以最细格距计
        integer :: section, stride, nColumn, column, first, a, b, c, node, window
        real(dp) :: coordinate, fraction, denominator, numerator, width, requiredArea

        stride=grid(0)%stride
        if (mod(nx,stride)/=0) error stop 'Nu sections require complete periodic rows.'
        nColumn=nx/stride
        allocate(nuNode(0:3,nColumn,3))
        requiredArea=real(stride,dp)**2
        do section=1,3
            coordinate=(0.25_dp*section*topHeight-zOffset)/stride
            first=floor(coordinate)-1
            fraction=coordinate-first
            ! 4 点 Lagrange 插值及其解析导数，覆盖精确 z/Lz=1/4,1/2,3/4。
            do a=0,3
                denominator=1.0_dp
                numerator=1.0_dp
                do b=0,3
                    if (a==b) cycle
                    denominator=denominator*(a-b)
                    numerator=numerator*(fraction-b)
                end do
                nuInterp(a,section)=numerator/denominator
                nuDerivative(a,section)=0.0_dp
                do b=0,3
                    if (a==b) cycle
                    numerator=1.0_dp
                    do c=0,3
                        if (c==a.or.c==b) cycle
                        numerator=numerator*(fraction-c)
                    end do
                    nuDerivative(a,section)=nuDerivative(a,section)+numerator/(denominator*stride)
                end do
                do column=1,nColumn
                    node=node_at(0,(column-1)*stride,(first+a)*stride)
                    if (node<=0) error stop 'Missing flow node in Nu section stencil.'
                    if (grid(0)%receiver(node)/=0.or.abs(grid(0)%area(node)-requiredArea)>epsilon(1.0_dp)) &
                        error stop 'Nu section stencil must belong entirely to the interior of level zero.'
                    nuNode(a,column,section)=node
                end do
            end do
        end do

        if (runEndTff<=statsStartTff.or.statsStartTff<0.0_dp) error stop 'Invalid Nu statistics window.'
        width=(runEndTff-statsStartTff)/nuBlockCount
        do window=1,nuBlockCount
            nuLower(window)=statsStartTff+(window-1)*width
            nuUpper(window)=statsStartTff+window*width
        end do
        nuUpper(nuBlockCount)=runEndTff
        nuLower(nuWholeWindow)=statsStartTff
        nuUpper(nuWholeWindow)=runEndTff
        nuLower(nuHalf1)=statsStartTff
        nuUpper(nuHalf1)=0.5_dp*(statsStartTff+runEndTff)
        nuLower(nuHalf2)=nuUpper(nuHalf1)
        nuUpper(nuHalf2)=runEndTff
        nuCovered=0.0_dp
        nuIntegral=0.0_dp
        nuPrevTff=-1.0_dp
        nuPrev=0.0_dp
        open(newunit=nuHistoryUnit,file='nu_history.csv',status='new',action='write')
        write(nuHistoryUnit,'(a)') 't_over_tff,Nu25_cond,Nu25_conv,Nu25,Nu50_cond,Nu50_conv,Nu50,'// &
            'Nu75_cond,Nu75_conv,Nu75,stats_covered_tff,Nu25_running,Nu50_running,Nu75_running'
    end subroutine initialize_nu

    subroutine sample_nu(itc)
        integer(int64), intent(in) :: itc
        integer :: section, stride, a, node, column, left
        real(dp) :: values(9), rho, u, v, T, Fy, cond, conv, factor, atTff

        stride=grid(0)%stride
        if (mod(itc,int(stride,int64))/=0_int64) error stop 'Nu sampling requires synchronized fine and coarse steps.'
        do section=1,3
            cond=0.0_dp
            conv=0.0_dp
            do column=1,size(nuNode,2)
                do a=0,3
                    node=nuNode(a,column,section)
                    call macro(stride,gBeta,grid(0)%f(:,node),grid(0)%g(:,node),rho,u,v,T,Fy)
                    cond=cond-nuDerivative(a,section)*T
                    conv=conv+nuInterp(a,section)*v*T
                end do
            end do
            ! x 方向每列的物理长度为 stride；宏观 v 保留 Guo 力的半步修正。
            factor=lengthUnit*stride/(nx*deltaT)
            left=3*(section-1)
            values(left+1)=factor*cond
            values(left+2)=factor*conv/diffusivity
            values(left+3)=sum(values(left+1:left+2))
        end do
        if (.not.all(ieee_is_finite(values))) error stop 'Nonfinite section Nusselt number.'
        atTff=real(itc,dp)/tffUnit
        call accumulate_section_nu(atTff,values)
        write(nuHistoryUnit,'(es24.16e3,10(",",es24.16e3))',advance='no') atTff,values,nuCovered(nuWholeWindow)
        if (nuCovered(nuWholeWindow)>0.0_dp) then
            write(nuHistoryUnit,'(3(",",es24.16e3))') nuIntegral(nuTotal,nuWholeWindow)/nuCovered(nuWholeWindow)
        else
            write(nuHistoryUnit,'(a)') ',,,'
        end if
        flush(nuHistoryUnit)
    end subroutine sample_nu

    subroutine accumulate_section_nu(atTff,values)
        real(dp), intent(in) :: atTff,values(9)
        integer :: window
        real(dp) :: t0,t1,span,f0,f1

        if (nuPrevTff>=0.0_dp) then
            span=atTff-nuPrevTff
            if (span<=0.0_dp) error stop 'Nu sampling times must strictly increase.'
            ! 在采样点间线性插值，裁到区间端点后用实际 TFF 长度作梯形积分。
            do window=1,nuWholeWindow
                t0=max(nuPrevTff,nuLower(window))
                t1=min(atTff,nuUpper(window))
                if (t1<=t0) cycle
                f0=(t0-nuPrevTff)/span
                f1=(t1-nuPrevTff)/span
                nuIntegral(:,window)=nuIntegral(:,window)+0.5_dp*(t1-t0)* &
                    ((2.0_dp-f0-f1)*nuPrev+(f0+f1)*values)
                nuCovered(window)=nuCovered(window)+(t1-t0)
            end do
        end if
        nuPrev=values
        nuPrevTff=atTff
    end subroutine accumulate_section_nu

    subroutine finalize_nu(compareReference)
        logical, intent(in) :: compareReference
        integer :: out, window, fineFluid, coarseFluid
        real(dp) :: tol, means(3), half1(3), half2(3), scale
        logical :: covered(nuWholeWindow)
        character(len=24) :: fluxError, referenceError, halfDrift
        character(len=12) :: status

        close(nuHistoryUnit)
        tol=512.0_dp*epsilon(1.0_dp)*max(1.0_dp,runEndTff)
        covered=abs(nuCovered-(nuUpper-nuLower))<=tol.and.nuCovered>0.0_dp
        open(newunit=out,file='nu_blocks.csv',status='new',action='write')
        write(out,'(a)') 'window,t_start_tff,t_end_tff,t_covered_tff,Nu25_cond,Nu25_conv,Nu25,'// &
            'Nu50_cond,Nu50_conv,Nu50,Nu75_cond,Nu75_conv,Nu75'
        do window=1,nuWholeWindow
            ! window=1..5 为五个等长块；6/7 为前后半程；8 为整个统计窗口。
            write(out,'(i0,3(",",es24.16e3))',advance='no') window,nuLower(window),nuUpper(window),nuCovered(window)
            if (covered(window)) then
                write(out,'(9(",",es24.16e3))') nuIntegral(:,window)/nuCovered(window)
            else
                write(out,'(a)') ',,,,,,,,,'
            end if
        end do
        close(out)

        referenceError=''
        fluxError=''
        halfDrift=''
        status='incomplete'
        if (all(covered)) then
            means=nuIntegral(nuTotal,nuWholeWindow)/nuCovered(nuWholeWindow)
            half1=nuIntegral(nuTotal,nuHalf1)/nuCovered(nuHalf1)
            half2=nuIntegral(nuTotal,nuHalf2)/nuCovered(nuHalf2)
            scale=abs(means(2))
            if (scale>sqrt(epsilon(1.0_dp))) then
                write(fluxError,'(es24.16e3)') 100.0_dp*(maxval(means)-minval(means))/scale
                write(halfDrift,'(es24.16e3)') 100.0_dp*abs(half1(2)-half2(2))/scale
                if (compareReference) &
                    write(referenceError,'(es24.16e3)') 100.0_dp*abs(means(2)-referenceNu)/referenceNu
                status='complete'
                if (.not.compareReference) status='smoke'
            else
                status='zero_mid_nu'
            end if
        end if
        fineFluid=count(grid(lastLevel)%area>0.0_dp)
        coarseFluid=0
        if (lastLevel>0) coarseFluid=count(grid(0)%area>0.0_dp)
        open(newunit=out,file='benchmark_summary.csv',status='new',action='write')
        write(out,'(a)') 'case,Ra,lambda,Nu_ref,Nu25_mean,Nu50_mean,Nu75_mean,E_ref_pct,E_flux_pct,'// &
            'Nu50_halves_drift_pct,stats_start_tff,stats_end_tff,stats_covered_tff,fine_owned_nodes,coarse_owned_nodes,status'
        write(out,'(a,i0,3(",",es24.16e3))',advance='no') 'Case',caseId,Rayleigh,wavelengthRatio,referenceNu
        if (all(covered)) then
            write(out,'(3(",",es24.16e3))',advance='no') means
        else
            write(out,'(a)',advance='no') ',,,'
        end if
        write(out,'(3(",",a),3(",",es24.16e3),2(",",i0),",",a)') trim(adjustl(referenceError)), &
            trim(adjustl(fluxError)),trim(adjustl(halfDrift)),nuLower(nuWholeWindow),nuUpper(nuWholeWindow), &
            nuCovered(nuWholeWindow),fineFluid,coarseFluid,trim(status)
        close(out)
    end subroutine finalize_nu

end module solver


program main
    use solver
    use openacc, only: acc_init, acc_get_num_devices, acc_get_device_num, acc_device_nvidia
    implicit none
    integer :: configOut,fieldTimesOut,diagOut,ios,l,sampleIndex,fieldIndex
    integer(int64) :: itc,nextSample,fieldSteps(3),stepBegin,stepEnd,ticksPerSecond

    call configure_case()
    if (acc_get_num_devices(acc_device_nvidia)<1) error stop 'This executable requires an NVIDIA GPU.'
    call acc_init(acc_device_nvidia)
    open(newunit=configOut,file='case_config.txt',status='new',action='write',iostat=ios)
    if (ios/=0) error stop 'Cannot create case_config.txt. Run each case in a new, writable directory.'
    write(configOut,*) 'Requested case ID = ',caseId
    call system_clock(stepBegin,ticksPerSecond)
    call initial()
    call system_clock(stepEnd)
    setupTime=real(stepEnd-stepBegin,dp)/ticksPerSecond
    call write_case_config(configOut)
    write(configOut,*) 'OpenACC NVIDIA device = ',acc_get_device_num(acc_device_nvidia)
    flush(configOut)
    call initialize_nu(zOffset)

    open(newunit=fieldTimesOut,file='field_times.csv',status='new',action='write')
    write(fieldTimesOut,'(a)') 'fine_step,t_over_tff,file'
    open(newunit=diagOut,file='diagnostics.csv',status='new',action='write')
    write(diagOut,'(a)') 'fine_step,t_over_tff,mass_lattice,mass_rel_change,Tmin,Tmax,'// &
        'max_speed_over_Uff,maxMach,heat_in_link,heat_out_link,heat_balance_per_fine_step,'// &
        'wall_mass_hot_cumulative,wall_mass_cold_cumulative,wall_mass_cumulative,'// &
        'wall_mass_rel_cumulative,mass_change_minus_wall_cumulative,'// &
        'wall_mass_correction_cumulative,wall_mass_net_after_correction_cumulative,mass_change_minus_corrected_wall_cumulative'
    if (.not.smokeRun) call output_mesh()

    call write_diagnostics(0_int64,diagOut)
    call sample_nu(0_int64)
    fieldSteps(1)=coarseStride*nint(200.0_dp*tffUnit/coarseStride,kind=int64)
    fieldSteps(2)=coarseStride*nint(400.0_dp*tffUnit/coarseStride,kind=int64)
    fieldSteps(3)=itcMax
    fieldIndex=1
    if (smokeRun) fieldIndex=3
    sampleIndex=1
    nextSample=coarseStride*nint(sampleIndex*sampleIntervalTff*tffUnit/coarseStride,kind=int64)
    call device_data(1)        ! 初始化后一次性上传各层分布函数和接口/壁面连线
    call system_clock(stepBegin)
    do itc=int(coarseStride,int64),itcMax,int(coarseStride,int64)
        call advance_multilevel(0)
        call correct_wall_mass(size(flowWalls),flowWalls,fluidArea,wallDensityShift,wallCorrectionTotal)
        if (itc==nextSample.or.itc==fieldSteps(fieldIndex).or.itc==itcMax) call device_data(0)
        if (itc==nextSample.or.itc==itcMax) then
            call write_diagnostics(itc,diagOut)
            call sample_nu(itc)
            sampleIndex=sampleIndex+1
            nextSample=coarseStride*nint(sampleIndex*sampleIntervalTff*tffUnit/coarseStride,kind=int64)
        end if
        if (itc==fieldSteps(fieldIndex)) then
            call output_field(itc,fieldTimesOut)
            fieldIndex=min(3,fieldIndex+1)
        end if
    end do
    call system_clock(stepEnd)
    advanceTime=real(stepEnd-stepBegin,dp)/ticksPerSecond
    call device_data(-1)
    call finalize_nu(.not.smokeRun)
    write(configOut,*) 'End fine step / TFF = ',itcMax,real(itcMax,dp)/tffUnit
    write(configOut,*) 'Grid initialization and main loop wall seconds = ',setupTime,advanceTime
    do l=0,lastLevel
        write(configOut,*) 'Level ',l,' completed steps = ',itcMax/grid(l)%stride
    end do
    close(configOut)
    close(fieldTimesOut)
    close(diagOut)
    write(*,'(a,i0,a,i0,a,f10.5,a)') 'Case ',caseId,' completed ',itcMax,' fine steps (',real(itcMax,dp)/tffUnit,' TFF).'
end program main
