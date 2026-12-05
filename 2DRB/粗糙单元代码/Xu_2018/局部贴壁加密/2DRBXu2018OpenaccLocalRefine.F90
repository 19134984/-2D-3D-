! Xu 等 (IJHMT 121, 2018), 图 2 和表 1；沿四壁及每个矩形肋轮廓局部加密。
! 从 2DRBXu2018Openacc.F90 派生；物理模型、半步长壁面反弹和粗细交换公式不变。
! nvfortran -O3 -acc -gpu=cc60 2DRBXu2018OpenaccLocalRefine.F90 -o xu2018_local
! 从各自算例目录运行 xu2018_local [case.nml]；公共参数可直接在 commondata 中修改。
module commondata
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none

    integer :: ny=640, nGridLevels=2, finsPerPlate=8     ! 方腔边长的最细格数、总层数、每板肋数 S（0 为光滑壁）
    integer :: fineLayerCells=0                          ! 四壁及每个肋表面外的局部细带宽，0 取 max(6,ny/32)
    real(dp) :: Rayleigh=1.5e8_dp, Prandtl=1.0_dp, Mach=0.08_dp  ! 默认复现表 4 的 S=8 算例；Mach 按自由落体速度定义
    real(dp), parameter :: Thot=0.5_dp, Tcold=-0.5_dp, Tref=0.5_dp*(Thot+Tcold), deltaT=Thot-Tcold
    real(dp) :: temperaturePerturbation=0.001_dp          ! 无量纲初始温度扰动；初始宏观速度为零
    logical :: hydrostaticStart=.true.                   ! 以线性底温场设置静水初压，抑制启动时的整腔声波
    logical :: enableBuoyancy=.true.                     ! 关闭浮力可单独检验平板导热，nu、kappa 仍按输入的 Ra、Pr 计算
    real(dp) :: endTimeFf=1200.0_dp, sampleEveryFf=0.25_dp, checkpointEveryFf=100.0_dp
    integer :: stopAfterSteps=0, sampleEverySteps=0       ! 短测可覆盖终点、采样间隔，均按最细步计数
    logical :: writeField=.false.                        ! 终场 CSV 含格心、步长和不重复的积分面积
    character(len=512) :: restartFile=''                  ! 从已同步的二进制分布函数续算；终点以全程累计步计
    logical, parameter :: enableTempNeqFilter=.true.
    integer :: nx,lastLevel,coarseStride,roughWidth,roughHeight,sideGap,finGap,pitch,fluidArea
    integer :: itc_max,outputIntervalItc,checkpointIntervalItc
    real(dp) :: lengthUnit,freeFallSpeed,viscosity,diffusivity,gBeta,fineDtFf

    integer, parameter :: ex(0:8)=[0,1,0,-1,0,1,-1,-1,1], ey(0:8)=[0,0,1,0,-1,1,1,-1,-1]
    integer, parameter :: opp(0:8)=[0,3,4,1,2,7,8,5,6]
    real(dp), parameter :: wf(0:8)=[4.0_dp/9,1.0_dp/9,1.0_dp/9,1.0_dp/9,1.0_dp/9, &
        1.0_dp/36,1.0_dp/36,1.0_dp/36,1.0_dp/36]
    real(dp), parameter :: wt(0:4)=[1.0_dp/3,1.0_dp/6,1.0_dp/6,1.0_dp/6,1.0_dp/6]
    integer, parameter :: hotWall=-1, coldWall=-2, adiabaticWall=-3
    integer, parameter :: fromCoarse=-1, fromFine=1
    integer, parameter :: nPacket=18                      ! rho,u,v,T, 9 个流场残差、5 个温度残差

    type grid_level
        integer :: stride,n,box(4)
        integer :: coreY(2),nGrooves                    ! 粗区中央带及伸入沟槽的粗网格列
        integer, allocatable :: grooveX(:,:)           ! 各粗网格沟槽列的左右粗格点边界
        real(dp) :: tauF,tauT,ownedBox(4)
        integer, allocatable :: nodeAt(:,:),ix(:),iy(:),pullFrom(:,:),receiver(:)
        real(dp), allocatable :: area(:),f(:,:),fPost(:,:),g(:,:),gPost(:,:)
    end type grid_level

    type level_interface
        integer, allocatable :: fineTarget(:), coarseDonor(:,:), coarseTarget(:), fineDonor(:,:)
        real(dp), allocatable :: spaceWeight(:,:), coarseHistory(:,:,:)
    end type level_interface

    type(grid_level), allocatable :: grid(:)
    type(level_interface), allocatable :: coupling(:)
end module commondata

module solver
    use commondata
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
contains
    subroutine configure()
        integer :: input,io
        character(len=512) :: filename,message
        namelist /benchmark/ ny,nGridLevels,finsPerPlate,fineLayerCells,Rayleigh,Prandtl,Mach, &
            temperaturePerturbation,hydrostaticStart,enableBuoyancy,endTimeFf,sampleEveryFf,checkpointEveryFf, &
            stopAfterSteps,sampleEverySteps,writeField,restartFile

        if (command_argument_count()>1) error stop 'Usage: xu2018_local [case.nml]'
        if (command_argument_count()==1) then
            call get_command_argument(1,filename,status=io)
            if (io/=0) error stop 'Invalid input filename.'
            open(newunit=input,file=filename,status='old',action='read')
            read(input,nml=benchmark,iostat=io,iomsg=message)
            if (io/=0) then
                write(*,'(a)') trim(message)
                error stop 'Invalid benchmark namelist.'
            end if
            close(input)
        end if
        if (nGridLevels<1.or.nGridLevels>2) error stop 'Local contour variant: use one or two grid levels.'
        if (min(Rayleigh,Prandtl,Mach,endTimeFf,sampleEveryFf)<=0.or.checkpointEveryFf<0) &
            error stop 'Invalid physical parameter or time interval.'
        if (min(stopAfterSteps,sampleEverySteps)<0) error stop 'Negative step count.'
        nx=ny
        lastLevel=nGridLevels-1
        coarseStride=2**lastLevel
        if (ny<16.or.mod(ny,coarseStride)/=0) error stop 'Grid must align with the coarse stride.'
        call configure_fins()
        fluidArea=nx*ny-2*finsPerPlate*roughWidth*roughHeight
        if (fineLayerCells==0) fineLayerCells=max(6,ny/32)
        if (lastLevel>0.and.fineLayerCells<3) error stop 'Keep wall-gradient and coupling stencils apart.'
        lengthUnit=real(ny,dp)
        freeFallSpeed=Mach/sqrt(3.0_dp)
        viscosity=freeFallSpeed*lengthUnit*sqrt(Prandtl/Rayleigh)
        diffusivity=viscosity/Prandtl
        gBeta=freeFallSpeed**2/(lengthUnit*deltaT)
        if (.not.enableBuoyancy) gBeta=0.0_dp
        fineDtFf=freeFallSpeed/lengthUnit
        itc_max=coarseStride*ceiling(endTimeFf/(coarseStride*fineDtFf))
        outputIntervalItc=coarseStride*ceiling(sampleEveryFf/(coarseStride*fineDtFf))
        checkpointIntervalItc=coarseStride*ceiling(checkpointEveryFf/(coarseStride*fineDtFf))
        if (stopAfterSteps>0) itc_max=stopAfterSteps
        if (sampleEverySteps>0) outputIntervalItc=sampleEverySteps
        if (mod(itc_max,coarseStride)/=0.or.mod(outputIntervalItc,coarseStride)/=0) &
            error stop 'Stop and sampling must be at synchronized fine steps.'
        allocate(grid(0:lastLevel),coupling(0:lastLevel-1))
    end subroutine configure

    subroutine configure_fins()
        integer, parameter :: geometryDenominator=400
        integer :: dimensions(4)

        ! 表 1 顺序为 h/H、d/D、l_w/D、l_s/D。方腔 H=D，以 1/400 为单位保留精确尺寸。
        select case (finsPerPlate)
        case (0)
            dimensions=0
        case (4)
            dimensions=[50,10,45,90]
        case (8)
            dimensions=[40,5,40,40]
        case (12)
            dimensions=[28,2,34,28]
        case default
            error stop 'Use finsPerPlate=4, 8, 12 (Table 1), or 0 (smooth walls).'
        end select
        dimensions=ny*dimensions
        if (any(mod(dimensions,geometryDenominator)/=0)) &
            error stop 'Fin walls must lie on fine grid faces. Use ny divisible by 80 for S=4/8 or by 200 for S=12.'
        dimensions=dimensions/geometryDenominator
        roughHeight=dimensions(1)
        roughWidth=dimensions(2)
        sideGap=dimensions(3)
        finGap=dimensions(4)
        pitch=roughWidth+finGap
        if (finsPerPlate==0) return
        if (2*sideGap+finsPerPlate*roughWidth+(finsPerPlate-1)*finGap/=nx) &
            error stop 'Fin widths and gaps must span the plate.'
    end subroutine configure_fins

    logical function is_fluid(x,y)
        integer, intent(in) :: x,y

        is_fluid=.false.
        if (y<0.or.y>=ny) return
        if (x<0.or.x>=nx) return
        is_fluid=.true.
        if (y>=roughHeight.and.y<ny-roughHeight) return
        if (x<sideGap.or.x>=nx-sideGap) return
        is_fluid=mod(x-sideGap,pitch)>=roughWidth
    end function is_fluid

    logical function in_coarse_region(l,x,y,pad,strict)
        integer, intent(in) :: l,x,y,pad
        logical, intent(in) :: strict
        integer :: inset,b

        ! 粗域 = 中央矩形带 + 允许伸入沟槽的粗网格列，四周及各肋外侧保留细带。
        ! 两个矩形方向分别向内缩 pad，得到原粗细交换所需的完整接收轮廓和供体轮廓。
        inset=pad
        if (strict) inset=inset+1
        in_coarse_region=.false.
        if (x<grid(l)%box(1)+inset.or.x>grid(l)%box(2)-inset.or. &
            y<grid(l)%box(3)+inset.or.y>grid(l)%box(4)-inset) return
        if (y>=grid(l)%coreY(1)+inset.and.y<=grid(l)%coreY(2)-inset) then
            in_coarse_region=.true.
            return
        end if
        do b=1,grid(l)%nGrooves
            if (x>=grid(l)%grooveX(1,b)+inset.and.x<=grid(l)%grooveX(2,b)-inset) then
                in_coarse_region=.true.
                return
            end if
        end do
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
        integer :: s

        node=0
        if (x<0.or.x>=nx.or.y<0.or.y>=ny) return
        s=grid(l)%stride
        if (mod(x,s)/=0.or.mod(y,s)/=0) return
        node=grid(l)%nodeAt(x/s,y/s)
    end function node_at

    subroutine build_grid(l)
        integer, intent(in) :: l
        integer :: i,j,n,s,band,nxLevel,nyLevel,b,xl,xr
        integer :: box(4),coreY(2)

        s=2**(lastLevel-l)
        grid(l)%stride=s
        grid(l)%tauF=0.5_dp+3.0_dp*viscosity/s
        grid(l)%tauT=0.5_dp+3.0_dp*diffusivity/s
        if (l<lastLevel) then
            band=fineLayerCells*(lastLevel-l)
            ! 先构造仅避开四个基板/侧壁的粗域外框，再在各肋附近切去局部细带。
            box=[band,nx-1-band,band,ny-1-band]
            box(1:3:2)=box(1:3:2)+modulo(-box(1:3:2),s)
            box(2:4:2)=box(2:4:2)-modulo(box(2:4:2),s)
            coreY=[roughHeight+band,ny-1-roughHeight-band]
            coreY(1)=coreY(1)+modulo(-coreY(1),s)
            coreY(2)=coreY(2)-modulo(coreY(2),s)
            if (coreY(2)-coreY(1)<5*s.or.box(2)-box(1)<5*s) &
                error stop 'The core is too narrow for the refinement stencils.'
            grid(l)%box=box
            grid(l)%coreY=coreY
            grid(l)%nGrooves=0
            allocate(grid(l)%grooveX(2,finsPerPlate+1))
            ! 上下肋对齐，因此两个壁面的粗网格沟槽列使用同一组横向范围。
            ! 沟槽两侧都至少留出 band 个最细格；粗域边界只向远离物理壁面的方向对齐。
            ! 小于 5 个粗格距的窄列（含边缘列）不强行插入粗网格，避免三点/四点插值模板不足。
            if (finsPerPlate>0.and.min(coreY(1)-box(3),box(4)-coreY(2))>=5*s) then
                do b=0,finsPerPlate
                    xl=box(1)
                    xr=box(2)
                    if (b>0) xl=max(xl,sideGap+(b-1)*pitch+roughWidth+band)
                    if (b<finsPerPlate) xr=min(xr,sideGap+b*pitch-1-band)
                    xl=xl+modulo(-xl,s)
                    xr=xr-modulo(xr,s)
                    if (xr-xl<5*s) cycle
                    grid(l)%nGrooves=grid(l)%nGrooves+1
                    grid(l)%grooveX(:,grid(l)%nGrooves)=[xl,xr]
                end do
            end if
            ! 两个接收轮廓的几何中线切分积分权重；坐标 0.5 对应第一个最细格心。
            grid(l)%ownedBox=box+0.5_dp+0.5_dp*s*[1,-1,1,-1]
        end if

        nxLevel=(nx-1)/s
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

    integer function wall_kind(x,y)
        integer, intent(in) :: x,y
        ! 左右是绝热固壁，上下基板及对应的肋表面为恒温壁。
        if ((x<0.or.x>=nx).and.y>=0.and.y<ny) then
            wall_kind=adiabaticWall
        else if (y<ny/2) then
            wall_kind=hotWall
        else
            wall_kind=coldWall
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
                    src=wall_kind(x,y)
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

    pure real(dp) function overlap_length(a,b,c,d) result(width)
        real(dp), intent(in) :: a,b,c,d

        width=max(0.0_dp,min(b,d)-max(a,c))
    end function overlap_length

    real(dp) function region_width(l,xa,xb,plane) result(width)
        integer, intent(in) :: l
        real(dp), intent(in) :: xa,xb,plane
        integer :: b
        real(dp) :: pad,yl,yr,xl,xr

        ! 中央带与沟槽列用同一条独占积分界面；横截面不重复统计重叠区域。
        width=0.0_dp
        if (plane<grid(l)%ownedBox(3).or.plane>=grid(l)%ownedBox(4)) return
        pad=0.5_dp*grid(l)%stride
        yl=grid(l)%coreY(1)+0.5_dp+pad
        yr=grid(l)%coreY(2)+0.5_dp-pad
        if (plane>=yl.and.plane<yr) then
            width=overlap_length(xa,xb,grid(l)%ownedBox(1),grid(l)%ownedBox(2))
        else
            do b=1,grid(l)%nGrooves
                xl=grid(l)%grooveX(1,b)+0.5_dp+pad
                xr=grid(l)%grooveX(2,b)+0.5_dp-pad
                width=width+overlap_length(xa,xb,xl,xr)
            end do
        end if
    end function region_width

    real(dp) function region_area(l,xa,xb,ya,yb) result(area)
        integer, intent(in) :: l
        real(dp), intent(in) :: xa,xb,ya,yb
        real(dp) :: pad,yl,yr,xl,xr,coreHeight,grooveHeight
        integer :: b

        ! 将粗域独占面积拆成中央带和上下沟槽列，二者互不重叠。
        pad=0.5_dp*grid(l)%stride
        yl=grid(l)%coreY(1)+0.5_dp+pad
        yr=grid(l)%coreY(2)+0.5_dp-pad
        coreHeight=overlap_length(ya,yb,yl,yr)
        grooveHeight=overlap_length(ya,yb,grid(l)%ownedBox(3),grid(l)%ownedBox(4))-coreHeight
        area=overlap_length(xa,xb,grid(l)%ownedBox(1),grid(l)%ownedBox(2))*coreHeight
        do b=1,grid(l)%nGrooves
            xl=grid(l)%grooveX(1,b)+0.5_dp+pad
            xr=grid(l)%grooveX(2,b)+0.5_dp-pad
            area=area+overlap_length(xa,xb,xl,xr)*grooveHeight
        end do
    end function region_area

    subroutine build_owned_areas()
        integer :: l,n
        real(dp) :: total,x,y,h,area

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

    subroutine initial()
        integer :: l,n,k,hot(4),cold(4),insulated(4),flank,base,nFlatHot,nFlatCold
        real(dp), parameter :: pi=acos(-1.0_dp)
        real(dp) :: x,y,T,Fy,pressureAmplitude,rho0,meanDensity

        do l=0,lastLevel
            call build_grid(l)
            call build_links(l)
            if (l>0) call build_interface(l-1)
        end do
        call build_owned_areas()
        do k=1,4
            hot(k)=count(grid(lastLevel)%pullFrom(k,:)==hotWall)
            cold(k)=count(grid(lastLevel)%pullFrom(k,:)==coldWall)
            insulated(k)=count(grid(lastLevel)%pullFrom(k,:)==adiabaticWall)
        end do
        flank=finsPerPlate*roughHeight
        if (any(hot/=[flank,nx,flank,0]).or.any(cold/=[flank,0,flank,nx]).or.any(insulated/=[ny,0,ny,0])) &
            error stop 'Thermal link directions disagree with the prescribed hot, cold or side walls.'
        base=nx-finsPerPlate*roughWidth
        nFlatHot=count(grid(lastLevel)%iy==0.and.grid(lastLevel)%pullFrom(2,:)==hotWall)
        nFlatCold=count(grid(lastLevel)%iy==ny-1.and.grid(lastLevel)%pullFrom(4,:)==coldWall)
        if (nFlatHot/=base.or.nFlatCold/=base) error stop 'Exposed flat plate segments have incorrect temperatures.'
        write(*,'(a,3(1x,i0))') 'Thermal links (hot, cold, insulated):',sum(hot),sum(cold),sum(insulated)
        write(*,'(a,2(1x,i0),a,i0)') 'Fine grid:',nx,ny,'; owned fluid area=',fluidArea
        ! c_s^2 d(ln rho)/dy = gBeta*(T_base-Tref)。用独占面积将初始平均密度归一为 1。
        pressureAmplitude=0.0_dp
        if (hydrostaticStart) pressureAmplitude=1.5_dp*gBeta*deltaT*lengthUnit
        meanDensity=0.0_dp
        do l=0,lastLevel
            do n=1,grid(l)%n
                y=(grid(l)%iy(n)+0.5_dp)/ny
                meanDensity=meanDensity+grid(l)%area(n)*exp(pressureAmplitude*y*(1.0_dp-y))
            end do
        end do
        meanDensity=meanDensity/fluidArea
        do l=0,lastLevel
            write(*,'(a,i0,a,i0,a,i0,a,2(1x,f11.8))') 'L',l,' spacing=',grid(l)%stride, &
                ' nodes=',grid(l)%n,' tauF/tauT=',grid(l)%tauF,grid(l)%tauT
            do n=1,grid(l)%n
                x=(grid(l)%ix(n)+0.5_dp)/nx
                y=(grid(l)%iy(n)+0.5_dp)/ny
                T=Thot-deltaT*y+temperaturePerturbation*deltaT*cos(pi*x)*sin(pi*y)
                rho0=exp(pressureAmplitude*y*(1.0_dp-y))/meanDensity
                Fy=buoyancy(grid(l)%stride,gBeta,rho0,T)
                grid(l)%f(:,n)=equilibrium(rho0,0.0_dp,0.0_dp)-0.5_dp*forcing(0.0_dp,0.0_dp,Fy)
                ! 在线性底温场上初始化导热非平衡分量，零阶矩仍为 T；平板无浮力时为离散精确解。
                grid(l)%g(:,n)=equilibriumT(T,0.0_dp,0.0_dp)+ &
                    grid(l)%tauT*wt*ey(0:4)*grid(l)%stride*deltaT/lengthUnit
            end do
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

    subroutine stream_and_bounce(n,pullFrom,receiver,f,g,fp,gp)
        integer, intent(in) :: n,pullFrom(0:8,n),receiver(n)
        real(dp), intent(in) :: fp(0:8,n),gp(0:4,n)
        real(dp), intent(inout) :: f(0:8,n),g(0:4,n)
        integer :: i,k,src
        real(dp) :: outgoing

        ! 半步长反弹：壁在流体格心到域外/固体格心这一离散链路的中点，反射分布返回同一流体格心。
        ! 例如 S=8、ny=640 的下凸起顶面在 y=64，流体格心 64.5 到壁面为半个最细格距。
        !$acc parallel loop async(1) present(pullFrom,receiver,f,g,fp,gp) private(k,src,outgoing)
        do i=1,n
            if (receiver(i)/=0) cycle
            !$acc loop seq
            do k=0,8
                src=pullFrom(k,i)
                if (src>0) f(k,i)=fp(k,src)
                if (src<0) f(k,i)=fp(opp(k),i)
            end do
            !$acc loop seq
            do k=0,4
                src=pullFrom(k,i)
                if (src>0) then
                    g(k,i)=gp(k,src)
                else if (src<0) then
                    outgoing=gp(opp(k),i)
                    select case(src)
                    case(hotWall)
                        g(k,i)=2.0_dp*wt(k)*Thot-outgoing   ! 恒温面半格反反弹（anti-bounce-back）
                    case(coldWall)
                        g(k,i)=2.0_dp*wt(k)*Tcold-outgoing
                    case(adiabaticWall)
                        g(k,i)=outgoing
                    end select
                end if
            end do
        end do
        !$acc end parallel loop
    end subroutine stream_and_bounce

    subroutine check_wall_bounce(n,links,f,g,fp,gp)
        integer, intent(in) :: n,links(0:8,n)
        real(dp), intent(in) :: f(0:8,n),g(0:4,n),fp(0:8,n),gp(0:4,n)
        integer :: i,k,kind
        real(dp) :: flowError,thermalError,observed,expected

        ! 终点逐链检查已完成迁移的入射分布和末次碰撞的反向出射分布，包括凸起角点的斜向流场链。
        !$acc update self(fp,gp)
        flowError=0.0_dp
        thermalError=0.0_dp
        do i=1,n
            do k=1,8
                kind=links(k,i)
                if (kind>=0) cycle
                flowError=max(flowError,abs(f(k,i)-fp(opp(k),i)))
                if (k>4) cycle
                if (kind==adiabaticWall) then
                    observed=g(k,i)-gp(opp(k),i)
                    expected=0.0_dp
                else
                    observed=g(k,i)+gp(opp(k),i)
                    expected=2.0_dp*wt(k)*merge(Thot,Tcold,kind==hotWall)
                end if
                thermalError=max(thermalError,abs(observed-expected))
            end do
        end do
        write(*,'(a,2(1x,es12.4))') 'Max wall-link residual (flow, thermal):',flowError,thermalError
        if (max(flowError,thermalError)>1.0e-12_dp) error stop 'Halfway boundary reconstruction failed.'
    end subroutine check_wall_bounce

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
        call stream_and_bounce(grid(l)%n,grid(l)%pullFrom,grid(l)%receiver, &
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

    subroutine section_flux(yFraction,nu,meanVff)
        real(dp), intent(in) :: yFraction
        real(dp), intent(out) :: nu,meanVff
        integer :: l,s,ix,j,k,id(4)
        real(dp) :: plane,alpha,xa,xb,width,totalWidth,theta(4),vTheta(2),vPair(2),grad(2)
        real(dp) :: rho,u,v,T,Fy

        ! 在同一物理高度上拼接各层独占的横向控制宽度。对流乘积和中心差分梯度均插至该平面。
        plane=yFraction*lengthUnit
        if (min(plane,ny-plane)<=roughHeight) error stop 'Heat-flux plane intersects the roughness.'
        nu=0.0_dp
        meanVff=0.0_dp
        totalWidth=0.0_dp
        do l=0,lastLevel
            s=grid(l)%stride
            j=s*floor((plane-0.5_dp)/s)
            alpha=(plane-j-0.5_dp)/s
            do ix=0,nx-1,s
                xa=ix+0.5_dp-0.5_dp*s
                xb=xa+s
                width=real(s,dp)
                if (l<lastLevel) width=region_width(l,xa,xb,plane)
                if (l>0) width=width-region_width(l-1,xa,xb,plane)
                if (width<=0.0_dp) cycle
                do k=1,4
                    id(k)=node_at(l,ix,j+(k-2)*s)
                    if (id(k)==0) error stop 'Flux stencil leaves its level. Move the interior sampling plane or refinement band.'
                    theta(k)=(sum(grid(l)%g(:,id(k)))-Tcold)/deltaT
                end do
                do k=1,2
                    call macro(s,gBeta,grid(l)%f(:,id(k+1)),grid(l)%g(:,id(k+1)),rho,u,v,T,Fy)
                    vPair(k)=v
                    vTheta(k)=v*theta(k+1)
                    grad(k)=(theta(k+2)-theta(k))/(2*s)
                end do
                nu=nu+width*lengthUnit*((1.0_dp-alpha)*(vTheta(1)/diffusivity-grad(1)) &
                    +alpha*(vTheta(2)/diffusivity-grad(2)))
                meanVff=meanVff+width*((1.0_dp-alpha)*vPair(1)+alpha*vPair(2))
                totalWidth=totalWidth+width
            end do
        end do
        if (abs(totalWidth-nx)>1.0e-10_dp) error stop 'Flux weights do not cover the complete horizontal section.'
        nu=nu/totalWidth
        meanVff=meanVff/(totalWidth*freeFallSpeed)
    end subroutine section_flux

    subroutine wall_flux(nuHot,nuCold)
        real(dp), intent(out) :: nuHot,nuCold
        integer :: n,k,kind,second
        real(dp) :: T1,T2,wallT,flux

        ! 每条轴向壁链贡献一个最细格面的长度。两个格心距壁面 1/2、3/2，按法向作二阶单边差分。
        nuHot=0.0_dp
        nuCold=0.0_dp
        do n=1,grid(lastLevel)%n
            do k=1,4
                kind=grid(lastLevel)%pullFrom(k,n)
                if (kind/=hotWall.and.kind/=coldWall) cycle
                second=grid(lastLevel)%pullFrom(opp(k),n)
                if (second<=0) error stop 'Second wall-normal temperature sample is unavailable.'
                wallT=merge(Thot,Tcold,kind==hotWall)
                T1=sum(grid(lastLevel)%g(:,n))
                T2=sum(grid(lastLevel)%g(:,second))
                flux=(8.0_dp*(wallT-T1)+(T2-T1))/3.0_dp
                if (kind==hotWall) nuHot=nuHot+flux
                if (kind==coldWall) nuCold=nuCold-flux
            end do
        end do
        nuHot=nuHot*lengthUnit/(nx*deltaT)
        nuCold=nuCold*lengthUnit/(nx*deltaT)
    end subroutine wall_flux

    subroutine sample(itc,history)
        integer, intent(in) :: itc,history
        integer :: l,n
        real(dp) :: rho,u,v,T,Fy,area,mass,velocity2,maxSpeed2,tempSum,Tmin,Tmax
        real(dp) :: nuMid,nuCheck,vMid,vCheck,nuHot,nuCold

        mass=0.0_dp
        velocity2=0.0_dp
        tempSum=0.0_dp
        maxSpeed2=0.0_dp
        Tmin=huge(1.0_dp)
        Tmax=-Tmin
        do l=0,lastLevel
            if (.not.all(ieee_is_finite(grid(l)%f)).or..not.all(ieee_is_finite(grid(l)%g))) error stop 'Nonfinite populations.'
            do n=1,grid(l)%n
                if (sum(grid(l)%f(:,n))<=0.0_dp) error stop 'Nonpositive density.'
                area=grid(l)%area(n)
                if (area==0.0_dp) cycle
                call macro(grid(l)%stride,gBeta,grid(l)%f(:,n),grid(l)%g(:,n),rho,u,v,T,Fy)
                mass=mass+area*rho
                velocity2=velocity2+area*(u*u+v*v)
                tempSum=tempSum+area*T
                maxSpeed2=max(maxSpeed2,u*u+v*v)
                Tmin=min(Tmin,T)
                Tmax=max(Tmax,T)
            end do
        end do
        call section_flux(0.5_dp,nuMid,vMid)
        call section_flux(0.4_dp,nuCheck,vCheck)
        call wall_flux(nuHot,nuCold)
        write(history,'(i0,13(",",es24.16e3))') itc,itc*fineDtFf,nuMid,nuCheck,nuHot,nuCold, &
            0.5_dp*velocity2/(fluidArea*freeFallSpeed**2),tempSum/fluidArea,mass/fluidArea-1.0_dp, &
            sqrt(3.0_dp*maxSpeed2),Tmin,Tmax,vMid,vCheck
        flush(history)
        write(*,'(a,i0,a,f10.5,a,f12.6)') 'fine step=',itc,' t/t_ff=',itc*fineDtFf,' Nu_mid=',nuMid
    end subroutine sample

    subroutine write_settings(suffix,firstStep)
        character(len=*), intent(in) :: suffix
        integer, intent(in) :: firstStep
        integer :: out,l,b,left
        open(newunit=out,file='xu2018_config'//suffix//'.txt',status='replace',action='write')
        write(out,'(a,i0)') 'finsPerPlate=',finsPerPlate
        write(out,'(a,i0)') 'ny=',ny
        write(out,'(a,i0)') 'nx=',nx
        write(out,'(a,i0)') 'nGridLevels=',nGridLevels
        write(out,'(a,i0)') 'fineLayerCells=',fineLayerCells
        write(out,'(a)') 'refinementGeometry=local_wall_and_rib_contour'
        write(out,'(a)') 'periodicX=F'
        write(out,'(a,l1)') 'enableBuoyancy=',enableBuoyancy
        write(out,'(a,l1)') 'hydrostaticStart=',hydrostaticStart
        write(out,'(a,es24.16e3)') 'Rayleigh_actual=',gBeta*deltaT*lengthUnit**3/(viscosity*diffusivity)
        write(out,'(a,es24.16e3)') 'Prandtl_actual=',viscosity/diffusivity
        write(out,'(a,es24.16e3)') 'Mach_ff=',Mach
        write(out,'(a,es24.16e3)') 'nu_fine=',viscosity
        write(out,'(a,es24.16e3)') 'kappa_fine=',diffusivity
        write(out,'(a,es24.16e3)') 'gBeta_fine=',gBeta
        write(out,'(a,es24.16e3)') 'dt_fine_over_tff=',fineDtFf
        write(out,'(a,es24.16e3)') 'initial_temperature_perturbation=',temperaturePerturbation
        write(out,'(a,2f8.3)') 'Thot_Tcold=',Thot,Tcold
        write(out,'(a,i0)') 'roughWidthCells=',roughWidth
        write(out,'(a,i0)') 'roughHeightCells=',roughHeight
        write(out,'(a,i0)') 'gapCells=',finGap
        write(out,'(a,i0)') 'sideGapCells=',sideGap
        write(out,'(a,i0)') 'fluidAreaFineCells=',fluidArea
        write(out,'(a,es24.16e3)') 'solid_area_fraction=',1.0_dp-real(fluidArea,dp)/(nx*ny)
        write(out,'(a,es24.16e3)') 'added_area_per_plate=',2.0_dp*finsPerPlate*roughHeight/nx
        write(out,'(a,es24.16e3)') 'exposed_obstacle_area_per_plate=',real(finsPerPlate*(2*roughHeight+roughWidth),dp)/nx
        write(out,'(a,3(1x,i0))') 'wall_links_hot_cold_insulated=', &
            count(grid(lastLevel)%pullFrom(1:4,:)==hotWall),count(grid(lastLevel)%pullFrom(1:4,:)==coldWall), &
            count(grid(lastLevel)%pullFrom(1:4,:)==adiabaticWall)
        write(out,'(a)') 'wall_scheme=halfway bounce-back (flow), halfway anti-bounce-back (fixed T), bounce-back (insulated)'
        write(out,'(a)') 'coordinates=wall at link midpoint; axial wall distance 0.5 fine dx; centres at i+0.5, j+0.5; H=D=ny'
        if (roughWidth>0) then
            do b=0,finsPerPlate-1
                left=sideGap+b*pitch
                write(out,'(a,i0,a,6(1x,f10.6))') 'block_pair_',b+1,'_xL_xR_yB0_yB1_yT0_yT1=', &
                    left/lengthUnit,(left+roughWidth)/lengthUnit,0.0_dp,roughHeight/lengthUnit, &
                    1.0_dp-roughHeight/lengthUnit,1.0_dp
            end do
        end if
        do l=0,lastLevel
            write(out,'(a,i0,a,2(1x,i0),3(1x,es24.16e3))') 'level_',l,'_stride_nodes_tauF_tauT_ownedArea=', &
                grid(l)%stride,grid(l)%n,grid(l)%tauF,grid(l)%tauT,sum(grid(l)%area)
            if (l<lastLevel) then
                write(out,'(a,i0,a,2(1x,i0))') 'interface_',l,'_C2F_F2C=', &
                    size(coupling(l)%fineTarget),size(coupling(l)%coarseTarget)
                write(out,'(a,i0,a,4(1x,i0))') 'level_',l,'_activeBox=',grid(l)%box
                write(out,'(a,i0,a,2(1x,i0))') 'level_',l,'_centralY=',grid(l)%coreY
                write(out,'(a,i0,a,i0)') 'level_',l,'_nCoarseGrooves=',grid(l)%nGrooves
                do b=1,grid(l)%nGrooves
                    write(out,'(a,i0,a,i0,a,2(1x,i0))') 'level_',l,'_coarseGroove_',b,'_xRange=',grid(l)%grooveX(:,b)
                end do
            end if
        end do
        write(out,'(a)') 'section_y_over_H=0.50 0.40'
        write(out,'(a,i0)') 'firstStep=',firstStep
        write(out,'(a,i0)') 'lastStep=',itc_max
        write(out,'(a,i0)') 'sampleEverySteps=',outputIntervalItc
        write(out,'(a,i0)') 'checkpointEverySteps=',checkpointIntervalItc
        write(out,'(2a)') 'restartFile=',trim(restartFile)
        close(out)
    end subroutine write_settings

    subroutine output_field(suffix)
        character(len=*), intent(in) :: suffix
        integer :: out,l,n
        real(dp) :: rho,u,v,T,Fy
        open(newunit=out,file='xu2018_field'//suffix//'.csv',status='replace',action='write')
        write(out,'(a)') 'level,x_over_H,y_over_H,dx_over_H,area_fine_cells,rho,u_ff,v_ff,T'
        do l=0,lastLevel
            do n=1,grid(l)%n
                call macro(grid(l)%stride,gBeta,grid(l)%f(:,n),grid(l)%g(:,n),rho,u,v,T,Fy)
                write(out,'(i0,8(",",es20.12e3))') l,(grid(l)%ix(n)+0.5_dp)/lengthUnit,(grid(l)%iy(n)+0.5_dp)/lengthUnit, &
                    grid(l)%stride/lengthUnit,grid(l)%area(n),rho,u/freeFallSpeed,v/freeFallSpeed,T
            end do
        end do
        close(out)
    end subroutine output_field

    subroutine checkpoint(itc,reading)
        integer, intent(inout) :: itc
        logical, intent(in) :: reading
        character(len=16), parameter :: version='XU2018-LOCAL-01',tail='XU2018-LOCAL-END'
        character(len=16) :: tag
        character(len=512) :: filename
        integer :: meta(6),storedMeta(6),n,l,unit,io
        real(dp) :: physics(5),storedPhysics(5)

        meta=[ny,finsPerPlate,nGridLevels,fineLayerCells,merge(1,0,enableBuoyancy),nPacket]
        physics=[Rayleigh,Prandtl,Mach,Thot,Tcold]
        if (reading) then
            open(newunit=unit,file=restartFile,status='old',action='read',access='stream',form='unformatted')
            read(unit) tag,storedMeta,storedPhysics,itc
            if (tag/=version.or.any(meta/=storedMeta).or.any(physics/=storedPhysics)) &
                error stop 'Checkpoint geometry, scheme or units differ.'
            if (itc<0.or.itc>itc_max.or.modulo(itc,coarseStride)/=0) error stop 'Invalid restart time for this run.'
        else
            write(filename,'("xu2018_step",i0,".bin")') itc
            open(newunit=unit,file=trim(filename),status='replace',action='write',access='stream',form='unformatted')
            write(unit) version,meta,physics,itc
        end if
        do l=0,lastLevel
            if (reading) then
                read(unit) n
                if (n/=grid(l)%n) error stop 'Checkpoint node count differs.'
                read(unit) grid(l)%f,grid(l)%g
            else
                write(unit) grid(l)%n,grid(l)%f,grid(l)%g
            end if
        end do
        if (reading) then
            read(unit,iostat=io) tag
            if (io/=0.or.tag/=tail) error stop 'Incomplete checkpoint.'
        else
            write(unit) tail
        end if
        close(unit)
    end subroutine checkpoint
end module solver

program main
    use solver
    implicit none
    integer :: itc,firstStep,history,checkpointStep
    logical :: record,dump
    character(len=40) :: suffix

    call configure()
    call initial()
    firstStep=0
    suffix=''
    if (len_trim(restartFile)>0) then
        call checkpoint(firstStep,.true.)
        write(suffix,'("_from",i0)') firstStep
    end if
    call write_settings(trim(suffix),firstStep)
    open(newunit=history,file='xu2018_timeseries'//trim(suffix)//'.csv',status='replace',action='write')
    write(history,'(a)') 'fine_step,t_ff,Nu_mid,Nu_check,Nu_hot,Nu_cold,KE_ff,mean_T,mean_rho_minus_one,maxMach,Tmin,Tmax,'// &
        'mean_v_mid_ff,mean_v_check_ff'
    call sample(firstStep,history)
    call device_data(1)
    do itc=firstStep+coarseStride,itc_max,coarseStride
        call advance_multilevel(0)
        record=mod(itc,outputIntervalItc)==0.or.itc==itc_max
        dump=.false.
        if (checkpointIntervalItc>0) dump=mod(itc,checkpointIntervalItc)==0.or.itc==itc_max
        record=record.or.dump                       ! 每个续算边界均留一个同一时刻的热流样本
        if (record) call device_data(0)
        if (record) call sample(itc,history)
        if (dump) then
            checkpointStep=itc
            call checkpoint(checkpointStep,.false.)
        end if
    end do
    close(history)
    if (firstStep<itc_max) call check_wall_bounce(grid(lastLevel)%n,grid(lastLevel)%pullFrom,grid(lastLevel)%f, &
        grid(lastLevel)%g,grid(lastLevel)%fPost,grid(lastLevel)%gPost)
    if (writeField) call output_field(trim(suffix))
    call device_data(-1)
    write(*,'(a,i0)') 'Completed synchronized fine step ',itc_max
end program main
