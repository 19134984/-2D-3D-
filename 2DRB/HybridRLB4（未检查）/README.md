# 二维均匀网格混合 RLB-4，单 GPU OpenACC

本目录按 Nee（2025）[Evaluation of hybrid lattice Boltzmann models for laminar and turbulent natural convection](https://doi.org/10.1016/j.icheatmasstransfer.2025.108635) 实现高阶正则化 D2Q9 流场与宏观温度方程的混合方法。当前交付二维均匀网格代码和本地开发核验，服务器和实际 NVIDIA GPU 测试留待后续。

## 文件与算例

- `2DRBOpenaccHybridRLB4.F90`：完整单文件求解器。
- [公式说明](#公式说明)：公式、原文缺项和本实现补全的说明。

主框架、参数和后处理组织按仓库二维核心文件核对；实际 GPU 数据管理与循环参照 `均匀网格/2DRBOpenacc.F90`。同时复用 FPC 衍生文件已经整理的输出和严格续算框架，重新实现本方法的碰撞、速度定义及整个温度推进部分。原始均匀网格、FPC、CLBM 和 USTLBM 文件保持不变。

默认启用 `steadyFlow + SideHeatedCell`：左热右冷、上下绝热、四壁无滑移。切换 RB 时启用 `unsteadyFlow + RayleighBenardCell`，其边界自动切为下热上冷、左右绝热、四壁无滑移。两组宏分别只能选一个。RB 从线性导热态加确定性小扰动启动。

## 参数与时间推进

主要参数直接在 `commondata` 修改，并保留中文注释：

| 参数 | 默认值和含义 |
| --- | --- |
| `nx,ny` | `256,256`，格心均匀网格，格距与流场时间步均为 1 |
| `Rayleigh,Prandtl` | `1e6,0.71` |
| `Mach` | `sqrt(3)*0.01`，对应自由落体格子速度 `Uff=0.01` |
| `Thot,Tcold` | `1,0`；浮力按 `T-Tref`，Nu 按真实温差归一化 |
| `thermalSubsteps` | `1`；每个流场步内进行多少个完整温度 RK4 子步 |
| `steadyCheckIntervalItc` | `2000`，以绝对累计步数检查稳态误差 |
| `epsU,epsT` | `1e-7,1e-7`，分别为相对速度 L2 变化和温差归一化的平均温度 L1 变化 |
| `itc_max` | 稳态总目标上限 `20000000`，达到上限不等于收敛 |
| `unsteadyRunDuration` | 非稳态总目标 `1000 t_ff`，续算只补足到总目标 |
| `outputSnapshotInterval` | 稳态 `10 t_ff`；非稳态 `0.5 t_ff` |
| `unsteadyAverageStartTf/EndTf` | 非稳态后处理窗口，默认后半段 |

侧热特征长度沿用项目定义 `L=nx`，RB 为 `L=ny`。若以后改成长方形并与论文高腔比较，需要先核对论文的 Ra 特征长度、纵横比和时间尺度；默认方腔不是论文所有高 Ra 算例的同一几何。

主循环为：流场碰撞、迁移、无滑移反弹、恢复 raw 动量速度，然后冻结这一步速度完成温度 RK4。温度整步状态是 `T`，没有第二套 `g` 分布。检查点保存 `f/T`，临时 RK 数组不保存。

本程序的“4”指四阶 Hermite 重构及温度经典 RK4；温度内区空间离散补齐为中心二阶。原文没有给齐 RLB-4 的空间模板、阶段耦合和壁面细节，不能称整个流热耦合已达到四阶时间或空间精度。补全选择见 [公式说明](#公式说明)。

`thermalSubsteps` 仅细分温度步，不改变流场时间步、输出时间或物理参数。启动时按二次 ghost 闭合的保守扩散谱界检查 `10*kappa/thermalSubsteps<=2.7`；这只是纯扩散限制，不保证包含对流项的全方法稳定。当前没有额外滤波、温度裁剪、上风耗散或亚格子模型。

## Nu/Re、后处理与续算

保留原项目的稳态误差曲线、全场/冷热壁/中线 Nu、壁面与中心线极值、流函数和涡量、Tecplot、二进制宏观快照、Nu/Re 历史及窗口统计。输出前缀含 `2DOpenaccHybridRLB4`。

`NuVolAvg=1+L*<u_heat*(T-Tref)>/(kappa*DeltaT)`，侧热 `u_heat=u`，RB 为 `v`；`ReVolAvg=L*sqrt(<u²+v²>)/nu`。这里的速度按论文式(8)取 raw 动量，未额外加半步力。`velocityScaleCompare` 只影响速度显示，Nu 的物理热扩散标度固定为 `L/kappa`。

结束时另写 `ThermalBudget_2DOpenaccHybridRLB4.txt`，报告当前瞬时温度方程的总 RHS、向外壁热流、两者之和及离散速度散度。原文的对流形式在离散速度不严格无散时不保证全离散总热量守恒；该残差用于量化这一问题，不自动判定失稳或统计收敛。

续算时设置 `loadInitField=1`，保留本模型配套的 `.bin`、latest `.meta` 和 Nu/Re 历史。标识为 `HYBRID_RLB4_D2Q9_T_V1`，元数据版本 `801`，含14个物理/时间轴参数。稳态检查点还保存 `up/vp/Tp` 和已有误差，读取后恢复原检查相位；写出前同步设备上的参考场。目标总时长和收敛阈值可调整，模型、网格、物理参数和采样间隔必须匹配。非采样点续算不改变采样相位；旧历史保留并追加，不接受缺失或超前的历史。

已达到目标或已满足稳态阈值的检查点再次启动时不重复写同一时刻历史。检查点采用 Fortran sequential unformatted，不保证跨编译器格式兼容。

## 编译与验证边界

单 GPU NVHPC 编译示例，本机尚未执行：

```text
nvfortran -O3 -acc -Minfo=accel -Mpreprocess -Mextend 2DRBOpenaccHybridRLB4.F90 -o hybrid_rlb4
```

以报告中的 `passed` 和源码 SHA-256 为实际核验记录。局部核、纯导热、有限步输出及严格续算通过，不代表论文高 Ra 基准通过；温度单独 RK4 时间检验不代表全耦合时间阶。NVHPC 编译、NVIDIA GPU 执行、论文对流基准、高 Ra 长时稳定性、RB 统计收敛和网格无关性仍待验证。本次没有访问或提交服务器任务。

本次独立周期剪切波测试专门设 `64×6`、`nu=0.05`、速度幅值 `1e-5`，推进2000步，拟合得到 `nu=0.05001968248`，相对误差约 `0.0394%`。周期填充只存在于测试驱动，生产算例仍为封闭腔体。

## 公式说明

来源为 Alexander Nee（2025），*Evaluation of hybrid lattice Boltzmann models for laminar and turbulent natural convection*，DOI：10.1016/j.icheatmasstransfer.2025.108635。已核对本地 PDF 第3–5页公式及第2.4节算法流程。本实现只采用其中 RLB-4，不同时加入 BGK-1、TRT-2。

## 流场：式(6)–(8)、(13)–(16)

格距与流场时间步为1，`cs2=1/3`：

```text
rho = sum(f)
rho*u = sum(ex*f), rho*v = sum(ey*f)
F = (0,rho*gBeta*(T-Tref))
source_i = w_i*(e_i dot F)/cs2
f_post = feq4 + (1-omega)*fneq_regularized + source
omega = 1/(0.5+nu/cs2)
```

初始化为原始平衡态，宏观恢复、诊断和重启都使用同一 raw 动量定义。没有 FPC 的变换分布、Guo 半步力或额外力源修正；因此不能把此处强迫与原框架的半步物理速度混用，也不应先验声称整体二阶强迫精度。

式(14)以两个一维二阶 Hermite 因子相乘实现，并保留全部乘积：

```text
Hxx = ex²-cs2, Hyy = ey²-cs2
feq4 = rho*w*(1+ux*ex/cs2+ux²*Hxx/(2*cs2²))
            *(1+uy*ey/cs2+uy²*Hyy/(2*cs2²))
```

式(16)从当前分布提取 `xi_ab=sum(e_a*e_b*(f-feq4))`。式(15)首项写 `tau_ab`，其余写 `xi_ab`，但没有另一套独立 `tau_ab` 定义；本实现将其按同一非平衡二阶张量处理，不自行乘黏性或 `(1-omega/2)` 比例。

高阶非平衡量仅保留由低阶张量重构的部分：

```text
a21 = uy*xiXX + 2*ux*xiXY
a12 = ux*xiYY + 2*uy*xiXY
a22 = uy²*xiXX + 4*ux*uy*xiXY + ux²*xiYY

fneqR = w*((xiXX*Hxx+2*xiXY*ex*ey+xiYY*Hyy)/(2*cs2²)
         +(a21*Hxx*ey+a12*ex*Hyy)/(2*cs2³)
         +a22*Hxx*Hyy/(4*cs2⁴))
```

程序不提取原始分布的三阶和四阶非平衡矩作为独立演化量。该正则化会去除不能由上述低阶张量重构的高阶扰动。

## 温度：式(2)及第2.4节

用格子单位写原文的对流–扩散方程：

```text
L(T) = -u*Dx(T)-v*Dy(T)+kappa*(Dxx(T)+Dyy(T))
```

原文给了 BGK-1 的详细离散式，但没有给齐 RLB-4 的空间差分、RK阶段耦合或壁面公式。这里明确补齐如下：

1. 内区一阶导数采用中心二阶 `(T_plus-T_minus)/2`，二阶导数采用标准三点差分。
2. 先完成流场，冻结新恢复的速度；温度每个子步采用经典 `k1,k2,k3,k4`，权重 `1,2,2,1`，每个阶段重新补边界。
3. 不用保守通量形式替代原文的 `u·grad(T)`。这使离散速度不严格无散时仍可保持常温场；全离散总热量守恒则需要额外检查。
4. `thermalSubsteps` 将一个流场步等分为若干温度子步。默认1，不修改流场推进或时间尺度。

经典 RK4 对固定速度的半离散温度 ODE 是四阶时间方法。整个耦合还包含显式流场力与顺序分步，不能把“RK4”外推为整体四阶精度。生产实现的温度内区为空间二阶。

## 半格壁面与热流一致性

延续本项目格心几何：最外层流体格心距物理壁面半个格距，不把首末流体层覆盖成壁面值。恒温 ghost 采用二次延拓：

```text
Tghost = (8*Twall-6*T1+T2)/3
```

其数值壁面梯度 `(T1-Tghost)/h` 等于项目三点半格距公式 `(-8*Twall+9*T1-T2)/(3*h)`，因此温度扩散算子与壁面 Nu 使用同一壁面数值热流。绝热 ghost 取相邻流体值，法向热流为零。角点 halo 不参与五点算子中的跨对角计算。

二次恒温闭合改变了扩散矩阵边界谱，不能沿用纯内区的 `8*kappa` 上界。启动检查取保守的 `10*kappa/thermalSubsteps<=2.7`，为经典 RK4 负实轴稳定区留裕量；它不代替含对流及耦合的稳定性验证。

## 热预算与已有后处理

结束时在当前场上重算 `L(T)`，写出：

```text
dMdt_FD = sum(L(T))        # 格子单元面积为1
Qout = sum(diffusive heat directed out of all walls)
Rheat = dMdt_FD+Qout
```

扩散部分可望远镜闭合；残差反映 `-sum(u*Dx(T)+v*Dy(T))`，可能来自非零离散速度散度及对流离散。输出散度 RMS、最大值及以 `Uff/L` 归一化的 RMS，供后续与低 Mach、网格收敛联合判断。该残差不是稳态判据，也不证明统计收敛。

Nu 对流和导热项按同一真实温差归一化；修改速度显示标度不改变 Nu。稳态温度误差按 `mean(abs(T-Tprev))/DeltaT`，避免温标平移改变停止标准。

## 与论文结果的比较边界

原文的 `Ra=10^12` 稳定性专项采用纵横比4的二维侧热高腔、`3201×801` 网格、`omega=1.9795`，稳定性对照时段为 `10^5` 次迭代。作者将其定位为 pDNS，不能解释为任意粗网格上充分分辨 DNS 或长期统计收敛的保证。本程序默认方腔，RB 为按用户要求增加的封闭腔体扩展。

当前交付属于公式与项目边界组织的可核验实现。只有完成一致几何、特征尺度、低 Mach/时间步及网格检查后，才能评价其是否重现论文的 Nu、速度和统计量。

## 历史验证与来源

- 周期输运系数（通过）。被测源码 SHA-256 `33eeef4d6f2d785ff8a1c721ac6babf3bbd13de081d65e8a59656b61743e8f31`。
- 综合检查（通过）。被测源码 SHA-256 `33eeef4d6f2d785ff8a1c721ac6babf3bbd13de081d65e8a59656b61743e8f31`。
- 论文来源 10.1016/j.icheatmasstransfer.2025.108635。
