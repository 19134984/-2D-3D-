# 二维均匀网格 Feng 熵稳定温度 LBM，单 GPU OpenACC

主文件为 `2DRBOpenaccEntropicADE.F90`。温度算法对应 Feng、Leng、Jiang、Chu（2026）*Entropic lattice Boltzmann method for general anisotropic advection–diffusion*，arXiv:2605.01774v1，重点为式(7)–(41)。原文在 `../pdf/算法/2605.01774v1.pdf`。

按用户确认，流场采用已经复现的 **Luo/Wang D2Q9 MRT**；温度采用 **Feng D2Q9 标量熵碰撞**。当前只做各向同性热扩散 `D=kappa I`，二维均匀格心网格、单 GPU OpenACC。两套分布分别为流场 `f` 和温度 `g`，`T=sum(g)`；不能与 `EntropicLBM/` 的 Frapolli 总能量分布混同。

数值和二维诊断核对 `均匀网格/2DRBOpenmp.F90`，流场碰撞从同维 `均匀网格/2DRBOpenacc.F90` 保留。设备常驻、输出和严格续算外壳复用其同框架后续实现 `FPC/2DRBOpenaccFPC.F90`，这里重新编写全部温度碰撞；没有修改原有求解器。差异和原文缺项见 [公式说明](#公式说明)。

## 算例与参数

在文件顶部两组宏中各开启一项：

- 侧壁差温稳态：`steadyFlow` + `SideHeatedCell`，这是默认配置；左热右冷、上下绝热、四壁无滑移。
- RB 非稳态：`unsteadyFlow` + `RayleighBenardCell`；下热上冷、左右绝热、四壁无滑移，初始线性温度加确定性扰动。

壁面宏按算例自动匹配。生产版本暂不提供周期侧壁或多块网格；原文二维 RB 是水平周期、长高比2，与这里的封闭方腔不能直接混作同一基准。

主要参数直接修改 `commondata`，沿用原有中文注释和命名：

| 参数 | 默认值与含义 |
| --- | --- |
| `nx,ny` | `256,256`，全部 `1:nx,1:ny` 为流体格心，壁面在半格距离处 |
| `Rayleigh,Prandtl` | `1e6,0.71` |
| `Mach` | `sqrt(3)*0.01`，自由落体格子速度 `Uff=0.01` |
| `Thot,Tcold` | `2,1`；本模型需要严格正的温度载体及温度分布 |
| `Snu,Sq` | 沿用 Luo 流场率，二阶能量／四阶矩取 `Snu`，奇矩取 `Sq` |
| `fengFluxRate` | `1/(0.5+3*kappa)`，控制目标热扩散率 |
| `fengPositivityFloor` | `1e-14`，相对于本格最小正分布的正支阈值 |
| `fengGhostTolerance` | `64*epsilon(real8)`，只保护归一化 ghost 的机器零范数 |
| `steadyCheckIntervalItc` | `2000`，稳态误差和场检查间隔 |
| `rbInitialPerturbation` | `1e-3`，相对于壁面温差 |
| `epsU,epsT` | `1e-7,1e-7`；相对速度 L2 变化、温差归一化平均温度 L1 变化 |
| `unsteadyRunDuration` | 非稳态总目标 `1000 t_ff`；默认后半段为平均窗口 |

侧热特征长度为 `nx`，RB 为 `ny`；黏度、热扩散率、浮力和自由落体时间按 Ra/Pr/Ma/真实温差联动。默认网格和时长只是可编辑设置，不代表已经完成该工况的长时间验证。

## 碰撞与耦合

主循环保留项目的 `initial`、`collision`、`collisionT`、`streaming`、`bounceback`、`streamingT`、`bouncebackT`、`macroT`、`macro` 组织。两个碰撞都读取同一时刻的宏观场；迁移和边界之后先恢复新温度，再恢复含新浮力半步修正的物理速度。

流场是原 Luo MRT 碰撞及矩空间 Guo 型力；没有额外流场熵稳定器、FPC、正则化或 LES。初始化给 `f` 半步力补偿，使初始物理速度为零；迁移后的速度使用新温度计算半步浮力。这两项时间一致性处理与核心旧推进次序存在差别，不能把本实现与旧程序的差异全部归于温度碰撞。浮力保留项目的 `rho*gBeta*(T-Tref)`，与原文使用导热参考剖面的写法差异在公式说明中公开记录。

温度核 `feng_thermal_collision` 保留式(38)的 ADE 修正项，不把它替换为 Frapolli 的 Newton 熵求解，也不把 lambda 裁剪到固定区间。正支回退对完整碰撞增量施加同一 alpha。它可改变局部有效扩散，因此增加回退次数、最小 alpha 和 lambda 范围的诊断，不能把“回退后不发散”等同于目标热扩散率始终不变。

半程恒温使用 ABB，绝热使用保留切向来源的镜面反射。碰撞保正不能保证 ABB 之后仍为正；检查到非正温度分布时会明确报错，不进行温度／分布裁剪来掩盖失稳。正温标也不能保证所有参数稳定。

## 输出、Nu/Re 与续算

输出前缀均带 `EntropicADE`，与原有算法分开。保留稳态误差曲线、体积／冷热壁／中线 Nu、壁面 Nu 极值、中心线速度极值、流函数／涡量、Tecplot、`u/v/T/rho` 二进制快照、Nu/Re 历史和非稳态窗口统计。

- `NuVolAvg=1+L*<u_heat*(T-Tref)>/(kappa*DeltaT)`；侧热取 `u_heat=u`，RB 取 `v`。
- `ReVolAvg=L*sqrt(<u^2+v^2>)/nu`；时间窗口的 RMS Re 为瞬时空间 RMS Re 先平方、时间积分后开方。
- `velocityScaleCompare` 只改变速度类显示单位，Nu 始终按实际 `kappa` 和壁温差归一化。
- `EntropyHistory2DOpenaccEntropicADE.txt` 随每个 Nu/Re 样本输出累计回退次数／比例、全程最小 alpha、当前 lambda 极值、最小温度／温度分布及质量。它用于检查稳定化的活跃程度，不是额外的物理耗散模型。

续算设置 `loadInitField=1`，保留同目录的 latest `.meta`、对应 `.bin`、Nu/Re 及熵诊断历史。历史缺失、错位或超过检查点会拒绝续算，需先恢复对应检查点的文件组合。二进制保存 `f/g`、熵诊断状态；稳态还保存上次检查的 `up/vp/Tp` 和 `errorU/errorT`。算法标识为 `FENG_ADE_LUO2D_V1`，metadata版本1001；不同模型、网格、参数或采样时间轴不能混用。允许增加总目标时长、调整收敛阈值；非采样点续算保持原采样相位。快照仅供后处理，不能用于严格续算。

## 本地核验

历史验证脚本 使用实际生产源中的碰撞例程及完整推进流程，检查公式、守恒、两方向导热、宏组合、输出及严格续算。历史验证脚本 在独立周期驱动中使用生产碰撞核测输运系数；周期条件只用于核验，不改变封闭生产算例。历史验证脚本 使用实际完整求解器检查低 Ra 侧热稳态。

临时构建和小网格参数只作用于隔离副本；摘要保存在验证 JSON 中并带生产源 SHA-256。NVIDIA 编译示例：

```text
nvfortran -O3 -acc -Minfo=accel -Mpreprocess -Mextend 2DRBOpenaccEntropicADE.F90 -o entropic_ade
```

2026-10-29 本机核验通过：四种宏组合、局部公式和矩、正支回退、两方向导热、小网格完整推进和严格续算；周期输运的黏度／热扩散率相对误差均小于 0.04%。32×32、Ra=1000、Pr=0.71、Ma=0.05 侧热在第16000步满足两项稳态阈值，体积 Nu=1.11813，对照 Wang/Luo（2013）表2／9的1.1178，偏差约0.03%；冷热壁 Nu 分别为1.11829和1.11829。各项设置和原始指标见三个验证 JSON。

上述检查使用 GNU Fortran OpenACC host 后端。它们不等于 NVHPC/NVIDIA GPU 执行验证，也不等于高 Ra DNS、长期 RB 统计收敛或网格无关性验证；目前没有实测证明其高 Ra 稳定性优于已有代码。本轮不登录服务器，不提交 Git 或推送远端。

## 公式说明

来源为 arXiv:2605.01774v1，39页。核对正文式(7)–(41)、附录B；关键公式页为PDF第7、8、36页。本文区分论文定义、数值等价求值和项目适配。

## 1. 温度碰撞

当前采用标准D2Q9方向：0静止，1东、2北、3西、4南、5东北、6西北、7西南、8东南；权重4/9、1/9、1/36，`cs2=1/3`。只实现常系数各向同性扩散 `D=kappa I`。

式(7)：

```text
geq_i = T W_i [1+(c_i.u)/cs2+(c_i.u)^2/(2 cs2^2)-u.u/(2 cs2)]
T = sum_i g_i
j = sum_i c_i (g_i-geq_i)
P_i(a) = W_i (c_i.a)/cs2
ds_i = P_i(j)
dh_i = g_i-geq_i-ds_i
S = s I, s = (1/2+kappa/cs2)^(-1)
ds_post_i = P_i((I-S)j)
```

这对应式(9)–(19)、(34)。`dh`为零质量、零一阶矩部分，通量由`ds`承载。

式(38)–(39)：

```text
C = sum_i dh_i log(geq_i/W_i)
lambda = 1 + [sum_i dh_i ds_post_i/geq_i + C] / [sum_i dh_i^2/geq_i]
Omega_i = -P_i(S j)-lambda dh_i
```

原文所有数值计算使用该对数展开表达式，并没有指定`lambda in [0,2]`的裁剪，也没有使用逐格Newton极小值求解。本代码按此实现；与已存在的Frapolli程序不是同一个碰撞核。

### 稳定的数值求值

核内先以`phi=sum(g)`归一化population，等价地计算无量纲`p=g/phi`及对应的平衡态／非平衡分解，最后将碰后结果乘回`phi`。式(38)的比值对正比例缩放不变。

由于`sum(dh)=0`和`sum(c_i dh_i)=0`，可从式(39)的对数中减去常数和关于`c_i`的一阶项。代码用

```text
log(geq_i/(phi W_i)) - (c_i.u)/cs2 + u.u/(2 cs2)
```

求同一个`C/phi`。当速度小，用`log(1+x)-x`的收敛级数消除一阶项抵消误差；这保留了ADE修正，未把C置零。该代数等价依赖ghost零矩，独立测试需检查实际离散矩和公式值。

原文只规定`dh identically 0 -> lambda=1`。实现以归一化ghost的最大绝对值不超过`64*epsilon(real8)`视为机器零；该保护避免平衡态舍入余量被除以其平方后放大，不作为可调物理过滤强度。

## 2. 正支回退

式(40)的正阈值原文未给具体数值。本实现选择局部正阈值

```text
epsilon_local = max(tiny(real8), fengPositivityFloor*min_i p_i), p=g/sum(g)
alpha = min(1, min_{Omega_i<0} (p_i-epsilon_local)/(-Omega_i))
```

若发生回退，alpha再乘`1-16*epsilon(real8)`，避免落在正支端点时舍入成零。最终严格按式(41)将**整个**碰撞增量乘同一alpha：`gpost=phi*(p+alpha*Omega)`，不只缩放ghost；不再裁剪各方向分布或重设温度。

若输入温度／population／平衡态不是有限正值，或无法得到有限正碰后状态，记录持久失败标志并在检查／采样边界报错停止。设备核复制输入仅用于让错误能被安全诊断，不是恢复正常计算或修复失稳。

alpha小于1时，物理通量率也变为`alpha*S`。冻结该局部系数时，对应扩散率一般不再等于目标kappa。因此累计回退次数、最小alpha和lambda极值属于必要诊断；本实现不声称无条件稳定、全局H定理或回退后输运系数严格不变。

## 3. 流场与力

原文RB只给宏观Boussinesq方程，没有完整定义流场LB碰撞和力源。按用户选择，流场使用现有Luo/Wang D2Q9 MRT；`s_e=s_epsilon=s_nu`、奇矩`s_q=8(2*tauf-1)/(8*tauf-1)`，其余为核心基线的矩变换和Guo型力。

项目使用`Fy=rho*gBeta*(T-Tref)`，原文式(102b)使用相对于导热剖面的温度。不可压宏观层面两者差一个可归入压力的竖向势梯度，但离散初值和短时瞬态不同；这里保留项目已有约定，没有声称逐项重现原文RB。

两个碰撞读取同一时刻的T及物理半步速度。流场、温度迁移和壁面之后，先恢复T，再根据新rho／新T恢复下一步的物理速度；初始化f含半步力补偿。核心旧程序的macro使用collision保留的旧时刻Fy；此处的推进与初始化修正也属于相对旧程序的变化，不能声称只有温度碰撞的逐步差异。温度没有额外加入FPC、useG、热源或独立滤波。

## 4. 正温标、壁面与几何

对数熵要求正population；默认`Thot=2,Tcold=1`，Nu和浮力使用真实壁温差及`T-Tref`。当冷壁为0，半程边界附近的线性导热离散分布本身可能出现负值，不能简单照搬其他模型的零／负温标。

由于目标温度式是`dt(T)+div(Tu)=div(kappa grad T)`，有限网格速度散度非零时，恒定背景温度平移的数值等价性并非自动成立。不要把正温标选择等同于离散温标严格不变的证明。

原文没有population级边界公式。这里沿用项目半程无滑移、恒温ABB与绝热镜面；恒温角点优先。ABB可能破坏正性，需由场检查明确检测，不能靠碰撞回退声称整步保正。

默认侧热是封闭方腔；RB也是封闭方腔，上下恒温、左右绝热。原文RB则为长高比2、水平周期，Pr=1、Ra=1e9。本程序可独立验证各向同性温度碰撞，但默认生产算例不是该原文图表的同一几何。

## 5. 诊断、续算与精度边界

Nu/Re、壁面极值及后处理保持二维核心的定义；温度稳态变化按实际壁温差归一化，防止正背景温标降低名义误差。质量、回退计数和当前场正性另行检查。

严格续算除了f/g，还保存逐格回退计数、alpha最小值及当前熵状态；稳态保存上一次检查的宏观参考场和误差，不能在续算点重新置零。采样时间仍按绝对累计步数，后处理读取整个Nu/Re历史。熵历史逐行与Nu历史的样本步数对齐，并校验时间、诊断值和总行数，拒绝缺失或超前的诊断记录。

本地公式、输运和小网格检查只能支持相应离散实现正确性。高Ra稳定窗口、统计收敛、热预算一致性、实际NVIDIA GPU执行及网格无关性需分别验证；没有加入LES，不等于已经完成DNS精度验证。

## 历史验证与来源

- 低 Ra 侧热基准（通过）。被测源码 SHA-256 `b1526c1fd85bfeeac6a52bf742299510809a9d83cf45b753e9fb292b8730841e`。
- 周期输运系数（通过）。被测源码 SHA-256 `b1526c1fd85bfeeac6a52bf742299510809a9d83cf45b753e9fb292b8730841e`。
- 综合检查（通过）。被测源码 SHA-256 `b1526c1fd85bfeeac6a52bf742299510809a9d83cf45b753e9fb292b8730841e`。
- 论文来源 Entropic lattice Boltzmann method for general anisotropic advection-diffusion，2605.01774v1，2DRB/pdf/算法/2605.01774v1.pdf。
- 创建时的 Git 提交 `42d6645409e90d13bf630bd5628e94562870bbc3`。
