# Xs：LBM-CDE 与高 Ra 稳定性研究

## 求解器源码

- [D2Q9TRT_D2Q5LuoTRT](D2Q9TRT_D2Q5LuoTRT/README.md)：第一套温度模型。
- [D2Q9TRT_D2Q9BGK](D2Q9TRT_D2Q9BGK/README.md)：第二套温度模型。
- [D2Q9TRT_D2Q9TRT](D2Q9TRT_D2Q9TRT/README.md)：第三套温度模型。

## LBM-CDE 与高 Ra 算法

- [高 Ra 热对流 LBM 稳定化推导](LBM-CDE与高Ra算法/high_ra_lbm_derivation_completion.md)
- [高 Ra 推导来源与任务对应表](LBM-CDE与高Ra算法/high_ra_derivation_source_matrix.md)
- [LBM-CDE 与二维高 Ra DNS 文献证据](LBM-CDE与高Ra算法/lbmcde_p100_2d_literature_evidence.md)
- [LBM-CDE/TRT 参数推导与 P100 验证总报告](LBM-CDE与高Ra算法/lbmcde_p100_2d_tau_lattice_report.md)
- [D2Q9–TRT 温度模型参数化修改说明](LBM-CDE与高Ra算法/D2Q9_paraA_chikappa_nonnegative_patch.md)

## 计算结果

- [FLOW-TEST 数值验证交接](计算结果/FLOW-TEST数值验证交接_2026-08-24.md)
- [Ra=10¹⁰ 第一、二套算法与数值结果交接](计算结果/Ra1e10_第一二套算法与数值结果交接_2026-09-14.md)
- [Ra=10¹⁰ 第三套算法与数值结果交接](计算结果/第三套代码_Ra1e10算法与数值结果交接_2026-09-14.md)
- [低黏性 Poiseuille 流网格与参数验证](计算结果/lbmcde_poiseuille_low_viscosity_grid_report.md)：历史独立基准测试。报告中记录的旧测试程序当前在工作区未找到，本次保留报告及其计算结论。

上述报告属于历史验证记录，工况、源码哈希和可信边界以报告为准。提交与续算操作见 [运行脚本](../运行脚本/README.md)，通用统计方法见 [后处理](../后处理/README.md)。
