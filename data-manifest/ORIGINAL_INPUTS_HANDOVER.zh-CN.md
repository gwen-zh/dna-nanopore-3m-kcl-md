# 第二代定稿仿真：原始核心文件交接

本包从原集群 `/net/galaxy/home/koes/zhangwen/ahl+3M-20-dA5/` 取回，按四条正式穿孔运行的最终 `run_plan.json` 和 `workflow_validation.json` 定位底座与起点。不是本地 2025 年旧版 `ahl+3M-20-dA5.zip`，也不是仓库中的去水可视化体系。

## 下载入口

- [GitHub Release：原始核心文件](https://github.com/gwen-zh/dna-nanopore-3m-kcl-md/releases/tag/original-inputs-20261224)
- [直接下载核心包 nanopore-final-core-inputs.tar.gz](https://github.com/gwen-zh/dna-nanopore-3m-kcl-md/releases/download/original-inputs-20261224/nanopore-final-core-inputs.tar.gz)

大文件作为 Release 附件发布；普通 Git 源码目录仍可用于查看已有分析与脚本。

## 包含内容

1. 四套**完整含蛋白、DNA、POPC 膜、水与 KCl 离子**的 `system.psf`、`system.pdb`、`restraints_prod.pdb`、`system_settings.namd`，以及相应水/离子参数。
2. 每条正式路径的**起点和终点** `.coor/.vel/.xsc` 三件套，配套 Colvars 状态文件。
3. 正式运行的 `run_plan.json`、`workflow_validation.json`、各阶段 `.colvars`、状态、日志、顺序检查和代码快照。
4. `four-pore-translocation/`、`pore-resume-20260912/` 等相关共享脚本，保留原有相对目录结构。
5. 原集群 `/opt/charmm/toppar/` 参数库。**7AHL 的体系配置启用了 `legacy_protein_parameters`，因此同时保留 `par_all22_prot.prm` 和 CHARMM36 参数，不能只带 CHARMM36。**
6. 大盒自由溶液 dT40 的完整体系、限制坐标、源检查点、50 ns 终点及其 restart 三件套、运行脚本与原始校验清单。

本次核心包**不含完整 DCD 轨迹，也不含每一阶段的中间 `.coor/.vel` 检查点**。这些文件仍在集群，完整路径与大小记录在 `DELIVERY_INDEX.json` 的 `deferred_files` 字段。需要重新分析整条含水轨迹或从其他中间时刻续算时，再按索引补传。

## 四条正式路径核对

| 体系 | 正式目录（位于 `four-pore-translocation/`） | 完整体系原子数 | 含起点帧数 | 最终验收 |
|---|---|---:|---:|---|
| dA40–3B07 | `da-3b07-run-57520631` | 720,355 | 386 | 40/40 有序通过 |
| dA40–7AHL | `da-7ahl-run-57524750` | 477,938 | 430 | 40/40 有序通过 |
| dT40–3B07 | `dt-3b07-run-57521883` | 601,971 | 376 | 40/40 有序通过 |
| dT40–7AHL | `dt-7ahl-run-57521882` | 405,132 | 433 | 40/40 有序通过 |

四条记录均满足 `complete_passage_observed: true`、`passed_prefix_count: 40`、`out_of_order_passage: false`。PSF、PDB 与所交付二进制坐标/速度的原子数已核对一致。

## 以最终记录为准的真实路径

以下均相对于原集群工作区。原查找清单中的 `deeper_beta`、`entry15.restart` 是早期线索；这四条正式路径实际使用的是下列起点，不应混用。

| 体系 | 完整体系目录 `system` | 正式起点前缀 `source` |
|---|---|---|
| dA40–3B07 | `polyda40-3m-kcl-3b07/formal-50ns` | `pore-fix-20260913/polyda40-3m-kcl-3b07/run-57323197/eq3` |
| dA40–7AHL | `polyda40-3m-kcl-7ahl/formal-50ns` | `pore-fix-20260913/polyda40-3m-kcl-7ahl/run-57323201/eq3` |
| dT40–3B07 | `polydt40-3m-kcl-3b07/structure-47p71ns-v2` | `polydt40-3m-kcl-3b07/structure-47p71ns-v2/eq3` |
| dT40–7AHL | `polydt40-3m-kcl-7ahl/structure-47p71ns-v2` | `polydt40-3m-kcl-7ahl/structure-47p71ns-v2/eq3` |

自由溶液 dT40：底座在 `dt-image-repair-20260915/box180/`，共 526,789 个原子；50 ns 末段在 `dt-extend-50ns-20260927/run-57445802/prod50`。PSF 应与历史清单中的完整 SHA-256 `a0d6451fda52af6c23f9b5072ec1f34eb605b041ee902ea627c43e166f1a6c90` 一致。

## 接收后使用

```bash
# 先将核心包和 SHA256SUMS 下载到同一目录
sha256sum -c SHA256SUMS
tar -xzf nanopore-final-core-inputs.tar.gz
sha256sum -c MANIFEST.sha256
```

也可以用附件 `verify_archive.py` 在不解压大文件的情况下核对：

```bash
python3 verify_archive.py nanopore-final-core-inputs.tar.gz --output-dir verification
```

解压后的 `workspace/` 保留原工作区相对目录；`forcefield/toppar/` 对应原 `/opt/charmm/toppar/`。在新机器上需要调整脚本中的绝对路径、NAMD 路径、分区和提交设置。四路径正式驱动为 `ordered_translocation.py`；历史辅助 `run.py` 包含早期方案，不能直接当作最终入口提交。

本包保留原始参数与状态，没有进行 GROMACS 转换，也没有重新提交仿真。更换软件后仍需做参数转换、能量与短程运行验证。只凭保存的状态不能保证不同软件/硬件下逐位一致的续算结果。

## 校验资料

- `SHA256SUMS`：压缩包整体校验值。
- `MANIFEST.sha256`：每个复制源文件的 SHA-256。
- `DELIVERY_INDEX.json`：来源路径、文件大小、原子数/检查点核对与待补大文件索引。
- `VERIFICATION.json`：交接包逐文件核验结果及 dT40 历史源文件校验对照。

本次为“核心底座与源/终检查点”交付。自由溶液 dA40 在仓库已有的底座与检查点可继续从 `ssdna/polyda40-3m-kcl/` 获取；其大 DCD 不在本次核心包内。
