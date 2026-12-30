# 幽门螺杆菌 HopQ–宿主 CEACAM1 致癌注射总开关阻断平台

**研究机构**：贝能达医养康研究院 · 结构生物学与计算多肽设计团队  
**研究方向**：方向 B — 跨临床亚型（Type I / Type II）HopQ–CEACAM1 保守结合界面解析与口服胃酸稳定 AI 阻断环肽设计

---

## 项目简介

幽门螺杆菌（*Helicobacter pylori*）的外膜黏附素 **HopQ** 与人胃上皮细胞表面受体 **CEACAM1**（N-末端 IgV 样结构域）的高亲和力结合，是 **IV 型分泌系统（T4SS）启动并向宿主细胞注射致癌毒力蛋白 CagA 的必要“总开关”**。

本项目基于三套实测高分辨率复合物晶体结构（RCSB PDB `6AW2`、`6GBG` Type I 与 `6GBH` Type II），定位跨亚型共有保守热点界面，构建**口服胃酸稳定（pH 2.0）+ 抗胃蛋白酶（Pepsin）+ 人源 7-mer 脱靶规避**的二硫键环肽阻断剂设计与云端自动化筛选管线。

---

## 已核实的结构与序列数据（Stage-1）

| 数据源 | 标识 | 亚型 / 范围 | 分辨率 / 规模 | 关键链标识 |
|--------|------|-------------|---------------|------------|
| RCSB PDB | `6AW2` | HopQ Type I – CEACAM1 | 2.68 Å | HopQ=`B` (353 aa), CEACAM1=`A` (107 aa) |
| RCSB PDB | `6GBG` | HopQ Type I (G27) – CEACAM1 | 2.80 Å | HopQ=`A` (321 aa), CEACAM1=`D` (110 aa) |
| RCSB PDB | `6GBH` | HopQ Type II – CEACAM1 | 2.59 Å | HopQ=`A/C` (318 aa), CEACAM1=`B/D` (108 aa) |
| NCBI Protein | *H. pylori* HopQ | 临床菌株序列 | **6,095 条** | 覆盖 Type I / Type II 临床流行株 |
| UniProtKB | `gene:hopQ` / `omp27` (`tax:210`) | 注释参考序列 | **28 / 30 条** | 标准参考株与同源注释 |

### 跨亚型（Type I ∩ Type II）核心保守热点（CEACAM1 侧）
三套复合物共有 **22 个保守接触残基**（≤4.5 Å），其中跨亚型高频核心热点为：
- **FG-loop 极性-疏水核心**：`N97`、`S93`、`D94`、`L95`、`Q89`、`I91`
- **C-strand 芳香疏水锚点**：`F29`、`Y34`、`G30`、`Y31`、`S32`
- **CC'-loop 氢键-构象支架**：`Q44`、`G41`、`T52`、`V39`、`G51`、`T56`、`N42`、`Y48`、`A49`、`G47`、`P59`
- **三结构全保守极性氢键锚点（≤3.5 Å）**：`Q44`（与 HopQ Type I `T149`/Type II `L141` 主链羰基成键）、`S93`（与 HopQ Type I `A243`/Type II `G243` 主链 NH 成键）

---

## 目录结构

```text
hpylori-hopq-ceacam1-ppi/
├── .github/workflows/
│   └── stage1_cloud_pipeline.yml   # GitHub Actions 云端一键执行（ESM-2 + 文库筛选 + 白红图表 + 报告）
├── configs/
│   └── default.yaml                # 结构、界面阈值、环肽打分权重与白红配色配置
├── data/pdb/                       # 6AW2.pdb, 6GBG.pdb, 6GBH.pdb
├── scripts/
│   └── run_stage1_cloud.py         # Stage-1 云端全流程入口脚本
├── src/
│   ├── structure/hopq_interface.py # 界面重原子接触、氢键、疏水锚点、跨亚型交集与截短肽提取
│   └── design/peptide_designer.py  # 二硫键环肽生成 + 胃酸/胃蛋白酶/GRAVY/电荷/7-mer 脱靶打分
├── tests/
│   └── test_smoke.py               # 本地轻量级 smoke test (<5s)
├── RESEARCH_PLAN.md                # 完整科研与湿实验闭环方案
└── pyproject.toml
```

---

## 快速验证（本地轻量 Smoke Test）

本地仅执行轻量结构验证与单元测试，所有大规模 ESM-2 推理、文库演化与图表渲染均通过 GitHub Actions 云端执行：

```bash
pytest tests/test_smoke.py
```

云端触发方式：推送到 `main` 分支，或在 GitHub Actions 页面手动触发 `Stage-1 HopQ-CEACAM1 Cloud Pipeline`。

---

*© 贝能达医养康研究院 (Bainengda Medical & Health Research Institute)*
