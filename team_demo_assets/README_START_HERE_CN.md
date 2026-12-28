# PATINA 1.0.0 团队演示包

> 本程序供非商业学术研究、教学、复核及审稿免费使用。商业用途须另行付费授权。请参阅发行包中的 LICENSE 和 THIRD_PARTY.md。

## 快速开始

1. 将整个压缩包解压到本机可写、路径较短的目录，例如 `C:\PATINA`。不要直接在 ZIP 内运行，也不要放入多层嵌套目录。
2. 双击 `Start_Demo.cmd`。
3. 便携包已封装 Python、R 和 Relational workflow，无需另外安装。仅当便携 Python 运行时缺失或损坏时，才使用 `Setup_Demo_Environment.cmd` 修复；该备用流程需要 Conda 和网络连接。
4. 如需先检查封装运行时和数据，双击 `Validate_Demo.cmd`；最后应显示 `"ok": true`。

软件会自动打开 `demo/PRPN121_SpeciesPrior_Demo.mnqproj`，无需手动选择文件。

## 演示内容

- 真实 PRPN 子集：121 个非空且唯一的 Feature ID、978 条原始边。该演示数据恰好使用纯数字 ID；PATINA 将 Feature ID 视为不透明字符串，也兼容字母数字、前缀、前导零和 Unicode ID。
- 默认 `Cytoscape` 布局（GNPS-inspired family packing）、每个节点 Top-K 10、孤立点默认隐藏。
- 当前展示 159 条边、70 个连接节点、默认隐藏 51 个孤立 Features、4 个 molecular families；最大簇 50 个 features。
- 左侧 Feature 搜索、选择与孤立点临时查看。
- 网络布局、相似度阈值和 Top-K 调整。
- 5 个 features 的 17 条候选结果，以及候选接受、拒绝、保存和导出操作。
- Feature `2339` 的真实镜像 MS/MS 证据：39 个查询峰、36 个来源种子峰，支持左键框选、滚轮缩放和双击复位。
- 基于真实 SMILES 的来源种子与候选 RDKit 结构图；17 条候选记录均带候选结构。
- `Qualification → Species Prior` 中的 18,037 个物种模糊搜索；演示项目已选择 `Oryza sativa`。
- 本地只读物种先验索引：52,600 个植物结构键、1,101,041 个物种–结构关系。

推荐按 `docs/DEMO_WALKTHROUGH_CN.md` 的顺序进行 5–8 分钟演示。

## 演示包边界

这是一个**真实预计算结果交互演示包**，可以完整演示项目打开、网络浏览、Feature 交互、物种先验配置、候选审阅、保存和导出。

演示项目中的预计算结果保留其真实历史来源：`PRPN_DB_v26.06.05`。这一版本信息仅用于结果溯源，不代表新分析的推荐数据库。

重新执行完整的 `Run Qualification` 需要用户实验数据以及外接的当前授权数据库 `PRPN_DB_v26.07.22_candidate`。这些大型科学输入未放入共享包。若点击运行按钮，软件会真实检查所需输入并在缺少数据库或实验数据时阻止执行，不会伪造结果。

`demo_inputs` 中附带真实 MGF、seed 和 network 子集，供数据来源检查；它们不能单独替代完整 PRPN 数据库。

## 常见问题

### 双击启动后没有窗口

先运行 `Validate_Demo.cmd`。如果提示便携运行时缺失或损坏，先恢复完整压缩包；也可运行 `Setup_Demo_Environment.cmd` 使用 Conda 修复 Python 环境。

### 环境安装失败

确认系统已安装 Miniforge 或 Miniconda，并且可在命令行运行 `conda --version`。将演示包放到路径较短、具有写权限的位置后重试。

### 为什么输入 `rice` 没有结果？

物种来源没有经过验证的英文俗名字段。检索仅支持 accepted scientific names、curated aliases 和合理的拼写容错，避免制造不可靠的 common-name 匹配。可输入 `Oryza sativa` 或错拼示例 `Orysa satifa`。

### 物种先验会过滤候选吗？

不会。物种报道信息只对已有候选进行有上限的软排序，不新增、不删除候选，也不修改原始 `final_score`。

## 文件说明

- `Start_Demo.cmd`：启动并自动打开真实演示项目。
- `.runtime/env/`：随包提供的便携 Python 应用运行时。
- `runtime/R/`：Relational workflow 使用的最小便携 R 运行时。
- `Setup_Demo_Environment.cmd`：便携 Python 运行时被删除时的备用修复入口。
- `Validate_Demo.cmd`：检查封装运行时、哈希、SQLite、物种检索和真实项目结构。
- `demo/`：预计算真实项目。
- `demo_inputs/`：真实 MGF、seed 和 network 子集。
- `screenshots/`：界面预览。
- `SHA256SUMS.txt`：包内文件完整性清单。
- `PACKAGE_MANIFEST.json`：版本、范围及关键资产说明。
