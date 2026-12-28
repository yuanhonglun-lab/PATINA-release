# 5–8 分钟团队演示顺序

1. 双击 `Start_Demo.cmd`，确认右上角项目状态显示真实 PRPN121 项目已经打开。
2. 在左侧 Feature 列表搜索 Feature `2339`，观察网络聚焦、真实查询/来源种子谱图和两张真实结构卡同步变化；用鼠标左键框选谱图区、滚轮缩放，再双击复位。
3. 在网络控制区切换布局；返回 `Cytoscape`，将 Top-K 改为其他值再恢复为 10，确认网络实时更新。
4. 选择一个孤立 feature，确认它会被临时显示；切换回连接节点后，孤立点再次隐藏。
5. 点击顶部 `1 Import Data`，进入 `Qualification` 页：
   - Prior strategy 选择 `Plant + target species (soft)`；
   - 输入 `Orysa satifa`；
   - 从结果中选择 `Oryza sativa`；
   - 展示 Poales / Poaceae / Oryza、2,373 个 reported compounds 和 2,636 条 occurrence records；
   - 说明先验只改变排序，从不排除候选；随后点击 Cancel 返回项目。
6. 选择有候选的 feature，在 Ranked Candidates 表中切换候选，并演示 Accept / Reject 的真实状态变化。
7. 使用 `File → Save Project As…` 保存副本，再使用顶部 `4 Export Results` 导出结果。
8. 使用 `File → Open Backend Output Folder`，确认打开的是项目从演示包恢复出的本地 outputs。

演示结束时说明：轻量包包含真实结果和本地物种先验，但完整后端重跑需要单独连接约 22.5 GB 的 PRPN 数据库。
