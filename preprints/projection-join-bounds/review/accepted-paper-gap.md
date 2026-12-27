# 与已发表同类工作的差距与弥补情况

本文件比较的是可公开核查的论文和官方投稿要求，不是录用预测。论文版本为 2026 年 12 月 26 日 UTC 的会议稿。

## 参照系

| 参照 | 可核查贡献 | 进入本稿的比较 |
|---|---|---|
| [PANDA](https://doi.org/10.46298/theoretics.25.12) | 将 Shannon 流证明转成连接执行步骤，并给出度约束下的宽度执行保证 | 本稿把单隐变量的充电列编译为更小的 packing。Q8 的算法只声称在给定超图、给定 FD 和基数约束下最坏输出最优，不声称击败所有重写 |
| [LpBound](https://doi.org/10.1145/3725321) | 面向多连接、分组和 \(\ell_p\) 度数统计的可计算估算器 | 本稿的贡献是投影与 FD 的结构分界，不是另一个通用的工程估算器。公开数据实验报告了简单 Cauchy--Schwarz 基线，因此没有把同一统计量的 LP 改善包装成新算法收益 |
| [Simple degree constraints](https://doi.org/10.1145/3725233) | 简单度约束的多项式 LP 与证明序列 | 本稿允许决定集中有任意多个可见属性，只限制其中隐变量至多一个，并保持指定投影和 FD。需要在正式版本中逐条说明这个条件与 simple degree 的包含关系 |
| [Bag Query Containment](https://doi.org/10.1145/3375395.3387645) | normal minorant 通过收缩和逐层互信息下降多拟阵 | 本稿保留输出和指定复合 FD，给每个输出至多一列的依赖编译。这是正面构造的技术增量，不能写成首次使用 normal-minorant 思想 |
| [Leapfrog Triejoin](https://doi.org/10.5441/002/icdt.2014.13) | 通过 renumbering 将最短列表扫描量转成合法重编号实例的输出量 | Q8 明确把这一步作为已有 renumbering 的适配，用于已去重旧输出加可见新属性 |
| [Graph width separation](https://arxiv.org/abs/2609.40018) | 无 FD 图上的多个宽度模型分离，包括五变量中心目标 | 本稿研究一个输出集合、无环 FD、一个变化基数上限和真实查询执行。不能把宽度分离本身称为新，需要强调投影目标和 FD 约束 |
| [Instance-sensitive evaluation](https://arxiv.org/abs/2612.09217) | 用额外投影统计和 separator 约束改进实例敏感保证 | 本稿只比较原始输入表规模和 FD 的 worst-case width。Q8 与该框架的比较限于同一 supplied constraints，不对所有额外统计或所有查询重写下界做断言 |
| [Output-sensitive entropic algorithms](https://arxiv.org/abs/2612.19349) | 已知输出规模后研究中间表和非 Shannon output inequality | 本稿的目标是输出规模本身。七变量矩阵计划中的非 Shannon 约束作用于最终过滤前候选列数。应避免说“超过全部已知算法” |
| [Color](https://www.vldb.org/pvldb/vol18/p130-deeds.pdf) 和 [Still Asking](https://www.vldb.org/pvldb/vol18/p5531-viktor.pdf) | 真实/图数据、系统和优化器基准，强调现实工作负载、端到端计划和误差影响 | 本稿是 foundations and algorithms 论文。公开数据仅作统计口径 sanity check，没有系统级速度或计划质量结果，不应与这类 benchmark paper 竞争同一证据标准 |

## 已弥补的差距

- 使用官方 PVLDB Volume 20 模板，正文和致谢结束在第 12 页，参考文献从第 12 页后半开始并延续到第 13 页。
- 模板、类文件、样式、BibTeX、正文均可在干净目录编译。PDF 字节在两次干净重建中一致，21 种字体均嵌入。
- 结论已经从“固定预算一个反例”收束到“单表预算路径上的真实曲线、复制阈值和 Q8 执行”。这比展示若干分散 LP 数值更容易核查。
- 核心公式都有独立有理数复核，复制阈值另有全标号 LP 检查、仿射延拓检查和负测试。
- 公开数据实验增加了直接 Cauchy--Schwarz 对照。52 例全部复现 joint LP 值，明确表明这项实验支持收集统计量，不支持新 LP 相对简单公式的优势。
- 受控合成实验冻结设计后运行 60 例。紧凑 LP 与完整 Shannon LP 全部相等，11 例相对指定递归 scalar/AGM 规则严格改善，49 例持平。论文明确这不是“击败所有手工计数公式”的证据。
- Q8 的 worst-case optimal 论证被限制为显式输出、原始超图、指定 cap/FD 和 renumbering 适配。没有宣称对所有数据库系统实现给出时间下界。

## 仍需作者人工完成的差距

1. 给出真实作者、机构、ORCID 和公开 artifact URL。当前稿的作者栏仍是审阅占位符。
2. 由未参与推导的研究者逐行复核网格删行、复制阈值和 Q8 renumbering 证明。
3. 在正文中补充一段与 [Im et al. 2025](https://arxiv.org/pdf/2504.02770#page=3) 和 [Bag Query Containment](https://arxiv.org/pdf/1906.09727v3#page=10) 的精确方法区别。
4. 选择投稿路线。若投 PVLDB Foundations and Algorithms，当前理论稿已适合送外部专家审阅，但不应把航班实验写成系统性能验证。
5. 根据目标会议当期政策确认生成式 AI 披露、材料公开和作者责任。当前稿已在致谢中说明 Codex 参与，但这不是任何会议政策的替代。

## 判断

该稿和同类已发表工作的主要差距已经从“缺少一个主要定理”转为：

- 理论结果是否被外部专家独立确认
- 新条件相对于已有 normal-minorant/simple-degree 技术的增量是否表述得足够精确
- 执行算法是否与 Tornado/PANDAExpress 做了同条件比较
- 真实数据实验是否保持为 bounded sanity check，而不是被误读为系统优势

这些差距可以通过修订和外部审读补齐，不需要再扩大研究问题。
