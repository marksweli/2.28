# 2.28

## 水沙两相流数学模型的PFEM开源实现分析

本仓库包含基于《水科学博士文库——水沙两相流数学模型及其应用》一书的分析文档，探讨如何利用PFEM（粒子有限元方法）开源代码实现水沙两相流的数值计算。

### 📄 分析文档

- [PFEM水沙两相流实现分析](PFEM_water_sand_two_phase_flow_analysis.md) — 完整分析文档，包含：
  - 书籍核心数学模型总结
  - PFEM方法原理与算法步骤
  - 开源PFEM框架概览（推荐Kratos Multiphysics）
  - 数学模型到代码的详细映射方案
  - 自定义两相流本构模型与拖曳力示例代码
  - 完整的Kratos配置示例
  - 关键实现难点与解决策略

### 🔗 推荐开源工具

- [Kratos Multiphysics](https://github.com/KratosMultiphysics/Kratos) — 最完善的PFEM开源框架