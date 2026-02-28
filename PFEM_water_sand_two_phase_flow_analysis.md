# 基于PFEM方法的水沙两相流数学模型开源实现分析

> 参考书目：《水科学博士文库——水沙两相流数学模型及其应用》

---

## 目录

1. [书籍核心内容概述](#1-书籍核心内容概述)
2. [PFEM方法原理](#2-pfem方法原理)
3. [开源PFEM框架概览](#3-开源pfem框架概览)
4. [数学模型到PFEM代码的映射](#4-数学模型到pfem代码的映射)
5. [基于Kratos Multiphysics的实现方案](#5-基于kratos-multiphysics的实现方案)
6. [示例：二维明渠水沙两相流PFEM模拟](#6-示例二维明渠水沙两相流pfem模拟)
7. [关键实现难点与解决策略](#7-关键实现难点与解决策略)
8. [扩展阅读与参考资源](#8-扩展阅读与参考资源)

---

## 1. 书籍核心内容概述

《水沙两相流数学模型及其应用》系统阐述了水沙两相流的数学建模理论与数值方法，主要内容包括：

### 1.1 基本控制方程

书中基于连续介质力学和两相流理论，建立了水沙两相流的控制方程组：

**水相（液相）连续性方程：**

$$\frac{\partial (1-S_v)}{\partial t} + \nabla \cdot [(1-S_v) \mathbf{u}_f] = 0$$

**水相动量方程：**

$$\rho_f (1-S_v) \left[\frac{\partial \mathbf{u}_f}{\partial t} + (\mathbf{u}_f \cdot \nabla)\mathbf{u}_f\right] = -（1-S_v)\nabla p + \nabla \cdot [(1-S_v)\boldsymbol{\tau}_f] + \rho_f (1-S_v) \mathbf{g} + \mathbf{F}_{fs}$$

**沙相（固相）连续性方程：**

$$\frac{\partial S_v}{\partial t} + \nabla \cdot [S_v \mathbf{u}_s] = 0$$

**沙相动量方程：**

$$\rho_s S_v \left[\frac{\partial \mathbf{u}_s}{\partial t} + (\mathbf{u}_s \cdot \nabla)\mathbf{u}_s\right] = -S_v \nabla p + \nabla \cdot [S_v \boldsymbol{\tau}_s] + \rho_s S_v \mathbf{g} - \mathbf{F}_{fs}$$

其中：
- $S_v$ — 泥沙体积浓度
- $\mathbf{u}_f$, $\mathbf{u}_s$ — 水相和沙相速度矢量
- $\rho_f$, $\rho_s$ — 水和泥沙密度
- $p$ — 压力
- $\boldsymbol{\tau}_f$, $\boldsymbol{\tau}_s$ — 水相和沙相应力张量
- $\mathbf{F}_{fs}$ — 两相间相互作用力（主要为拖曳力）

### 1.2 泥沙输运方程

**悬移质输运方程：**

$$\frac{\partial S_v}{\partial t} + \frac{\partial (u_j S_v)}{\partial x_j} = \frac{\partial}{\partial x_j}\left(\epsilon_s \frac{\partial S_v}{\partial x_j}\right) + \omega_s \frac{\partial S_v}{\partial z}$$

其中 $\epsilon_s$ 为泥沙扩散系数，$\omega_s$ 为泥沙沉速。

### 1.3 紊流模型

书中讨论了多种紊流模型在两相流中的应用：
- **k-ε 两方程模型**：适用于充分发展的紊流
- **k-ω 模型**：近壁区域表现优于 k-ε
- **大涡模拟（LES）**：用于对大尺度涡旋的直接求解
- **含沙紊流修正模型**：考虑泥沙对紊流结构的抑制/增强效应

### 1.4 两相间相互作用力

相间作用力主要包括：
- **拖曳力**（Drag Force）：基于 Schiller-Naumann、Gidaspow 等模型
- **虚拟质量力**（Virtual Mass Force）
- **升力**（Lift Force）
- **Basset 历史力**

### 1.5 边界条件

- 自由表面边界条件（动态边界 + 运动边界）
- 河床边界条件（泥沙起动条件、输沙率公式）
- 固壁边界条件（壁面函数法）
- 入口/出口边界条件

---

## 2. PFEM方法原理

### 2.1 什么是PFEM

PFEM（Particle Finite Element Method，粒子有限元方法）是由 Oñate 和 Idelsohn 等人提出的一种结合拉格朗日粒子追踪与有限元方法的数值方法。该方法特别适用于自由表面流动、流固耦合和大变形问题。

### 2.2 PFEM核心算法步骤

```
时间步 n → n+1 的计算流程：
┌──────────────────────────────────────────────────┐
│ 1. 识别计算域边界（Alpha-Shape 方法）              │
│    ↓                                              │
│ 2. 对粒子点集进行 Delaunay 三角剖分生成网格        │
│    ↓                                              │
│ 3. 在有限元网格上求解控制方程                       │
│    （Navier-Stokes + 泥沙输运方程）                │
│    ↓                                              │
│ 4. 更新粒子（节点）位置                            │
│    x_{n+1} = x_n + u * Δt                        │
│    ↓                                              │
│ 5. 必要时进行粒子添加/删除                          │
│    ↓                                              │
│ 6. 返回步骤1，进入下一时间步                        │
└──────────────────────────────────────────────────┘
```

### 2.3 PFEM方法对水沙两相流的优势

| 优势 | 说明 |
|------|------|
| **自由表面追踪** | 天然处理自由表面的演化，无需 VOF 或 Level Set 等附加方法 |
| **大变形能力** | 拉格朗日框架下自动处理流体大变形（如溃坝、洪水漫滩） |
| **界面捕捉** | 水沙界面可通过粒子属性自然表示 |
| **网格自适应** | 每步重新生成网格，避免网格畸变 |
| **物质输运** | 粒子自带物质属性（浓度），减少数值扩散 |

### 2.4 Updated Lagrangian 公式

PFEM 通常采用 Updated Lagrangian 形式，在当前构型上建立方程：

**动量方程弱形式：**

$$\int_{\Omega^n} \rho \frac{D\mathbf{u}}{Dt} \cdot \mathbf{w} \, d\Omega + \int_{\Omega^n} \boldsymbol{\sigma} : \nabla \mathbf{w} \, d\Omega = \int_{\Omega^n} \rho \mathbf{g} \cdot \mathbf{w} \, d\Omega + \int_{\Gamma^n} \mathbf{t} \cdot \mathbf{w} \, d\Gamma$$

**连续性方程（不可压约束）：**

$$\nabla \cdot \mathbf{u} = 0$$

---

## 3. 开源PFEM框架概览

### 3.1 Kratos Multiphysics（推荐）

- **仓库**：[KratosMultiphysics/Kratos](https://github.com/KratosMultiphysics/Kratos)（1200+ stars）
- **语言**：C++核心 + Python 接口
- **许可证**：BSD
- **PFEM模块**：
  - `PfemApplication` — 基础 PFEM 框架（网格重生成、Alpha-Shape 等）
  - `PfemFluidDynamicsApplication` — PFEM 流体动力学求解器
- **已有本构模型**：牛顿流体、Bingham 流体、Herschel-Bulkley 模型、μ(I) 流变模型、Frictional-Viscoplastic 模型
- **单元类型**：Updated Lagrangian 元、Two-Step Updated Lagrangian、Three-Step 格式
- **功能特点**：
  - 完善的 Delaunay 重网格机制
  - 自由表面检测（Alpha-Shape）
  - 流固耦合能力
  - 并行计算支持（OpenMP/MPI）
  - Python 脚本驱动，易于扩展

### 3.2 其他PFEM相关开源项目

| 项目 | 特点 | 链接 |
|------|------|------|
| **gpuPfem2** | PFEM-2 的 CUDA GPU 加速实现 | [andreyypopov/gpuPfem2](https://github.com/andreyypopov/gpuPfem2) |
| **pfem-2** | PFEM-2 C++ 实现 | [vikabondarchuk/pfem-2](https://github.com/vikabondarchuk/pfem-2) |
| **OpenSees** | 侧重于结构/岩土的 PFEM 模块 | [OpenSees](https://opensees.berkeley.edu/) |

### 3.3 为什么推荐 Kratos

1. **最完善的 PFEM 实现**：唯一同时提供 PfemApplication 和 PfemFluidDynamicsApplication 的开源框架
2. **活跃维护**：持续开发更新（1200+ stars，280+ forks）
3. **模块化架构**：便于添加自定义两相流模型
4. **Python 接口**：降低了二次开发的门槛
5. **丰富的本构模型库**：包含多种非牛顿流体模型，可扩展为含沙流体模型

---

## 4. 数学模型到PFEM代码的映射

### 4.1 整体映射方案

```
书中数学模型                    Kratos PFEM 代码模块
─────────────────────────────────────────────────────────
控制方程（NS方程）    ──→  PfemFluidDynamicsApplication/
                           custom_elements/
                           updated_lagrangian_element.cpp

泥沙输运方程         ──→  ConvectionDiffusionApplication/
                           (需要耦合或自定义单元)

两相流本构模型       ──→  PfemFluidDynamicsApplication/
                           custom_constitutive/
                           fluid_laws/

紊流模型            ──→  FluidDynamicsApplication/
                           (k-ε, k-ω 等现有实现)

自由表面追踪        ──→  PfemApplication/
                           custom_processes/
                           (Alpha-Shape 边界检测)

网格重生成          ──→  PfemApplication/
                           (Delaunay 三角剖分)

边界条件            ──→  PfemFluidDynamicsApplication/
                           python_scripts/
                           (入口、出口、壁面条件)
```

### 4.2 关键实现映射

#### 4.2.1 两相速度场求解

书中的两相动量方程需映射到 Kratos 的 Updated Lagrangian 单元中：

```
Kratos 已有单元：
├── updated_lagrangian_element        (基础 Updated Lagrangian)
├── two_step_updated_lagrangian_element  (两步法分裂格式)
├── three_step_first_order_updated_lagrangian_element
└── three_step_second_order_updated_lagrangian_element

扩展策略：
→ 基于 two_step_updated_lagrangian_element 扩展为两相流单元
→ 在单元级别添加沙相自由度和相间作用力项
```

#### 4.2.2 泥沙浓度场求解

```
方案A：利用现有对流扩散模块
→ ConvectionDiffusionApplication 求解浓度场
→ 通过 Python 层实现与 PFEM 流场的耦合

方案B：在 PFEM 粒子上直接携带浓度属性
→ 每个粒子节点存储 S_v（泥沙浓度）
→ 在有限元求解中增加浓度方程
→ 粒子移动时自动携带浓度信息（减少数值扩散）
```

#### 4.2.3 两相本构模型

```
Kratos 已有模型 → 扩展方向
牛顿流体 (Newtonian)     → 清水相本构
Bingham 流体             → 高浓度泥浆流变
μ(I) 流变模型            → 颗粒流/底层泥沙
Frictional-Viscoplastic  → 泥沙床面剪切

需要新增：
→ 含沙水体等效粘度模型: μ_eff = μ_f(1 + 2.5 S_v + ...)  (Einstein公式及修正)
→ 泥沙相应力模型（颗粒压力、颗粒粘度）
→ 相间拖曳力模型（Schiller-Naumann、Gidaspow等）
```

---

## 5. 基于Kratos Multiphysics的实现方案

### 5.1 环境搭建

```bash
# 1. 克隆 Kratos
git clone https://github.com/KratosMultiphysics/Kratos.git
cd Kratos

# 2. 安装依赖
sudo apt-get install python3-dev gcc g++ cmake libboost-all-dev

# 3. 配置编译（启用 PFEM 相关应用）
cat > cmake_build/configure.sh << 'EOF'
cmake ..                                                     \
  -DCMAKE_BUILD_TYPE=Release                                 \
  -DCMAKE_C_COMPILER=gcc                                     \
  -DCMAKE_CXX_COMPILER=g++                                   \
  -DKRATOS_BUILD_TESTING=ON                                  \
  -DKRATOS_INSTALL_PYTHON_USING_LINKS=ON                     \
  -DPFEM_APPLICATION=ON                                      \
  -DPFEM_FLUID_DYNAMICS_APPLICATION=ON                       \
  -DFLUID_DYNAMICS_APPLICATION=ON                             \
  -DCONVECTION_DIFFUSION_APPLICATION=ON                      \
  -DMESHING_APPLICATION=ON                                   \
  -DDELAUNAY_MESHING_APPLICATION=ON
EOF

# 4. 编译
mkdir -p cmake_build && cd cmake_build
bash configure.sh
make -j$(nproc)
make install
```

### 5.2 自定义两相流本构模型

在 `PfemFluidDynamicsApplication/custom_constitutive/fluid_laws/` 下创建新的含沙流体本构：

```cpp
// sediment_laden_fluid_2D_law.h
// 含沙水流等效粘度本构模型

#ifndef KRATOS_SEDIMENT_LADEN_FLUID_2D_LAW_H
#define KRATOS_SEDIMENT_LADEN_FLUID_2D_LAW_H

#include "fluid_constitutive_law.h"

namespace Kratos {

class SedimentLadenFluid2DLaw : public PfemFluidConstitutiveLaw {
public:
    typedef ProcessInfo ProcessInfoType;
    KRATOS_CLASS_POINTER_DEFINITION(SedimentLadenFluid2DLaw);

    // 构造函数
    SedimentLadenFluid2DLaw() = default;
    ~SedimentLadenFluid2DLaw() override = default;

    // 计算等效粘度
    // 基于Einstein-Roscoe公式: μ_eff = μ_f * (1 - S_v/S_vm)^(-2.5*S_vm)
    double GetEffectiveViscosity(
        ConstitutiveLaw::Parameters& rValues) const override
    {
        const Properties& r_properties = rValues.GetMaterialProperties();
        const double mu_f = r_properties[DYNAMIC_VISCOSITY];  // 清水粘度

        // 获取当前积分点的泥沙体积浓度
        const double Sv = GetSedimentConcentration(rValues);
        const double Sv_max = 0.65;  // 最大体积浓度

        // Einstein-Roscoe 修正粘度
        double mu_eff = mu_f * std::pow(1.0 - Sv / Sv_max, -2.5 * Sv_max);

        return mu_eff;
    }

    // 计算等效密度
    double GetEffectiveDensity(
        ConstitutiveLaw::Parameters& rValues) const override
    {
        const Properties& r_properties = rValues.GetMaterialProperties();
        const double rho_f = r_properties[DENSITY];         // 水密度
        const double rho_s = 2650.0;                        // 泥沙密度
        const double Sv = GetSedimentConcentration(rValues);

        // 混合密度
        return rho_f * (1.0 - Sv) + rho_s * Sv;
    }

private:
    double GetSedimentConcentration(
        ConstitutiveLaw::Parameters& rValues) const
    {
        // 从节点变量获取泥沙浓度
        // 此处需与浓度场求解器耦合
        const auto& r_geometry = rValues.GetElementGeometry();
        double Sv_avg = 0.0;
        for (unsigned int i = 0; i < r_geometry.PointsNumber(); ++i) {
            Sv_avg += r_geometry[i].GetSolutionStepValue(SEDIMENT_CONCENTRATION);
        }
        return Sv_avg / r_geometry.PointsNumber();
    }
};

}  // namespace Kratos
#endif
```

### 5.3 自定义两相间拖曳力过程

```cpp
// compute_drag_force_process.h
// 水沙两相间拖曳力计算

#ifndef KRATOS_COMPUTE_DRAG_FORCE_PROCESS_H
#define KRATOS_COMPUTE_DRAG_FORCE_PROCESS_H

#include "includes/kratos_parameters.h"
#include "processes/process.h"

namespace Kratos {

class ComputeDragForceProcess : public Process {
public:
    KRATOS_CLASS_POINTER_DEFINITION(ComputeDragForceProcess);

    ComputeDragForceProcess(ModelPart& rModelPart, Parameters rParameters)
        : mrModelPart(rModelPart)
    {
        mDragModel = rParameters["drag_model"].GetString();  // "schiller_naumann" 或 "gidaspow"
        mParticleDiameter = rParameters["particle_diameter"].GetDouble();
    }

    void Execute() override
    {
        const double rho_f = mrModelPart.GetProcessInfo()[DENSITY];
        const double mu_f = mrModelPart.GetProcessInfo()[DYNAMIC_VISCOSITY];

        for (auto& rNode : mrModelPart.Nodes()) {
            const double Sv = rNode.GetSolutionStepValue(SEDIMENT_CONCENTRATION);
            const auto& u_f = rNode.GetSolutionStepValue(VELOCITY);          // 水相速度
            const auto& u_s = rNode.GetSolutionStepValue(SEDIMENT_VELOCITY); // 沙相速度

            array_1d<double, 3> u_rel = u_f - u_s;  // 相对速度
            const double u_rel_norm = norm_2(u_rel);

            // 计算颗粒雷诺数
            const double Re_p = rho_f * u_rel_norm * mParticleDiameter / mu_f;

            // 拖曳系数
            double Cd = ComputeDragCoefficient(Re_p, Sv);

            // 拖曳力 = beta * (u_f - u_s)
            // beta = 3/4 * Cd * rho_f * Sv * |u_rel| / d_p
            double beta = 0.75 * Cd * rho_f * Sv * u_rel_norm / mParticleDiameter;

            array_1d<double, 3> drag_force = beta * u_rel;
            rNode.GetSolutionStepValue(DRAG_FORCE) = drag_force;
        }
    }

private:
    ModelPart& mrModelPart;
    std::string mDragModel;
    double mParticleDiameter;

    double ComputeDragCoefficient(double Re_p, double Sv) const
    {
        if (mDragModel == "schiller_naumann") {
            // Schiller-Naumann 拖曳系数
            if (Re_p < 1000.0) {
                return 24.0 / Re_p * (1.0 + 0.15 * std::pow(Re_p, 0.687));
            } else {
                return 0.44;
            }
        } else {  // gidaspow
            // Gidaspow 模型（考虑浓度影响）
            if (Sv < 0.2) {
                // 稀疏区域：Wen-Yu
                double Cd_0 = (Re_p < 1000.0)
                    ? 24.0 / Re_p * (1.0 + 0.15 * std::pow(Re_p, 0.687))
                    : 0.44;
                return Cd_0 * std::pow(1.0 - Sv, -2.65);
            } else {
                // 密集区域：Ergun
                return 150.0 * Sv / ((1.0 - Sv) * Re_p) + 1.75;
            }
        }
    }
};

}  // namespace Kratos
#endif
```

### 5.4 Python 层耦合求解脚本

```python
# pfem_water_sediment_solver.py
# 水沙两相流 PFEM 耦合求解器

import KratosMultiphysics
import KratosMultiphysics.PfemFluidDynamicsApplication as PfemFluid
import KratosMultiphysics.ConvectionDiffusionApplication as ConvDiff

class WaterSedimentPFEMSolver:
    """基于PFEM方法的水沙两相流耦合求解器"""

    def __init__(self, model, settings):
        self.model = model
        self.settings = settings

        # 创建模型部件
        self.fluid_model_part = model.CreateModelPart("FluidModelPart")
        self.sediment_model_part = model.CreateModelPart("SedimentModelPart")

        # 初始化 PFEM 流体求解器
        self._setup_fluid_solver()

        # 初始化泥沙输运求解器
        self._setup_sediment_solver()

    def _setup_fluid_solver(self):
        """配置 PFEM 流体求解器"""
        fluid_settings = KratosMultiphysics.Parameters("""{
            "solver_type": "pfem_fluid_solver",
            "model_part_name": "FluidModelPart",
            "domain_size": 2,
            "time_stepping": {
                "automatic_time_step": true,
                "CFL_number": 0.5
            },
            "constitutive_law": {
                "name": "SedimentLadenFluid2DLaw"
            },
            "velocity_linear_solver_settings": {
                "solver_type": "bicgstab",
                "tolerance": 1e-6,
                "max_iteration": 200
            },
            "pressure_linear_solver_settings": {
                "solver_type": "amgcl",
                "tolerance": 1e-6,
                "max_iteration": 200
            }
        }""")
        # 此处实例化 PFEM 求解器
        # self.fluid_solver = PfemFluid.PfemFluidSolver(self.model, fluid_settings)

    def _setup_sediment_solver(self):
        """配置泥沙浓度输运求解器"""
        sediment_settings = KratosMultiphysics.Parameters("""{
            "solver_type": "convection_diffusion",
            "model_part_name": "SedimentModelPart",
            "unknown_variable": "SEDIMENT_CONCENTRATION",
            "diffusion_variable": "SEDIMENT_DIFFUSIVITY",
            "velocity_variable": "VELOCITY",
            "specific_heat_variable": "SPECIFIC_HEAT"
        }""")
        # self.sediment_solver = ConvDiff.ConvectionDiffusionSolver(
        #     self.model, sediment_settings)

    def solve_time_step(self):
        """单时间步求解流程"""
        # 步骤1：PFEM 网格重生成
        self._remesh()

        # 步骤2：求解流场（含沙等效粘度）
        self._solve_fluid()

        # 步骤3：计算相间作用力
        self._compute_interphase_forces()

        # 步骤4：求解泥沙浓度场
        self._solve_sediment_transport()

        # 步骤5：更新物性（密度、粘度）
        self._update_mixture_properties()

        # 步骤6：更新粒子位置
        self._update_particles()

    def _remesh(self):
        """PFEM 重网格：Alpha-Shape + Delaunay 三角剖分"""
        # Alpha-Shape 识别边界
        # Delaunay 三角剖分生成新网格
        # Kratos 的 PfemApplication 提供该功能
        pass

    def _solve_fluid(self):
        """求解 Navier-Stokes 方程"""
        # 使用 Updated Lagrangian 有限元
        # 分步法（Fractional Step）：
        #   Step 1: 求解动量方程得到中间速度
        #   Step 2: 求解压力 Poisson 方程
        #   Step 3: 速度修正
        pass

    def _compute_interphase_forces(self):
        """计算水沙两相间作用力"""
        # 拖曳力计算
        # F_drag = beta * (u_f - u_s)
        pass

    def _solve_sediment_transport(self):
        """求解泥沙输运方程"""
        # 对流-扩散方程求解
        # 含沉降速度源项
        pass

    def _update_mixture_properties(self):
        """根据浓度更新混合流体物性"""
        for node in self.fluid_model_part.Nodes:
            Sv = node.GetSolutionStepValue(
                KratosMultiphysics.SEDIMENT_CONCENTRATION)

            # 更新密度
            rho_f = 1000.0  # 水密度
            rho_s = 2650.0  # 沙密度
            rho_m = rho_f * (1.0 - Sv) + rho_s * Sv
            node.SetSolutionStepValue(KratosMultiphysics.DENSITY, rho_m)

            # 更新粘度（Einstein-Roscoe）
            mu_f = 0.001  # 清水动力粘度
            Sv_max = 0.65
            if Sv < Sv_max:
                mu_m = mu_f * (1.0 - Sv / Sv_max) ** (-2.5 * Sv_max)
            else:
                mu_m = mu_f * 1e6  # 浓度接近极限时给予极大粘度
            node.SetSolutionStepValue(
                KratosMultiphysics.DYNAMIC_VISCOSITY, mu_m)

    def _update_particles(self):
        """更新粒子（节点）位置"""
        dt = self.fluid_model_part.ProcessInfo[KratosMultiphysics.DELTA_TIME]
        for node in self.fluid_model_part.Nodes:
            vel = node.GetSolutionStepValue(KratosMultiphysics.VELOCITY)
            node.X += vel[0] * dt
            node.Y += vel[1] * dt
            node.Z += vel[2] * dt
```

---

## 6. 示例：二维明渠水沙两相流PFEM模拟

### 6.1 问题描述

模拟一个二维明渠中的水沙两相流：
- 渠道长度 L = 10 m，水深 H = 0.5 m
- 入口流速 U = 1.0 m/s
- 入口含沙浓度 S_v = 0.05（5%）
- 泥沙粒径 d = 0.1 mm，密度 ρ_s = 2650 kg/m³

### 6.2 Kratos ProjectParameters.json 配置

```json
{
    "problem_data": {
        "problem_name": "channel_sediment_flow",
        "start_time": 0.0,
        "end_time": 20.0,
        "echo_level": 1,
        "parallel_type": "OpenMP",
        "number_of_threads": 4
    },
    "solver_settings": {
        "solver_type": "pfem_fluid_nodal_integration_solver",
        "model_part_name": "PfemFluidModelPart",
        "domain_size": 2,
        "time_stepping": {
            "automatic_time_step": true,
            "CFL_number": 0.5,
            "minimum_delta_time": 1e-6,
            "maximum_delta_time": 0.01
        },
        "reform_dofs_at_each_step": true,
        "constitutive_law_settings": {
            "constitutive_law_name": "Newtonian2DLaw"
        },
        "material_import_settings": {
            "materials_filename": "FluidMaterials.json"
        },
        "velocity_linear_solver_settings": {
            "solver_type": "bicgstab",
            "tolerance": 1e-6,
            "max_iteration": 500
        },
        "pressure_linear_solver_settings": {
            "solver_type": "amgcl",
            "tolerance": 1e-6,
            "max_iteration": 500
        },
        "bodies_list": [
            {
                "body_type": "Fluid",
                "body_name": "WaterBody",
                "parts_list": ["Water"]
            }
        ],
        "problem_domain_sub_model_part_list": ["Water"],
        "processes_sub_model_part_list": ["Inlet", "Outlet", "Bottom", "FreeSurface"]
    },
    "processes": {
        "constraints_process_list": [
            {
                "python_module": "assign_vector_components_to_nodes_process",
                "kratos_module": "KratosMultiphysics.PfemFluidDynamicsApplication",
                "Parameters": {
                    "model_part_name": "PfemFluidModelPart.Inlet",
                    "variable_name": "VELOCITY",
                    "value": [1.0, 0.0, 0.0],
                    "interval": [0.0, "End"]
                }
            },
            {
                "python_module": "assign_scalar_to_nodes_process",
                "kratos_module": "KratosMultiphysics.PfemFluidDynamicsApplication",
                "Parameters": {
                    "model_part_name": "PfemFluidModelPart.Bottom",
                    "variable_name": "VELOCITY_Y",
                    "value": 0.0
                }
            }
        ],
        "loads_process_list": [
            {
                "python_module": "assign_modulus_and_direction_to_nodes_process",
                "kratos_module": "KratosMultiphysics.PfemFluidDynamicsApplication",
                "Parameters": {
                    "model_part_name": "PfemFluidModelPart.Water",
                    "variable_name": "VOLUME_ACCELERATION",
                    "modulus": 9.81,
                    "direction": [0.0, -1.0, 0.0]
                }
            }
        ],
        "remeshing_process_list": [
            {
                "python_module": "remesh_fluid_domains_process",
                "kratos_module": "KratosMultiphysics.PfemFluidDynamicsApplication",
                "Parameters": {
                    "model_part_name": "PfemFluidModelPart",
                    "meshing_strategy": {
                        "remesh": true,
                        "refine": true,
                        "transfer": true,
                        "reference_element_type": "TwoStepUpdatedLagrangianVPFluidElement2D3N",
                        "reference_condition_type": "CompositeCondition2D2N"
                    },
                    "spatial_bounding_box": {
                        "upper_point": [10.0, 1.5, 0.0],
                        "lower_point": [0.0, -0.1, 0.0]
                    },
                    "spatial_refining_box": {
                        "reference_mesh_size": 0.02,
                        "upper_point": [10.0, 0.6, 0.0],
                        "lower_point": [0.0, 0.0, 0.0]
                    }
                }
            }
        ],
        "output_process_list": [
            {
                "python_module": "gid_output_process",
                "kratos_module": "KratosMultiphysics",
                "Parameters": {
                    "model_part_name": "PfemFluidModelPart",
                    "output_name": "channel_sediment_results",
                    "postprocess_parameters": {
                        "result_file_configuration": {
                            "output_control_type": "time",
                            "output_interval": 0.1,
                            "nodal_results": [
                                "VELOCITY",
                                "PRESSURE",
                                "DENSITY"
                            ]
                        }
                    }
                }
            }
        ]
    }
}
```

### 6.3 材料定义文件

```json
{
    "properties": [
        {
            "model_part_name": "PfemFluidModelPart.Water",
            "properties_id": 1,
            "Material": {
                "constitutive_law": {
                    "name": "Newtonian2DLaw"
                },
                "Variables": {
                    "DENSITY": 1000.0,
                    "DYNAMIC_VISCOSITY": 0.001,
                    "BULK_MODULUS": 2.15e9,
                    "YIELD_SHEAR": 0.0
                },
                "Tables": {}
            }
        }
    ]
}
```

### 6.4 运行脚本

```python
# MainKratos.py
import KratosMultiphysics
from KratosMultiphysics.PfemFluidDynamicsApplication \
    import pfem_fluid_dynamics_analysis

if __name__ == "__main__":
    with open("ProjectParameters.json", 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    model = KratosMultiphysics.Model()
    simulation = pfem_fluid_dynamics_analysis.PfemFluidDynamicsAnalysis(
        model, parameters)
    simulation.Run()
```

```bash
# 运行命令
python3 MainKratos.py
```

---

## 7. 关键实现难点与解决策略

### 7.1 两相耦合策略

| 难点 | 解决策略 |
|------|----------|
| 两相速度场耦合 | 采用分步迭代法：先固定沙相速度求解水相，再固定水相速度求解沙相 |
| 浓度-速度耦合 | 采用外迭代（Picard 迭代），每步更新等效物性后重新求解 |
| 稳定性问题 | 添加 PSPG/SUPG 稳定化项；控制 CFL 数 < 0.5 |
| 大浓度梯度 | 在粒子层面处理浓度输运，利用 PFEM 天然优势减少数值扩散 |

### 7.2 泥沙沉降速度处理

```
沉降速度模型选择：
├── 单颗粒沉速（Stokes/Allen/Newton 区）
│   ω_0 = (ρ_s - ρ_f) * g * d² / (18 * μ_f)   (Stokes 区, Re_p < 1)
│
├── 群体沉降速度修正（Richardson-Zaki）
│   ω_s = ω_0 * (1 - S_v)^n
│   n = 4.65 (Re_p < 0.2), n = 2.39 (Re_p > 500)
│
└── PFEM中的实现
    → 将沉降速度作为源项加入浓度方程
    → 或直接修改粒子的纵向位移
```

### 7.3 Alpha-Shape 参数选择

Alpha-Shape 参数直接影响自由表面检测的精度：

```
推荐值：
α = 1.2 ~ 1.5 × h_avg

其中 h_avg 为平均单元尺寸

- α 过小 → 自由表面过于破碎，可能出现孤立粒子
- α 过大 → 自由表面过于光滑，丢失细节
- 含沙区域建议使用较小的 α 以捕捉沙相界面
```

### 7.4 网格重生成中的浓度映射

```
问题：PFEM 每步重网格后，浓度场需要从旧网格映射到新网格

解决方案：
1. 节点不变映射（推荐）：
   - PFEM 中粒子=节点，粒子不变则浓度无需映射
   - 仅新增粒子需通过插值获得浓度

2. 高阶插值映射：
   - 新增节点浓度 = Σ N_i * S_v_i （形函数插值）
   - 保证质量守恒

3. SPH 式核函数映射：
   - S_v(x_new) = Σ (m_j/ρ_j) * S_v_j * W(x_new - x_j, h)
```

### 7.5 河床侵蚀与淤积

```
侵蚀/淤积模型需要在 PFEM 中特殊处理：

侵蚀：河床粒子被"释放"进入流体
→ 在河床界面处，当底部剪切力 τ_b > τ_c（临界起动剪切力）
→ 将河床节点标记为流体节点
→ 赋予初始浓度和速度

淤积：流体中的泥沙粒子沉降到河床
→ 当底层粒子的浓度 S_v > S_v_deposit
→ 将该粒子标记为河床节点
→ 更新河床边界几何
```

---

## 8. 扩展阅读与参考资源

### 8.1 关键文献

1. **Oñate E, Idelsohn SR, Del Pin F, Aubry R.** "The Particle Finite Element Method — An Overview." *International Journal of Computational Methods*, 2004, 1(2): 267-307.

2. **Idelsohn SR, Oñate E, Del Pin F.** "The Particle Finite Element Method: A Powerful Tool to Solve Incompressible Flows with Free Surfaces and Breaking Waves." *International Journal for Numerical Methods in Engineering*, 2006, 65(10): 1580-1604.

3. **Cremonesi M, Franci A, Idelsohn SR, Oñate E.** "A State of the Art Review of the Particle Finite Element Method (PFEM)." *Archives of Computational Methods in Engineering*, 2020, 27(5): 1709-1735.

4. **Franci A, Oñate E, Carbonell JM.** "Unified Lagrangian Formulation for Solid and Fluid Mechanics and FSI Problems." *Computer Methods in Applied Mechanics and Engineering*, 2016, 298: 520-547.

5. **Zhang X, Krabbenhoft K, Pedroso DM, et al.** "Particle Finite Element Analysis of Large Deformation and Granular Flow Problems." *Computers and Geotechnics*, 2013, 54: 133-142.

### 8.2 开源代码仓库

| 资源 | 链接 |
|------|------|
| Kratos Multiphysics | https://github.com/KratosMultiphysics/Kratos |
| Kratos Examples | https://github.com/KratosMultiphysics/Examples |
| Kratos GiD Interface | https://github.com/KratosMultiphysics/GiDInterface |
| gpuPfem2 (GPU加速) | https://github.com/andreyypopov/gpuPfem2 |

### 8.3 推荐学习路径

```
学习路线图：
1. 基础阶段
   ├── 理解有限元方法基础（Galerkin 方法、弱形式）
   ├── 学习 Lagrangian vs Eulerian 框架
   └── 掌握 Delaunay 三角剖分和 Alpha-Shape 算法

2. PFEM 入门
   ├── 阅读 Oñate & Idelsohn (2004) 原始论文
   ├── 安装 Kratos 并运行 PFEM 示例（溃坝、水滴碰撞等）
   └── 理解 Kratos 的 PfemFluidDynamicsApplication 代码结构

3. 水沙两相流扩展
   ├── 实现含沙流体等效粘度模型
   ├── 耦合浓度输运方程
   ├── 添加拖曳力模型
   └── 处理河床边界（侵蚀/淤积）

4. 验证与应用
   ├── 与经典解析解对比（均匀流含沙浓度分布）
   ├── 与实验数据对比（明渠输沙）
   └── 应用于实际工程问题（河道冲淤、水库排沙等）
```

---

## 总结

基于书中的水沙两相流数学模型，利用 PFEM 方法进行数值计算的最佳开源路径是：

1. **以 Kratos Multiphysics 为基础平台**，利用其成熟的 PFEM 框架（PfemApplication + PfemFluidDynamicsApplication）
2. **扩展本构模型**，实现含沙水流的等效粘度和密度计算
3. **耦合浓度输运**，利用粒子天然的物质携带特性减少数值扩散
4. **添加相间作用力**，实现水沙两相动量交换
5. **处理河床边界**，实现泥沙冲淤过程的动态模拟

PFEM 方法的核心优势在于其天然处理自由表面和大变形流动的能力，这使其成为模拟水沙两相流（特别是溃坝、洪水漫滩、水库排沙等问题）的理想选择。
