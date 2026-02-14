# MatSPH-Solver

高性能 SPH（光滑粒子流体动力学）求解器，基于 MATLAB + C/MEX + OpenMP 实现。

## 特性

- **模块化架构**：邻居搜索、物理计算、时间积分分离设计
- **高性能计算**：C/MEX + OpenMP 多线程加速
- **灵活配置**：INI 配置文件系统，支持多算例管理
- **重启功能**：自动保存/恢复仿真状态
- **多种边界条件**：周期性边界、壁面防穿透边界
- **自动编译**：MEX 模块自动检测和编译

## 项目结构

```
MatSPH-Solver/
├── cases/                    # 算例目录
│   ├── poiseuille/          # 泊肃叶流动算例
│   │   ├── SPH_Poiseuille.m # 主程序
│   │   └── config.ini       # 配置文件
│   └── kelvin_helmholtz/    # Kelvin-Helmholtz 不稳定性算例
│       ├── SPH_KH.m
│       └── config_kh.ini
├── mex/                     # MEX 加速模块
│   ├── sph_neighbor_search_mex.c  # 邻居搜索
│   └── sph_physics_mex.c          # 物理计算
├── utils/                   # 工具函数
│   ├── sph_sort_particles.m      # 粒子排序
│   ├── sph_periodic_bc.m         # 周期性边界
│   └── sph_wall_bc.m             # 壁面边界
└── build/                   # MEX 编译输出目录
```

## 快速开始

### 环境要求

- MATLAB R2018a 或更高版本
- C 编译器（支持 OpenMP）
  - Windows: Visual Studio 或 MinGW
  - Linux/macOS: GCC

### 运行算例

```matlab
% 进入算例目录
cd cases/poiseuille

% 运行仿真
run('SPH_Poiseuille.m')
```

或使用命令行批处理模式：

```bash
matlab -batch "cd('cases/poiseuille'); run('SPH_Poiseuille.m')"
```

### MEX 编译

程序首次运行时会**自动检测并编译** MEX 模块，无需手动操作。

如需手动编译：

**Windows (MSVC):**
```matlab
mex -R2018a -O COMPFLAGS="$COMPFLAGS /openmp" -output sph_neighbor_search_mex -outdir build mex/sph_neighbor_search_mex.c
mex -R2018a -O COMPFLAGS="$COMPFLAGS /openmp" -output sph_physics_mex -outdir build mex/sph_physics_mex.c
```

**Linux/macOS (GCC):**
```matlab
mex -R2018a -O CFLAGS="$CFLAGS -fopenmp" LDFLAGS="$LDFLAGS -fopenmp" -output sph_neighbor_search_mex -outdir build mex/sph_neighbor_search_mex.c
mex -R2018a -O CFLAGS="$CFLAGS -fopenmp" LDFLAGS="$LDFLAGS -fopenmp" -output sph_physics_mex -outdir build mex/sph_physics_mex.c
```

## 算例说明

### 1. 泊肃叶流动 (Poiseuille Flow)

二维平板通道层流，验证 SPH 方法的精度。

**物理参数：**
- 通道尺寸：1.0 m × 0.2 m
- 粒子间距：0.005 m
- 流体密度：1000 kg/m³
- 动力粘度：0.001 Pa·s

**运行：**
```matlab
cd cases/poiseuille
run('SPH_Poiseuille.m')
```

**预期结果：**
- L2 相对误差 < 5%
- 速度剖面与解析解吻合

### 2. Kelvin-Helmholtz 不稳定性

> ⚠️ **已知问题**：该算例目前存在 Bug，仿真结果可能不正确，正在修复中。

两层流体剪切流动，展示涡旋演化过程。

**运行：**
```matlab
cd cases/kelvin_helmholtz
run('SPH_KH.m')
```

## 配置文件

使用 INI 格式配置仿真参数：

```ini
[physical]
DL = 1.0          ; 通道长度 (m)
DH = 0.2          ; 通道高度 (m)
dp = 0.005        ; 粒子间距 (m)
rho0 = 1000.0     ; 参考密度 (kg/m³)
mu = 0.001        ; 动力粘度 (Pa·s)
U_f = 0.1         ; 特征速度 (m/s)
c_f = 10.0        ; 人工声速 (m/s)

[simulation]
end_time = 10.0           ; 仿真终止时间 (s)
output_interval = 1.0     ; 输出间隔 (s)
sort_interval = 100       ; 粒子排序间隔 (步)
restart_from_file = 1     ; 是否从重启文件恢复
```

## 环境变量控制

| 环境变量 | 作用 | 示例 |
|---------|------|------|
| `SPH_T_END` | 覆盖仿真终止时间 | `$env:SPH_T_END="0.01"` |
| `SPH_EARLY_STOP` | 关闭稳态提前停止 | `$env:SPH_EARLY_STOP="0"` |

**PowerShell 示例：**
```powershell
$env:SPH_T_END = "0.01"
matlab -batch "cd('cases/poiseuille'); run('SPH_Poiseuille.m')"
Remove-Item Env:SPH_T_END
```

## 性能优化

- **MEX 加速**：比纯 MATLAB 实现快 10-50 倍
- **OpenMP 并行**：多核 CPU 上可获得 2-4x 加速
- **Cell-Linked List**：邻居搜索复杂度从 O(N²) 降至 O(N)
- **粒子排序**：提升缓存命中率，减少内存访问延迟

## 数值方法

- **核函数**：Cubic Spline (Wendland C2)
- **密度计算**：密度求和 + 核梯度修正
- **时间积分**：双层时间步进（对流步 + 声学步）
- **粘性力**：标准 SPH 粘性模型
- **压力**：弱可压缩状态方程

## 边界条件

### 周期性边界
- x 方向周期性
- 缓冲层宽度：4 倍粒子间距

### 壁面边界
- 多层虚粒子（4 层）
- 防穿透机制：粒子距离 < 0.25dp 时弹回至 0.5dp

## 重启功能

程序自动保存仿真状态至 `restart.mat`，支持断点续算：

- 自动检测配置文件签名
- 验证粒子数量和数组尺寸
- 恢复时间步和所有物理量

## 故障排除

### MEX 编译失败

程序会自动回退到 MATLAB 实现（性能较慢但功能完整）。

检查编译器配置：
```matlab
mex -setup
```

### 数值不稳定

- 减小粒子间距 `dp`
- 增大人工声速 `c_f`
- 检查 CFL 条件

## 许可证

MIT License

## 贡献

欢迎提交 Issue 和 Pull Request！

## 引用

如果本项目对您的研究有帮助，请引用：

```bibtex
@software{matsph_solver,
  title = {MatSPH-Solver: High-Performance SPH Solver in MATLAB},
  year = {2026},
  url = {https://github.com/KIYOYOZU/MatSPH-Solver}
}
```
