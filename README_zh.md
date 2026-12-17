# Antipode.jl

**Antipode.jl** 是一个 Julia 软件包，通过细分实射影空间求一般实张量的全部实 Z-特征对。

[使用指南](docs/guide.md) · [示例](examples/) · [算法原理](docs/method.md) · [English](README.md)

## 安装

在 Julia 1.10 或更高版本中运行

```julia
import Pkg
Pkg.add(url="https://github.com/makoMakoGo/Antipode.jl")
```

## 基本用法

以四次型 $f(x) = x_1^4 + x_2^4 + x_3^4$ 对应的对称张量为例。

```julia
using Antipode

@var x[1:3]
f = sum(x.^4)
result = zeig(f, x)
```

```text
Antipode COMPLETE (1053 boxes, taylor), 13 real eigendirections
```

一对互为相反数的单位特征向量表示同一个方向。这个例子里，三个特征值 $1$、$1/2$ 和 $1/3$ 分别对应 3、6 和 4 个方向，共 13 个。

```julia
V = eigenvectors(result)  # 每列是一个单位特征向量的近似值
λ = eigenvalues(result)   # λ[j] 对应第 j 列 V[:, j]
enclosures(result)        # 各特征对的认证区间
```

`COMPLETE` 表示已经证明所有实特征方向都已找到，且每个方向只计一次。若返回 `UNRESOLVED`，可通过 `result.reason` 查看原因。

张量输入、多线程和求解器选项见[使用指南](docs/guide.md)。

一般张量用 `zeig(A)`，保留第一个指标。也可以直接用 `zeig(g, x)` 输入向量多项式。没有实特征方向时，认证完成后会返回空列表。见[非对称算例](examples/nonsymmetric.jl)。
