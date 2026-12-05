# Burgers 方程学习笔记（理论完善版 v2.0）

> **学习目标**：从 Burgers 方程的数学形式出发，理解对流项的来源，亲自推导弱形式、P1 有限元的局部矩阵、全局装配与时间离散，最终能解释一个固定网格 Burgers 求解器究竟在计算什么。
>
> **本次范围**：理论优先，主要以一维黏性 Burgers 入门，以**二维标量黏性 Burgers + 固定三角形网格 + P1 有限元**为主要对象。二维、三维向量 Burgers 用于辨析及后续推广；暂时不引入移动网格，也不要求完整掌握非线性 PDE 的存在唯一性理论。
>
> **整理说明**：以原版《Burgers 方程学习笔记》为底稿，保留“先提出疑问，再推导，再解释公式”的学习风格。本版特别补充了：初边值问题、任意三角形的形函数和梯度、二维局部矩阵、两三角形装配示例、非线性项的三种矩阵表示、时间推进、制造解验证和基础能量估计。原笔记中尚未展开的推导，在这里均属于**新增学习内容**，不意味着此前已独立掌握。

---

## 阅读导航

1. [一、Burgers 方程初印象](#一burgers-方程初印象)：一维、二维标量、多维向量、与 NS 的关系。
2. [二、非线性对流项从哪里来](#二非线性对流项从哪里来)：牛顿第二定律、物质导数和 Burgers 建模。
3. [三、从强形式到弱形式](#三从强形式到弱形式)：为何要积分、为何要分部积分。
4. [四、一维 P1 有限元离散](#四一维-p1-有限元离散)：质量矩阵、刚度矩阵、非线性项。
5. [五、二维三角形 P1 单元](#五二维三角形-p1-单元)：从特殊三角形推广到任意三角形。
6. [六、二维 Burgers 的局部矩阵与全局装配](#六二维-burgers-的局部矩阵与全局装配)：真正计算二维非线性项。
7. [七、时间离散和非线性方程求解](#七时间离散和非线性方程求解)：IMEX、Picard、Newton。
8. [八、怎样判断数值解是否可信](#八怎样判断数值解是否可信)：残差、制造解、收敛和能量。
9. [九、三维推广和后续学习](#九三维推广和后续学习)：三维四面体、标量与向量模型的区别。
10. [附录](#附录)：公式速查、术语与自检题。

---

# 一、Burgers 方程初印象

## 1.1 一维黏性 Burgers 方程

我们先从最熟悉的一维形式开始：

$$
\boxed{u_t+uu_x-\nu u_{xx}=f,\qquad \nu>0.}
$$

其中：

- $u=u(x,t)$：未知标量函数；在 Burgers 的经典解释中，可以把它看成一维速度。
- $u_t$：固定空间位置的时间变化率。
- $uu_x$：非线性自对流项。
- $-\nu u_{xx}$：写在左侧的扩散项；若移到右侧就是 $+\nu u_{xx}$。
- $f=f(x,t)$：外部源项。
- $\nu$：运动黏度或扩散系数，若空间与时间具有常规物理量纲，则其量纲为 $\mathrm L^2/\mathrm T$。

我最初觉得难的不是扩散项，而是 $uu_x$：为什么未知量 $u$ 还要乘上自己的导数？为什么这样的方程会是非线性的？

判断是否线性的关键在于**未知函数进入方程的方式**。例如：

$$
u u_{xx}-u_t-c(x,t)u_x=-f$$

在给定系数 $c(x,t)$ 的情况下仍然是线性的；但是 $uu_x$ 中的乘数 $u$ 本身也是未知函数，所以是非线性的。

## 1.2 二维标量 Burgers 方程

现在让 $u$ 依赖二维位置：

$$u=u(x,y,t)\in\mathbb R.$$

我们学习过的一种二维标量 Burgers 型模型是：

$$
\boxed{u_t+u(u_x+u_y)-\nu\Delta u=f,\qquad \Delta u=u_{xx}+u_{yy}.}
$$

**这里必须说明**：这是一种具体的二维标量模型，并不是一维 Burgers 在高维的唯一推广；它与后面“二维向量 Burgers”也不是同一个未知量结构。

我曾经想当然地把一维中的 $uu_x$ 变成 $u\nabla u$，但这会出现类型不一致：

$$u\nabla u=(uu_x,uu_y)^T$$

是向量，而 $u_t$、$\Delta u$、$f$ 都是标量，不能直接相加。

一种正确写法是引入依赖于解的对流速度：

$$\mathbf b=(u,u)^T.$$

于是：

$$\mathbf b\cdot\nabla u=uu_x+uu_y.$$

方程写成：

$$
\boxed{u_t+\mathbf b\cdot\nabla u-\nu\Delta u=f,\qquad\mathbf b=(u,u)^T.}
$$

后面二维 P1 有限元离散的主角，就是这个模型。

## 1.3 二维向量 Burgers 方程

若未知函数本身就是一个二维速度向量：

$$\mathbf u=(u,v)^T,$$

则二维向量 Burgers 可写为：

$$
\boxed{\mathbf u_t+(\mathbf u\cdot\nabla)\mathbf u-\nu\Delta\mathbf u=\mathbf f.}
$$

这里：

$$\mathbf u\cdot\nabla=u\partial_x+v\partial_y.$$

**括号中的东西首先是微分算子**，然后它才作用于向量场 $\mathbf u$：

$$
(\mathbf u\cdot\nabla)\mathbf u=
\begin{pmatrix}
 uu_x+vu_y\\uv_x+vv_y
\end{pmatrix}.
$$

因此原来的向量方程是以下两条相互耦合的方程：

$$
\begin{cases}
 u_t+uu_x+vu_y-\nu(u_{xx}+u_{yy})=f_1,\\
 v_t+uv_x+vv_y-\nu(v_{xx}+v_{yy})=f_2.
\end{cases}
$$

这里有两个未知标量函数 $u,v$，而上一节的二维标量模型只有一个未知函数 $u$。这一区别会直接影响有限元的自由度数、矩阵结构及求解方法。

## 1.4 三维与一般维数

三维向量速度场为 $\mathbf u=(u,v,w)^T$，对应的对流项为：

$$
(\mathbf u\cdot\nabla)\mathbf u=
\begin{pmatrix}
 uu_x+vu_y+wu_z\\
 uv_x+vv_y+wv_z\\
 uw_x+vw_y+ww_z
\end{pmatrix}.
$$

对 $d$ 维向量场 $\mathbf u=(u_1,\ldots,u_d)^T$，第 $i$ 个分量满足：

$$
\boxed{
\frac{\partial u_i}{\partial t}
+\sum_{j=1}^d u_j\frac{\partial u_i}{\partial x_j}
-\nu\sum_{j=1}^d\frac{\partial^2u_i}{\partial x_j^2}=f_i,
\quad i=1,\ldots,d.
}
$$

若约定雅可比矩阵 $(D\mathbf u)_{ij}=\partial_{x_j}u_i$，那么：

$$\boxed{(\mathbf u\cdot\nabla)\mathbf u=(D\mathbf u)\mathbf u.}$$

这和我们之前复习的多元函数链式法则可以连起来。

## 1.5 与 Navier–Stokes 方程的关系

在密度 $\rho$、动力黏度 $\mu$ 为常数，且流体为不可压缩牛顿流体的假设下：

$$
\begin{cases}
\rho\bigl[\mathbf u_t+(\mathbf u\cdot\nabla)\mathbf u\bigr]
=-\nabla p+\mu\Delta\mathbf u+\rho\mathbf b,\\
\nabla\cdot\mathbf u=0.
\end{cases}
$$

令 $\nu=\mu/\rho$，$\pi=p/\rho$，得到：

$$
\begin{cases}
\mathbf u_t+(\mathbf u\cdot\nabla)\mathbf u
+\nabla\pi-\nu\Delta\mathbf u=\mathbf b,\\
\nabla\cdot\mathbf u=0.
\end{cases}
$$

与向量 Burgers 比较，两者有相同形式的非线性自对流项和黏性扩散项。但是：

1. NS 还包含压力及其梯度，压力和速度通常需要耦合求解。
2. 不可压缩 NS 还要求 $\nabla\cdot\mathbf u=0$。
3. 一维 Burgers **不是**“一维不可压缩 NS 直接去掉压力”：一维不可压缩条件会给出 $u_x=0$，而 Burgers 可以有 $u_x\ne0$。

所以学习 Burgers 的价值是：先用相对简单的模型掌握“非线性对流 + 扩散”的计算结构，为以后研究更复杂的流体方程做准备。

---

# 二、非线性对流项从哪里来

## 2.1 两种观察流体的方式

经典力学中的牛顿第二定律是 $\mathbf F=m\mathbf a$，而质点的加速度是速度对时间的导数。

但流体中的速度是一个场：

$$\mathbf u=\mathbf u(\mathbf x,t).$$

我们需要区别两种观察方式：

- **欧拉描述**：固定空间位置 $\mathbf x$，观察那里的速度如何随时间改变。
- **拉格朗日描述**：跟随同一个流体质点，观察它在运动过程中经历的速度变化。

这不是说一定要更换参考系，而是观察位置是否随质点运动。

## 2.2 从加速度差商开始

设某个流体质点在时刻 $t$ 的位置为 $\mathbf X(t)=\mathbf x$，经过 $\Delta t$ 后位移为 $\Delta\mathbf x$。

那么它的加速度为：

$$
\mathbf a=
\lim_{\Delta t\to0}
\frac{\mathbf u(\mathbf x+\Delta\mathbf x,t+\Delta t)-\mathbf u(\mathbf x,t)}{\Delta t}.
$$

这里比较的是**同一个质点**在两个时刻的速度。按照此前看视频时使用的技巧，在分子中加减 $\mathbf u(\mathbf x,t+\Delta t)$：

$$
\begin{aligned}
\mathbf a=\lim_{\Delta t\to0}\Bigg[
&\frac{\mathbf u(\mathbf x,t+\Delta t)-\mathbf u(\mathbf x,t)}{\Delta t}\\
+&\frac{\mathbf u(\mathbf x+\Delta\mathbf x,t+\Delta t)-\mathbf u(\mathbf x,t+\Delta t)}{\Delta t}
\Bigg].
\end{aligned}
$$

这样就把时间变化和位置变化拆开了。

## 2.3 第一部分：局部加速度

第一项的空间位置没有改变，因此：

$$
\lim_{\Delta t\to0}
\frac{\mathbf u(\mathbf x,t+\Delta t)-\mathbf u(\mathbf x,t)}{\Delta t}
=\boxed{\mathbf u_t}.
$$

它反映的是固定地点的速度变化。

## 2.4 第二部分：对流加速度

以二维为例，$\mathbf x=(x,y)$，$\Delta\mathbf x=(\Delta x,\Delta y)$。

在固定时刻 $t+\Delta t$ 对空间变量进行一阶 Taylor 展开：

$$
\begin{aligned}
&\mathbf u(x+\Delta x,y+\Delta y,t+\Delta t)\\
={}&\mathbf u(x,y,t+\Delta t)
+\mathbf u_x\,\Delta x+\mathbf u_y\,\Delta y
+o(\|\Delta\mathbf x\|).
\end{aligned}
$$

把它代回第二项并除以 $\Delta t$：

$$
\mathbf u_x\frac{\Delta x}{\Delta t}
+\mathbf u_y\frac{\Delta y}{\Delta t}
+\frac{o(\|\Delta\mathbf x\|)}{\Delta t}.
$$

由于质点随速度场运动，$d\mathbf X/dt=\mathbf u(\mathbf X(t),t)$。因此：

$$
\frac{\Delta x}{\Delta t}\longrightarrow u,
\qquad
\frac{\Delta y}{\Delta t}\longrightarrow v.
$$

若速度场足够光滑、质点速度有界，则 $\|\Delta\mathbf x\|=O(\Delta t)$，余项除以 $\Delta t$ 仍趋于零。

所以第二项的极限为：

$$u\mathbf u_x+v\mathbf u_y.$$

用微分算子写就是：

$$\boxed{(\mathbf u\cdot\nabla)\mathbf u.}$$

## 2.5 物质导数与链式法则

把两部分合并：

$$
\boxed{
\frac{D\mathbf u}{Dt}=\mathbf u_t+(\mathbf u\cdot\nabla)\mathbf u.
}
$$

这里的大写 $D/Dt$ 叫作**物质导数**或**随体导数**。

如果把质点位置看成函数 $\mathbf X(t)$，也可以直接使用多元复合函数链式法则：

$$
\begin{aligned}
\frac{d}{dt}\mathbf u(\mathbf X(t),t)
&=\mathbf u_t+(D\mathbf u)\frac{d\mathbf X}{dt}\\
&=\mathbf u_t+(D\mathbf u)\mathbf u\\
&=\mathbf u_t+(\mathbf u\cdot\nabla)\mathbf u.
\end{aligned}
$$

原来 Burgers 和 NS 中的非线性对流项，不是人为凭空加进去的：它来自跟踪运动质点时的链式法则。

**理解检验**：即使 $\mathbf u_t=0$，随流体运动的质点也可能有加速度，因为它移动到不同位置时可能经历不同的速度。

## 2.6 NS 的受力结构与 Burgers 的简化

流体的动量方程遵循牛顿第二定律：质量密度乘以物质加速度，等于单位体积受力。

对不可压缩、常密度、常黏度的牛顿流体，压力力密度为 $-\nabla p$，黏性力密度可简化为 $\mu\Delta\mathbf u$，外力密度为 $\rho\mathbf b$：

$$
\rho\frac{D\mathbf u}{Dt}
=-\nabla p+\mu\Delta\mathbf u+\rho\mathbf b.
$$

应当注意：**牛顿第二定律确定受力平衡结构，但不能单独推出黏性项必然是拉普拉斯算子**。后者还需要牛顿流体的应力—应变率本构关系，并利用不可压缩、黏度为常数等条件。

Burgers 保留物质加速度与扩散的主要数学结构，建立简化模型：

$$
\boxed{\mathbf u_t+(\mathbf u\cdot\nabla)\mathbf u-\nu\Delta\mathbf u=\mathbf f.}
$$

它不是把一般不可压缩 NS 中的压力项删掉后就严格得到的同一个物理系统。

> **暂存问题：守恒形式**
>
> 一维 Burgers 也可以写成 $u_t+\partial_x(u^2/2-\nu u_x)=f$。它表达的是空间积分量的局部通量平衡。此前这一部分尚未完全理解，先保留为以后复习的入口；**理解守恒形式并不是下面推导标准 P1 有限元的必要前提**。

---

# 三、从强形式到弱形式

## 3.1 首先把初边值问题写完整

如果要真正求解 PDE，仅有一个方程是不够的，还必须给出区域、初值、边界与参数。

我们先考虑一维问题：

$$
\begin{cases}
 u_t+uu_x-\nu u_{xx}=f,&0<x<1,\ 0<t\le T,\\
 u(x,0)=u_0(x),&0\le x\le1,\\
 u(0,t)=u(1,t)=0,&0<t\le T.
\end{cases}
$$

我们暂时选择齐次 Dirichlet 条件，因为它让分部积分的边界项消失，便于先理解核心方法。初值也应与边界条件相容，例如 $u_0(0)=u_0(1)=0$。

## 3.2 为什么有限元要先做弱形式？

强形式中的扩散项 $u_{xx}$ 是二阶导数。如果我们的近似解在每个单元上是一条直线，二阶导数在单元内部为零，而且在单元交界处一阶导数可能跳跃。

因此不能简单地把“分片线性函数的二阶导数”直接代回强形式来求解。有限元的办法是：

1. 先乘上测试函数 $v$ 并在区域上积分；
2. 对扩散项做分部积分，把一个空间导数转移给测试函数；
3. 再使用连续的分片线性函数进行离散。

取 $v\in H_0^1(0,1)$，有：

$$
\int_0^1u_tv\,dx
+\int_0^1uu_xv\,dx
-\nu\int_0^1u_{xx}v\,dx
=\int_0^1fv\,dx.
$$

分部积分：

$$
-\nu\int_0^1u_{xx}v\,dx
=-\nu[u_xv]_0^1+\nu\int_0^1u_xv_x\,dx.
$$

因为 $v(0)=v(1)=0$，边界项为零。因此弱形式为：

$$
\boxed{
\int_0^1u_tv\,dx
+\int_0^1uu_xv\,dx
+\nu\int_0^1u_xv_x\,dx
=\int_0^1fv\,dx,
\quad\forall v\in H_0^1(0,1).
}
$$

这里的 $H_0^1(0,1)$ 表示具有平方可积的一阶弱导数、且边界迹为零的函数空间。现阶段只需理解：这样的函数不一定具有经典二阶导数，却足以使弱形式中的一阶导数积分有意义。

如果考虑严格的时间依赖弱解理论，还需规定 $u$ 和 $u_t$ 的时间函数空间；本文先集中于有限元计算结构，不在这里展开抽象适定性证明。

## 3.3 二维标量 Burgers 的弱形式

取二维区域 $\Omega\subset\mathbb R^2$，考虑：

$$
\begin{cases}
 u_t+u(u_x+u_y)-\nu\Delta u=f,&(x,y)\in\Omega,\ 0<t\le T,\\
 u(\mathbf x,0)=u_0(\mathbf x),\\
 u|_{\partial\Omega}=0.
\end{cases}
$$

测试函数取 $v\in H_0^1(\Omega)$。乘上 $v$ 并积分后，扩散项运用多维分部积分（Green 公式）：

$$
-\int_\Omega(\Delta u)v\,d\mathbf x
=\int_\Omega\nabla u\cdot\nabla v\,d\mathbf x
-\int_{\partial\Omega}\partial_nu\,v\,ds.
$$

由于 $v$ 在边界为零，得到：

$$
\boxed{
\begin{aligned}
\int_\Omega u_tv\,d\mathbf x
&+\int_\Omega u(u_x+u_y)v\,d\mathbf x\\
&+\nu\int_\Omega\nabla u\cdot\nabla v\,d\mathbf x
=\int_\Omega fv\,d\mathbf x.
\end{aligned}
}
$$

与一维比较，变化的是：积分区域由区间变成二维区域；$u_xv_x$ 变成 $\nabla u\cdot\nabla v$；对流项则按照我们选择的具体二维标量 Burgers 模型书写。

---

# 四、一维 P1 有限元离散

## 4.1 从未知函数变成未知系数

将区间划分成节点：

$$0=x_0<x_1<\cdots<x_N=1.$$

每两个相邻节点组成一个单元 $K_e=[x_e,x_{e+1}]$，长度 $h_e=x_{e+1}-x_e$。

我们选择 **P1 一次 Lagrange 元**：每个单元上的函数为一次多项式，整个区间上连续。

在一个单元 $K=[x_L,x_R]$，定义两个局部基函数：

$$
\varphi_L(x)=\frac{x_R-x}{h},\qquad
\varphi_R(x)=\frac{x-x_L}{h}.
$$

它们在各自的节点上为1，在另一个节点上为0。于是：

$$u_h(x,t)=U_L(t)\varphi_L(x)+U_R(t)\varphi_R(x).$$

全局上写成：

$$\boxed{u_h(x,t)=\sum_{j=1}^mU_j(t)\varphi_j(x).}$$

这里 $m$ 是施加齐次 Dirichlet 条件后保留的自由度数。固定网格时，$\varphi_j$ 不随时间改变，因此：

$$\partial_tu_h=\sum_{j=1}^m\dot U_j\varphi_j.$$

**为什么只需要把测试函数取成 $\varphi_1,\ldots,\varphi_m$？** 因为有限元测试空间中的任意函数都可由这些基函数线性组合出来，而弱形式对测试函数 $v$ 是线性的。只要对每一个基函数成立，就对所有测试函数成立。

## 4.2 质量矩阵从哪里来

在弱形式中取测试函数 $v_h=\varphi_i$，时间项为：

$$
\begin{aligned}
\int_0^1(\partial_tu_h)\varphi_i\,dx
&=\int_0^1\left(\sum_j\dot U_j\varphi_j\right)\varphi_i\,dx\\
&=\sum_j\dot U_j\underbrace{\int_0^1\varphi_j\varphi_i\,dx}_{M_{ij}}.
\end{aligned}
$$

所以定义质量矩阵：

$$\boxed{M_{ij}=\int_0^1\varphi_i\varphi_j\,dx.}$$

时间项就变成 $M\dot U$。

对单元 $K=[x_L,x_R]$，直接积分得到：

$$
\boxed{
M^K=\frac h6\begin{pmatrix}2&1\\1&2\end{pmatrix}.
}
$$

其中一个具体积分是：

$$\int_K\varphi_L^2\,dx=\frac h3,$$

而交叉项是：

$$\int_K\varphi_L\varphi_R\,dx=\frac h6.$$

## 4.3 刚度矩阵从哪里来

扩散项为：

$$\nu\int_0^1(u_h)_x(\varphi_i)_x\,dx
=\nu\sum_jU_j\int_0^1\varphi_j'\varphi_i'\,dx.$$

定义：

$$\boxed{K_{ij}=\int_0^1\varphi_i'\varphi_j'\,dx.}$$

于是扩散项变成 $\nu KU$。

在一个 P1 线段单元上：

$$\varphi_L'=-\frac1h,\qquad\varphi_R'=\frac1h.$$

所以：

$$
\boxed{
K^K=\frac1h\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
}
$$

**注意**：这里的 $K$ 是刚度矩阵，不要和表示单元的 $K$ 混淆；后者通常用上标 $M^K,K^K$ 表示“这个单元的贡献”。

## 4.4 非线性对流项怎样离散

我们需要计算：

$$C_i(U)=\int_0^1u_h(u_h)_x\varphi_i\,dx.$$

代入基函数展开：

$$
\begin{aligned}
C_i(U)
&=\int_0^1\left(\sum_jU_j\varphi_j\right)
                 \left(\sum_kU_k\varphi_k'\right)\varphi_i\,dx\\
&=\sum_{j,k}U_jU_k\int_0^1\varphi_j\varphi_k'\varphi_i\,dx.
\end{aligned}
$$

出现了 $U_jU_k$，所以它是关于未知系数的二次非线性函数。

在局部单元内：

$$u_h=U_L\varphi_L+U_R\varphi_R,$$

$$\boxed{(u_h)_x=\frac{U_R-U_L}{h}.}$$

这个导数在当前 P1 单元内是常数，因此可以从积分中提出去。

分别计算两个局部分量，得到：

$$
\boxed{
C^K(U)=\frac{U_R-U_L}{6}
\begin{pmatrix}2U_L+U_R\\U_L+2U_R\end{pmatrix}.
}
$$

这一步是整个非线性项离散的起点：**把导数换成 P1 插值函数的常导数后，剩余部分就由基函数积分决定**。它不是在另外做一遍有限差分，而是有限元插值函数求导的结果。

## 4.5 一维全局装配的最小例子

把 $[0,1]$ 分为三个相同单元，四个节点分别为 $0,1/3,2/3,1$。令 $h=1/3$，先不消去边界节点，装配得到：

$$
M_{\mathrm{full}}=\frac h6
\begin{pmatrix}
2&1&0&0\\
1&4&1&0\\
0&1&4&1\\
0&0&1&2
\end{pmatrix},
$$

$$
K_{\mathrm{full}}=\frac1h
\begin{pmatrix}
1&-1&0&0\\
-1&2&-1&0\\
0&-1&2&-1\\
0&0&-1&1
\end{pmatrix}.
$$

“装配”并不是把矩阵机械地排在对角线上，而是：**每个单元把自己的贡献加到对应全局节点的行和列；共享节点处贡献相加**。

由于零 Dirichlet 条件给出 $U_0=U_3=0$，实际内部自由度只剩 $U_1,U_2$，因此：

$$
\boxed{
M=\begin{pmatrix}2/9&1/18\\1/18&2/9\end{pmatrix},
\qquad
K=\begin{pmatrix}6&-3\\-3&6\end{pmatrix}.
}
$$

## 4.6 一维半离散系统

将时间项、扩散项、非线性项、源项合在一起：

$$
\boxed{M\dot U+\nu KU+C(U)=F(t),}
$$

其中 $F_i(t)=\int_0^1 f(x,t)\varphi_i(x)\,dx$。

它叫**空间半离散系统**：空间已经变成有限维矩阵，但时间仍然连续，所以本质上是一个有限维非线性常微分方程组。

---

# 五、二维三角形 P1 单元

这是本次笔记最需要补齐的数学环节。我们真正要回答的是：**一维可以用两个节点值的差除以 $h$，二维怎样计算 $u_{h,x}$、$u_{h,y}$？**

## 5.1 为什么二维 P1 单元可以用一个平面近似？

考虑真实标量函数 $u(x,y)$。若把 $z=u(x,y)$ 画出来，它一般是弯曲的曲面。

有限元并没有假设真实解就是平面，而是**主动选择一个有限维近似空间**。在每个三角形 $K$ 上，选择：

$$\boxed{P_1(K)=\operatorname{span}\{1,x,y\}.}$$

所以单元内近似函数为：

$$\boxed{u_h|_K=a+bx+cy.}$$

三个不共线的三角形顶点，加上它们对应的三个函数值，能够唯一确定这样的一个平面。

这和一维 P1 使用一条直线连接两个节点的思想完全相同。整个区域是许多小三角形，每个三角形拥有自己的近似平面；相邻三角形共享节点及公共边上的线性插值值，因此整体函数连续，但梯度通常会跨单元跳跃。

## 5.2 先看标准三角形

取：

$$P_0=(0,0),\qquad P_1=(1,0),\qquad P_2=(0,1).$$

三个形函数为：

$$
\boxed{
\lambda_0=1-x-y,\qquad\lambda_1=x,\qquad\lambda_2=y.
}
$$

这里使用 $\lambda_i$ 表示三角形的重心坐标形函数，与前面使用的 $\varphi_i$ 是同一种 P1 基函数，只是局部记号不同。

插值函数：

$$u_h=U_0\lambda_0+U_1\lambda_1+U_2\lambda_2.$$

代入得到：

$$u_h=U_0+(U_1-U_0)x+(U_2-U_0)y.$$

于是：

$$
\boxed{
\nabla u_h=
\begin{pmatrix}U_1-U_0\\U_2-U_0\end{pmatrix}.
}
$$

而各形函数的梯度是：

$$
\nabla\lambda_0=\begin{pmatrix}-1\\-1\end{pmatrix},\quad
\nabla\lambda_1=\begin{pmatrix}1\\0\end{pmatrix},\quad
\nabla\lambda_2=\begin{pmatrix}0\\1\end{pmatrix}.
$$

所以也可以写成：

$$\boxed{\nabla u_h=\sum_{j=0}^2U_j\nabla\lambda_j.}$$

**这是二维 P1 的核心性质**：每个 $\lambda_j$ 是一次函数，因此它的梯度是常向量；由它们线性组合而来的 $u_h$，在该单元上的梯度也是常向量。

如果改用 P2 二次元，函数可能包含 $x^2,xy,y^2$，梯度就通常不再是常向量。

## 5.3 任意三角形怎么办？

现实中的网格不可能都是单位直角三角形。设任意非退化三角形的三个顶点为：

$$P_0=(x_0,y_0),\quad P_1=(x_1,y_1),\quad P_2=(x_2,y_2).$$

单元内仍有：

$$u_h=a+bx+cy.$$

将三个节点值代入：

$$
\begin{cases}
U_0=a+bx_0+cy_0,\\
U_1=a+bx_1+cy_1,\\
U_2=a+bx_2+cy_2.
\end{cases}
$$

用后两个方程分别减去第一个：

$$
\begin{pmatrix}
x_1-x_0&y_1-y_0\\
x_2-x_0&y_2-y_0
\end{pmatrix}
\begin{pmatrix}b\\c\end{pmatrix}
=
\begin{pmatrix}U_1-U_0\\U_2-U_0\end{pmatrix}.
$$

因此：

$$
\boxed{
\nabla u_h=
\begin{pmatrix}
x_1-x_0&y_1-y_0\\
x_2-x_0&y_2-y_0
\end{pmatrix}^{-1}
\begin{pmatrix}U_1-U_0\\U_2-U_0\end{pmatrix}.
}
$$

只要三个顶点不共线，上述矩阵可逆。

## 5.4 参考单元与雅可比矩阵

程序中通常不会每遇到一个三角形就重新解一次 $a,b,c$，而是利用参考单元与物理单元之间的几何变换。

取参考三角形：

$$\widehat K=\{(\xi,\eta):\xi\ge0,\eta\ge0,\xi+\eta\le1\}.$$

定义映射：

$$
\begin{pmatrix}x\\y\end{pmatrix}
=
\begin{pmatrix}x_0\\y_0\end{pmatrix}
+J_K\begin{pmatrix}\xi\\\eta\end{pmatrix},
$$

其中：

$$
\boxed{
J_K=
\begin{pmatrix}
x_1-x_0&x_2-x_0\\
y_1-y_0&y_2-y_0
\end{pmatrix}.
}
$$

注意，$J_K$ 的**每一列**是一条从 $P_0$ 出发的边向量。它是上一节系数方程中矩阵的转置，因此前面的梯度公式等价于：

$$
\boxed{\nabla u_h=J_K^{-T}
\begin{pmatrix}U_1-U_0\\U_2-U_0\end{pmatrix}.}
$$

对形函数也有：

$$
\boxed{
\nabla\lambda_1=J_K^{-T}\begin{pmatrix}1\\0\end{pmatrix},\qquad
\nabla\lambda_2=J_K^{-T}\begin{pmatrix}0\\1\end{pmatrix},\qquad
\nabla\lambda_0=-\nabla\lambda_1-\nabla\lambda_2.
}
$$

出现逆转置的原因是**多元函数链式法则**。这一步未来在三维四面体中会原样出现。

同时，面积变换满足：

$$\boxed{|K|=\frac12|\det J_K|.}$$

## 5.5 一个一般三角形的手算例子

我们不直接停在抽象公式上。取：

$$P_0=(0,0),\quad P_1=(2,0),\quad P_2=(0,1),$$

节点值为：

$$U_0=1,\qquad U_1=5,\qquad U_2=4.$$

在这个三角形上：

$$\lambda_0=1-\frac x2-y,\qquad\lambda_1=\frac x2,\qquad\lambda_2=y.$$

所以：

$$
\begin{aligned}
u_h&=1\cdot\lambda_0+5\lambda_1+4\lambda_2\\
&=1+2x+3y.
\end{aligned}
$$

直接求导：

$$\boxed{u_{h,x}=2,\qquad u_{h,y}=3.}$$

这次梯度不是简单的 $(U_1-U_0,U_2-U_0)$，因为 $x$ 方向边长是2：

$$\frac{U_1-U_0}{2}=2,\qquad\frac{U_2-U_0}{1}=3.$$

这只是一个直角边恰好与坐标轴平行的例子；一般斜三角形要用上一节的 $J_K^{-T}$。

**本节小结**：二维 P1 单元中用平面近似真实曲面。因为平面函数的一阶偏导数是常数，所以 $\nabla u_h$ 可以在单元积分中提出去。这一点正是下一节计算非线性项的关键。

---

# 六、二维 Burgers 的局部矩阵与全局装配

## 6.1 先写清楚要离散的三种对象

对二维标量模型：

$$u_t+u(u_x+u_y)-\nu\Delta u=f,$$

弱形式中的三个空间对象为：

$$
M_{ij}=\int_\Omega\varphi_i\varphi_j\,d\mathbf x,
\qquad
K_{ij}=\int_\Omega\nabla\varphi_i\cdot\nabla\varphi_j\,d\mathbf x,
$$

$$
C_i(U)=\int_\Omega u_h(u_{h,x}+u_{h,y})\varphi_i\,d\mathbf x.
$$

二维 P1 三角形每个单元有三个局部形函数，故局部质量矩阵、刚度矩阵均为 $3\times3$，局部非线性项是三维向量。

## 6.2 局部质量矩阵

在任意三角形 $K$ 上：

$$M_{ij}^K=\int_K\lambda_i\lambda_j\,d\mathbf x.$$

P1 三角形上有一个标准积分公式：

$$
\int_K\lambda_i^2\,d\mathbf x=\frac{|K|}{6},\qquad
\int_K\lambda_i\lambda_j\,d\mathbf x=\frac{|K|}{12}\quad(i\ne j).
$$

因此：

$$
\boxed{
M^K=\frac{|K|}{12}
\begin{pmatrix}
2&1&1\\
1&2&1\\
1&1&2
\end{pmatrix}.
}
$$

为什么这么整齐？因为在参考三角形上，三个重心坐标的积分完全对称；几何大小只通过面积 $|K|$ 进入公式。

## 6.3 局部刚度矩阵

因为 $\nabla\lambda_i$ 在单元内是常向量：

$$
\begin{aligned}
K^K_{ij}
&=\int_K\nabla\lambda_i\cdot\nabla\lambda_j\,d\mathbf x\\
&=\boxed{|K|\nabla\lambda_i\cdot\nabla\lambda_j}.
\end{aligned}
$$

这样一来，二维刚度矩阵的计算也不需要对复杂函数做积分，只需要三个梯度向量之间的点积。

对于第5.5节的三角形，面积为 $|K|=1$，三个形函数梯度分别为：

$$
\nabla\lambda_0=(-1/2,-1)^T,\quad
\nabla\lambda_1=(1/2,0)^T,\quad
\nabla\lambda_2=(0,1)^T.
$$

所以：

$$
\boxed{
K^K=
\begin{pmatrix}
5/4&-1/4&-1\\
-1/4&1/4&0\\
-1&0&1
\end{pmatrix}.
}
$$

可以检查矩阵的每一行和都为零：这是因为 $\lambda_0+\lambda_1+\lambda_2=1$，所以三个梯度之和为零。**单元刚度矩阵本身存在常数零模；施加合适的 Dirichlet 边界后，整体刚度矩阵可以变成正定矩阵。**

## 6.4 非线性对流项：最关键的地方

现在真正计算：

$$C_i^K(U)=\int_Ku_h(u_{h,x}+u_{h,y})\lambda_i\,d\mathbf x.$$

定义：

$$q_K:=u_{h,x}+u_{h,y}.$$

因为 $u_h$ 是 P1 函数，$q_K$ 在单元内是常数（但依赖节点值 $U$，且可随时间变化），因此：

$$
C_i^K(U)=q_K\int_Ku_h\lambda_i\,d\mathbf x.
$$

又因为：

$$u_h=\sum_{j=0}^2U_j\lambda_j,$$

故：

$$
\begin{aligned}
C_i^K(U)
&=q_K\sum_{j=0}^2U_j\int_K\lambda_i\lambda_j\,d\mathbf x\\
&=q_K\sum_{j=0}^2M_{ij}^KU_j.
\end{aligned}
$$

于是：

$$\boxed{C^K(U)=q_KM^KU.}$$

这就是我们之前推导出的二维 P1 非线性向量公式。它能成立的关键条件是：**当前模型的对流方向为常向量 $(1,1)$，并且 P1 插值函数在每个仿射三角形上的梯度是常向量。**

为了把 $q_K$ 也写成矩阵运算，定义：

$$
\mathbf s=(1,1)^T,\qquad
 g_j=\mathbf s\cdot\nabla\lambda_j,
\qquad g=(g_0,g_1,g_2)^T.
$$

则：

$$q_K=\mathbf s\cdot\nabla u_h=\sum_{j=0}^2U_jg_j=g^TU.$$

最终得到：

$$
\boxed{C^K(U)=(g^TU)M^KU.}
$$

注意：它仍然是**二次非线性**。虽然外观看起来有矩阵 $M^K$，但是乘在前面的 $g^TU$ 也依赖未知节点向量 $U$。

## 6.5 使用一个具体三角形，把所有矩阵算完

继续使用第5.5节：

$$P_0=(0,0),\;P_1=(2,0),\;P_2=(0,1),\qquad U=(1,5,4)^T.$$

面积 $|K|=1$，所以：

$$
M^K=\frac1{12}
\begin{pmatrix}2&1&1\\1&2&1\\1&1&2\end{pmatrix}.
$$

已算得：

$$
\nabla u_h=(2,3)^T,\qquad q_K=2+3=5.
$$

先计算质量矩阵与节点向量的乘积：

$$
M^KU=\frac1{12}
\begin{pmatrix}11\\15\\14\end{pmatrix}.
$$

因此局部对流向量为：

$$
\boxed{
C^K(U)=\frac5{12}
\begin{pmatrix}11\\15\\14\end{pmatrix}
=
\begin{pmatrix}55/12\\25/4\\35/6\end{pmatrix}.
}
$$

到这里，一个三角形的局部 $M^K$、$K^K$ 和 $C^K(U)$ 都已经算出来了。

**这里算出来的 $U=(1,5,4)^T$ 只是任意例子，用于演示单元代数；还不是满足某个全局边界条件的 PDE 数值解。**

## 6.6 从一个三角形推广到整张网格

局部矩阵不是直接的全局系统。假设三角形 $K$ 的三个局部节点，在全局网格中的编号为：

$$I_K=(I_0,I_1,I_2).$$

那么局部矩阵的第 $i,j$ 个元素应累加到：

$$M_{I_i,I_j}\mathrel{+}=M^K_{ij},\qquad
K_{I_i,I_j}\mathrel{+}=K^K_{ij}.$$

局部对流向量也一样：

$$C_{I_i}(U)\mathrel{+}=C_i^K(U^K).$$

如果两个三角形有共同节点，则它们对该节点的贡献相加。这就是**全局装配**。

### 两个相邻三角形的手算装配

取单位正方形的四个顶点：

$$P_0=(0,0),\quad P_1=(1,0),\quad P_2=(1,1),\quad P_3=(0,1).$$

沿对角线 $P_0P_2$ 划分为：

$$K_1=(P_0,P_1,P_2),\qquad K_2=(P_0,P_2,P_3).$$

每个三角形面积都是 $1/2$，局部质量矩阵均为：

$$M^{K_1}=M^{K_2}=\frac1{24}
\begin{pmatrix}2&1&1\\1&2&1\\1&1&2\end{pmatrix}.$$

按照全局节点编号装配：

$$
\boxed{
M_{\mathrm{full}}=\frac1{24}
\begin{pmatrix}
4&1&2&1\\
1&2&1&0\\
2&1&4&1\\
1&0&1&2
\end{pmatrix}.
}
$$

例如全局节点 $0$ 同时属于两个单元，所以 $M_{00}$ 有两次局部贡献；节点 $0$ 与节点 $2$ 在两个单元中共同出现，因此 $M_{02}$ 也是两次贡献的和。

**容易忽略的细节**：如果整个正方形采用齐次 Dirichlet 边界条件，仅仅这四个角点全部位于边界，消去边界自由度后没有内部未知量。所以上面的两三角形例子只用于演示装配；真正求非平凡的零边界解，应使用包含内部节点的网格。

## 6.7 二维初始条件和边界条件怎样进入离散系统

若指定初值 $u_0(x,y)$，最简单的有限元初始化是节点插值：

$$\boxed{U_j^0=u_0(P_j).}$$

也可以采用 $L^2$ 投影，但那会先产生一个质量矩阵线性系统；第一个模型先用节点插值即可。

对于齐次 Dirichlet 边界，边界节点对应的系数在每个时间层都固定为零，通常只求内部节点的自由度。

如果以后考虑非齐次边界，就需要把边界已知值对内部方程的影响移到右端；不应只是“把边界行删掉”而不处理耦合贡献。

## 6.8 我们到底得到怎样的半离散方程？

当所有单元都完成装配，空间上得到：

$$
\boxed{M\dot U+\nu KU+C(U)=F(t).}
$$

与一维的形式完全相同。不同的是：二维的 $M,K$ 来自三角形，$C(U)$ 来自每个三角形上的 $q_KM^KU^K$，矩阵和向量的维数由全局自由度数决定。

到这里，**空间离散的理论链条已经闭合**：区域划分 $\to$ 形函数 $\to$ 单元梯度 $\to$ 局部积分 $\to$ 全局装配。

---

# 七、时间离散和非线性方程求解

## 7.1 为什么还需要时间离散？

半离散系统：

$$M\dot U+\nu KU+C(U)=F(t)$$

仍包含时间导数 $\dot U=dU/dt$。因此它是常微分方程组，不是已经求完的代数方程组。

取物理时间节点：

$$t_n=n\Delta t,\qquad U^n\approx U(t_n).$$

目标是已知 $U^n$，求下一时刻的 $U^{n+1}$。

## 7.2 后向 Euler 和全隐式方程

用后向 Euler 近似：

$$\dot U(t_{n+1})\approx\frac{U^{n+1}-U^n}{\Delta t}.$$

若所有项都取新时间层：

$$
M\frac{U^{n+1}-U^n}{\Delta t}
+\nu KU^{n+1}+C(U^{n+1})=F^{n+1}.
$$

整理为：

$$
\boxed{
(M+\Delta t\nu K)U^{n+1}
+\Delta t C(U^{n+1})
=MU^n+\Delta t F^{n+1}.
}
$$

麻烦在于 $C(U^{n+1})$：它仍然是关于新时间层未知系数的二次非线性函数，所以这不是普通的固定矩阵线性方程。

## 7.3 第一种策略：旧时间层显式对流 + 新时间层隐式扩散

最直接的做法是用旧解计算非线性项：

$$C(U^{n+1})\approx C(U^n).$$

于是：

$$
\boxed{
(M+\Delta t\nu K)U^{n+1}
=MU^n+\Delta t F^{n+1}-\Delta t C(U^n).
}
$$

现在左端矩阵完全已知，右端也由旧解、源项和网格确定，可以做一次线性求解：

$$AU^{n+1}=b.$$

这是一种对流显式、扩散隐式的 **IMEX（隐显混合）格式**，不是“所有项都采用显式 Euler”。

**为什么要先用它？** 因为我们能够把数学推导与一套可验证的固定网格求解流程直接对应起来；但其稳定性并非无条件保证，尤其是在对流占优势时需要关注时间步长和空间振荡。

## 7.4 第二种策略：两种不同的冻结方法

对二维标量非线性项：

$$u(u_x+u_y)=u(\mathbf s\cdot\nabla u),\qquad\mathbf s=(1,1)^T,$$

可以只固定其中一个因子，使表达式对下一步未知量线性。

### A. 冻结梯度因子

使用：

$$u^{n+1}(u_x^n+u_y^n).$$

对每个单元，定义：

$$q_K^n=g^TU^{K,n}.$$

于是它对应的局部矩阵为：

$$
\boxed{B_{\mathrm{grad}}^K(U^n)=(g^TU^{K,n})M^K.}
$$

下一层的对流贡献是 $B_{\mathrm{grad}}^K(U^n)U^{K,n+1}$。

### B. 冻结前面的对流系数

使用：

$$u^n(u_x^{n+1}+u_y^{n+1}).$$

当前单元上定义 $u_h^n=\sum_jU_j^{K,n}\lambda_j$，则：

$$
B_{\mathrm{adv},ij}^K(U^n)
=\int_Ku_h^n\,(\mathbf s\cdot\nabla\lambda_j)\lambda_i\,d\mathbf x.
$$

由于 $\mathbf s\cdot\nabla\lambda_j=g_j$ 为常数：

$$
\boxed{B_{\mathrm{adv}}^K(U^n)=(M^KU^{K,n})g^T.}
$$

两个矩阵不要混淆：

$$
\boxed{
B_{\mathrm{grad}}^K(W)=(g^TW)M^K,
\qquad
B_{\mathrm{adv}}^K(W)=(M^KW)g^T.
}
$$

它们在一般情况下不相等，因此两种线性化对应不同的离散方法，不能只笼统地说“用了半隐式”。

## 7.5 Picard 迭代到底在迭代什么？

之前的两种冻结方法可以只用旧时间层 $U^n$ 做一次求解。如果我们想真正解全隐式方程，也可以在**同一个时间层内部**反复更新冻结系数。

以冻结前面的对流系数为例：

$$
\left(\frac M{\Delta t}+\nu K+B_{\mathrm{adv}}(U^{(k)})\right)
U^{(k+1)}
=\frac M{\Delta t}U^n+F^{n+1}.
$$

其中 $U^{(0)}$ 通常取旧时间层的解 $U^n$。

这时要区别：

- $n$：**物理时间步编号**，与 $t_n$ 对应。
- $k$：**同一物理时间步内的非线性迭代编号**。

每推进一个物理时间步，可能需要多轮 Picard 迭代才能达到停止条件。

通常要同时观察迭代变化量和原始非线性方程的残差，而不仅仅看某个循环次数达到多少。

## 7.6 Newton 方法：对非线性残差做一阶线性化

把全隐式系统写成：

$$
\boxed{
R(U)=\frac M{\Delta t}(U-U^n)+\nu KU+C(U)-F^{n+1}.
}
$$

要求 $R(U)=0$。Newton 在第 $k$ 次迭代做一阶展开：

$$R(U^{(k)}+\delta U)\approx R(U^{(k)})+J_R(U^{(k)})\delta U.$$

求解：

$$
\boxed{J_R(U^{(k)})\delta U=-R(U^{(k)}),}
$$

再更新：

$$U^{(k+1)}=U^{(k)}+\delta U.$$

对于一维项 $uu_x$，线性化需要使用乘积法则：

$$\delta(uu_x)=(\delta u)u_x+u(\delta u)_x.$$

二维标量对流项 $u(\mathbf s\cdot\nabla u)$ 则有：

$$
\delta\bigl[u(\mathbf s\cdot\nabla u)\bigr]
=(\delta u)(\mathbf s\cdot\nabla u)
+u(\mathbf s\cdot\nabla\delta u).
$$

更具体地，对于第六章的三角形：

$$C^K(U)=(g^TU)M^KU.$$

应用乘积法则，局部对流 Jacobian 为：

$$
\boxed{
J_C^K(U)=(g^TU)M^K+(M^KU)g^T.
}
$$

于是整个残差的 Jacobian 是：

$$
J_R(U)=\frac M{\Delta t}+\nu K+J_C(U),
$$

其中 $J_C(U)$ 由所有单元的局部 $J_C^K(U)$ 装配而来。

这说明 Newton 并不是完全陌生的新东西：它依然是在求解矩阵线性系统，只不过每一步都需要更新残差和雅可比矩阵。

## 7.7 到底选择哪种方法？

| 方法 | 每个时间步计算什么 | 理论上要留意什么 |
|---|---|---|
| 显式对流 + 隐式扩散（IMEX） | 一次线性求解 | 时间步长限制、显式对流引起的稳定性问题 |
| 冻结梯度/冻结系数的一步线性化 | 一次线性求解 | 不同线性化不等价，要写明具体公式 |
| Picard 求全隐式方程 | 多轮线性求解 | 非线性迭代收敛性与停止条件 |
| Newton 求全隐式方程 | 多轮 Jacobian 线性求解 | 初始值、阻尼、残差及局部收敛 |

对于**第一个独立求解器的理论基线**，先理解并验证 IMEX 格式已经足够。Picard 和 Newton 可以作为第二阶段升级，但应清楚它们在数学上求解的对象。

---

# 八、怎样判断数值解是否可信

如果程序成功给出一张解图，并不代表有限元求解过程一定正确。还需要区分**线性代数求解精度**、**离散误差**以及**数值稳定性**。

## 8.1 代数残差：矩阵有没有解对？

如果某一步需要求解：

$$AU^{n+1}=b,$$

可计算：

$$r=AU^{n+1}-b.$$

当 $b\ne0$ 时，可以检查：

$$\frac{\|r\|_2}{\|b\|_2}.$$

如果是 Picard/Newton，则还需要检查全隐式系统的非线性残差 $R(U^{n+1})$。

这里要记住：**代数残差很小只说明对应离散方程组解得充分准确，并不能证明离散解接近 PDE 的真实解。**

## 8.2 制造解：如何得到一个知道正确答案的测试问题？

这一步非常适合我们当前的二维 Burgers 模型。

令 $\Omega=(0,1)^2$，人为指定：

$$
\boxed{u_{\mathrm{ex}}(x,y,t)=e^{-t}\sin(\pi x)\sin(\pi y).}
$$

它在正方形四条边上的值都为零，符合齐次 Dirichlet 条件。

我们要让它成为：

$$u_t+u(u_x+u_y)-\nu\Delta u=f$$

的精确解。那么只需要定义：

$$f=(u_{\mathrm{ex}})_t+u_{\mathrm{ex}}\bigl((u_{\mathrm{ex}})_x+(u_{\mathrm{ex}})_y\bigr)-\nu\Delta u_{\mathrm{ex}}.$$

逐项求导：

$$
(u_{\mathrm{ex}})_t=-u_{\mathrm{ex}},
\qquad
\Delta u_{\mathrm{ex}}=-2\pi^2u_{\mathrm{ex}},
$$

$$
(u_{\mathrm{ex}})_x=\pi e^{-t}\cos(\pi x)\sin(\pi y),
$$

$$
(u_{\mathrm{ex}})_y=\pi e^{-t}\sin(\pi x)\cos(\pi y).
$$

因此源项是：

$$
\boxed{
\begin{aligned}
f(x,y,t)={}&(2\nu\pi^2-1)e^{-t}\sin(\pi x)\sin(\pi y)\\
&+\pi e^{-2t}\sin(\pi x)\sin(\pi y)\\
&\qquad\cdot\bigl[\cos(\pi x)\sin(\pi y)+\sin(\pi x)\cos(\pi y)\bigr].
\end{aligned}
}
$$

取初始值：

$$u_0(x,y)=\sin(\pi x)\sin(\pi y),$$

我们的有限元程序就有了一个可以直接对照的“标准答案”。

这种先指定精确解、再反推源项的办法叫作**制造解法（Method of Manufactured Solutions）**。它不是从原始无源 Burgers 中随便找来的解析解，而是专门构造的可验证测试问题。

## 8.3 误差怎样定义？

如果有限元解为 $u_h$，最常用的两个空间误差是：

$$
\boxed{
\|u_h-u_{\mathrm{ex}}\|_{L^2(\Omega)}
=\left(\int_\Omega|u_h-u_{\mathrm{ex}}|^2\,d\mathbf x\right)^{1/2}.
}
$$

以及 $H^1$ 半范数误差：

$$
\boxed{
|u_h-u_{\mathrm{ex}}|_{H^1(\Omega)}
=\left(\int_\Omega|\nabla u_h-\nabla u_{\mathrm{ex}}|^2\,d\mathbf x\right)^{1/2}.
}
$$

直觉上，$L^2$ 误差主要衡量函数值整体有多接近；$H^1$ 半范数误差衡量空间梯度有多接近。

## 8.4 为什么要做网格收敛实验？

假设网格尺寸依次取：

$$h,\quad h/2,\quad h/4,\quad h/8.$$

在控制时间误差足够小的条件下，记录对应空间误差 $E(h)$。

如果误差近似满足：

$$E(h)\approx Ch^p,$$

那么相邻两组结果可估计：

$$
\boxed{p\approx\log_2\frac{E(h)}{E(h/2)}.}
$$

对于足够光滑的解、形状正则的网格、合适的有限元格式以及适当的稳定性假设，P1 有限元常见的空间精度是 $L^2$ 二阶、$H^1$ 一阶。后向 Euler 类型的时间离散通常为一阶。

但对非线性 Burgers 不能把这些结论视为无条件保证。需要区分空间误差和时间误差，必要时分别固定非常小的 $\Delta t$ 和非常细的 $h$ 来测试。

## 8.5 基础能量关系：为什么称黏性为耗散机制？

对于无源、齐次 Dirichlet 的**二维标量**模型：

$$u_t+u(u_x+u_y)-\nu\Delta u=0,$$

令 $\mathbf s=(1,1)^T$，两侧乘以 $u$ 并积分：

$$
\int_\Omega u_tu\,d\mathbf x
+\int_\Omega u^2(\mathbf s\cdot\nabla u)\,d\mathbf x
+\nu\int_\Omega|\nabla u|^2\,d\mathbf x=0.
$$

第一项：

$$\int_\Omega u_tu\,d\mathbf x
=\frac12\frac d{dt}\|u\|_{L^2(\Omega)}^2.$$

对于中间的对流项：

$$u^2(\mathbf s\cdot\nabla u)=\mathbf s\cdot\nabla\left(\frac{u^3}{3}\right).$$

由于 $\mathbf s$ 是常向量，且 $u|_{\partial\Omega}=0$，根据散度定理，这一项的区域积分为零。

于是：

$$
\boxed{
\frac12\frac d{dt}\|u\|_{L^2(\Omega)}^2
+\nu\|\nabla u\|_{L^2(\Omega)}^2=0.
}
$$

所以连续模型的平方积分能量不增加。

而对固定网格的标准 Galerkin 半离散系统，如果使用精确积分且满足对应零边界条件，取测试函数 $v_h=u_h$ 也可得到相应的半离散能量恒等式：

$$\frac12\frac d{dt}(U^TMU)+\nu U^TKU=0.$$

**但要小心**：在半离散层面成立，不代表任何时间推进格式都自动保持 $E^{n+1}\le E^n$。尤其对显式处理非线性的 IMEX 格式，是否具有离散能量耗散性质，还需要单独分析。

另外，这里的推导针对**二维标量 Burgers 的特定对流形式**；一般向量 Burgers 若未施加 $\nabla\cdot\mathbf u=0$，其对流项不一定给出相同的抵消关系，不能直接照抄。

## 8.6 还需要知道哪些稳定性概念？

这是后续实验应认识的基础，而不是当前必须完整证明的理论。

- **对流占优势**：当黏性 $\nu$ 很小、网格较粗时，标准 Galerkin 方法可能出现数值振荡。
- **单元 Péclet 数**：常用量级是 $Pe_K\sim \|\mathbf b\|h_K/(2\nu)$，衡量单元上的对流与扩散相对强弱；在当前标量模型中 $\mathbf b=(u,u)$。
- **时间步长与空间尺度**：含显式对流项时往往存在与对流速度和网格尺寸有关的时间步长限制；不能只因为扩散使用隐式法，就断言整个格式无条件稳定。
- **代数收敛与 PDE 收敛不同**：求解器残差变小、时间步之间变化变小、网格加密误差变小，代表不同的检验。

现阶段先知道这些问题在哪里，随后在实际实验中通过数据和图像再深入理解。

---

# 九、三维推广和后续学习

## 9.1 三维 P1 四面体的基本结构

一维 P1 线段需要2个局部节点，二维 P1 三角形需要3个，三维 P1 四面体需要4个。

在三维四面体内部：

$$\boxed{u_h(x,y,z)=a+bx+cy+dz.}$$

因此：

$$\boxed{\nabla u_h=(b,c,d)^T}$$

仍然是单元内的常向量。

对标准四面体顶点：

$$P_0=(0,0,0),\quad P_1=(1,0,0),\quad P_2=(0,1,0),\quad P_3=(0,0,1),$$

四个形函数为：

$$\lambda_0=1-x-y-z,\quad\lambda_1=x,\quad\lambda_2=y,\quad\lambda_3=z.$$

于是：

$$\nabla u_h=(U_1-U_0,U_2-U_0,U_3-U_0)^T.$$

对一般四面体，依然使用几何雅可比矩阵的逆转置计算各形函数梯度。

三维 P1 四面体质量矩阵为：

$$
\boxed{
M^K=\frac{|K|}{20}
\begin{pmatrix}
2&1&1&1\\
1&2&1&1\\
1&1&2&1\\
1&1&1&2
\end{pmatrix},
}
$$

其中 $|K|$ 表示四面体的体积。刚度矩阵仍然满足：

$$K_{ij}^K=|K|\nabla\lambda_i\cdot\nabla\lambda_j.$$

## 9.2 三维标量 Burgers 的非线性项

若选择一种三维标量推广：

$$u_t+u(u_x+u_y+u_z)-\nu\Delta u=f,$$

则令 $\mathbf s=(1,1,1)^T$，定义 $g_j=\mathbf s\cdot\nabla\lambda_j$，仍然有：

$$\boxed{C^K(U)=(g^TU)M^KU.}$$

这说明三维标量 Burgers 与二维标量 Burgers 在有限元的代数结构上非常相似。

## 9.3 向量 Burgers 不是简单换一个更大的标量矩阵

对于二维或三维向量 Burgers，未知量本身有多个速度分量。例如二维：

$$\mathbf u_h=(u_h,v_h)^T.$$

对流项是：

$$
(\mathbf u_h\cdot\nabla)\mathbf u_h
=\begin{pmatrix}
 u_hu_{h,x}+v_hu_{h,y}\\
 u_hv_{h,x}+v_hv_{h,y}
\end{pmatrix}.
$$

因此必须在每个速度分量的测试方程中分别组装对流贡献，得到耦合的块矩阵或块非线性向量，而不是直接使用标量模型中 $u_h(u_{h,x}+u_{h,y})$ 的公式。

这部分暂时不作为第一个固定网格原型的必要内容。等二维标量求解器通过误差验证，再继续学习向量 Burgers 和三维问题会更自然。

---

# 附录

## A. 公式速查

| 对象 | 一维 P1 线段 | 二维 P1 三角形 | 三维 P1 四面体 |
|---|---|---|---|
| 单元局部节点数 | 2 | 3 | 4 |
| 近似函数 | $a+bx$ | $a+bx+cy$ | $a+bx+cy+dz$ |
| 单元梯度 | 常数 $b$ | 常向量 $(b,c)$ | 常向量 $(b,c,d)$ |
| 局部质量矩阵 | $\dfrac h6\begin{psmallmatrix}2&1\\1&2\end{psmallmatrix}$ | $\dfrac{|K|}{12}(I+\mathbf1\mathbf1^T)$ | $\dfrac{|K|}{20}(I+\mathbf1\mathbf1^T)$ |
| 局部刚度 | $\int_K\varphi_i'\varphi_j'\,dx$ | $|K|\nabla\lambda_i\cdot\nabla\lambda_j$ | $|K|\nabla\lambda_i\cdot\nabla\lambda_j$ |

这里 $I+\mathbf1\mathbf1^T$ 的对角线为2，其余元素为1；表格中的 $I,\mathbf1$ 按该单元的局部节点数确定维度。

固定网格下的总半离散系统：

$$\boxed{M\dot U+\nu KU+C(U)=F(t).}$$

二维标量 Burgers 的局部非线性项：

$$\boxed{C^K(U)=(g^TU)M^KU.}$$

对流显式、扩散隐式的时间格式：

$$\boxed{(M+\Delta t\nu K)U^{n+1}=MU^n+\Delta tF^{n+1}-\Delta tC(U^n).}$$

## B. 概念辨析

1. **强形式与弱形式**：前者在合适条件下逐点满足 PDE；后者通过测试函数积分表达 PDE，在较弱的正则性要求下仍可有意义。
2. **有限元与有限差分**：一维 P1 中出现节点差除以 $h$，是对线性插值函数精确求导的结果，不能因此把整体方法看作有限差分。
3. **局部矩阵与全局矩阵**：局部矩阵来自单个单元积分；全局矩阵通过单元到全局编号累加装配。
4. **空间离散与时间离散**：前者得到非线性 ODE 系统，后者把每个时间层转化为代数方程。
5. **非线性向量与线性化矩阵**：$C(U)$ 是非线性向量；$B(W)U$ 只有在 $W$ 已固定时才是关于 $U$ 的线性运算。
6. **三种“收敛”**：线性/非线性代数迭代的收敛、时间积分的数值稳定、网格加密后接近真实解的收敛，是不同的事情。

## C. 自己可以尝试的四道题

**练习1：一维局部矩阵**

取 $K=[0,1/2]$，手算 P1 单元质量矩阵和刚度矩阵，并写明为什么它们分别随 $h$ 与 $1/h$ 缩放。

**练习2：二维梯度**

取 $P_0=(0,0)$、$P_1=(2,0)$、$P_2=(0,1)$，节点值为 $(1,5,4)$。不看前文，从 $u_h=a+bx+cy$ 出发独立求 $u_{h,x},u_{h,y}$。

**练习3：非线性向量**

利用练习2的节点值，写出 $g$，计算 $g^TU$，然后再计算 $C^K(U)$。思考：为什么此时 $q_K$ 可以提出积分，而 $u_h$ 不可以？

**练习4：非线性与时间离散**

比较下面三个表达式：

$$u^n(u_x^n+u_y^n),$$

$$u^{n+1}(u_x^n+u_y^n),$$

$$u^n(u_x^{n+1}+u_y^{n+1}).$$

在每一个表达式中，指出哪些量已知、哪些量未知；判断它在固定 $U^n$ 后是否对 $U^{n+1}$ 线性。

## D. 数学理论验收清单（先于程序实现）

- [ ] 我能说明我们求解的**究竟是一维、二维标量还是二维向量 Burgers**。
- [ ] 我能写出完整初边值问题，而不是只有一个 PDE。
- [ ] 我能解释物质导数和非线性对流项的来源。
- [ ] 我能独立推导 Burgers 的弱形式，说明为何要对扩散项分部积分。
- [ ] 我能从一个三角形的顶点坐标推导 P1 形函数和梯度。
- [ ] 我能手算一个任意三角形的 $M^K,K^K,C^K(U)$。
- [ ] 我能解释局部矩阵如何装配成全局矩阵。
- [ ] 我能推导 IMEX 时间格式，并清楚区分 Picard 与 Newton。
- [ ] 我能构造制造解，说明怎样计算 $L^2/H^1$ 误差。
- [ ] 我知道什么是代数残差、数值稳定性和网格收敛，不会混为一谈。

## E. 仍可在后续学习中慢慢补充的内容

这些内容有意义，但不需要成为当前固定网格 P1 原型的先修门槛：

- 一维 Burgers 的守恒形式、通量和激波；
- 非线性 PDE 的严格存在唯一性与正则性理论；
- 高阶有限元 P2/P3、数值求积误差、复杂网格和高维实现；
- 对流占优势时的 SUPG、迎风格式与稳定化理论；
- 二维及三维**向量** Burgers 的耦合块系统；
- NS 的压力—速度耦合，以及 AC/CH 等其他非线性 PDE；
- 变分移动网格、网格随时间变化时的额外几何项。

---

**阶段小结**

现在真正需要掌握的不是更多名词，而是能够顺畅说出：

> 我先写出初边值问题，把 PDE 乘上测试函数并分部积分；再选用三角形 P1 基函数，把未知函数转为节点系数；每个单元计算质量矩阵、刚度矩阵和非线性对流向量；装配得到 $M\dot U+\nu KU+C(U)=F$；选定时间格式后得到线性或非线性代数方程；最后用制造解和网格加密检验结果是否可信。

如果这一整条链能够独立推导和解释，那么对于**二维标量 Burgers 固定网格 P1 有限元求解**，数学理论上的第一阶段就比较完整了。
