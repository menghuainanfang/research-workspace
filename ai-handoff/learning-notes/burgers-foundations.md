# Burgers 方程学习笔记

# 一、Burgers 方程初印象

## 1\.1 一维黏性 Burgers 方程

$\displaystyle \boxed{\frac{\partial u}{\partial t}+u\frac{\partial u}{\partial x}=\nu\frac{\partial^2u}{\partial x^2}+f}$

其中：

- $u=u(x,t)$：未知标量函数，可以解释为一维速度。

- $\nu>0$：黏性系数，量纲为 $\mathrm{L}^2/\mathrm T$。

- $f=f(x,t)$：源项；按速度模型解释时具有加速度量纲。

- $u_t$：局部时间变化率。

- $uu_x$：非线性自对流项。

- $\nu u_{xx}$：黏性扩散项。

方程中的非线性来自 $uu_x$

## 1\.2 二维标量 Burgers 方程

现在考虑：

$\displaystyle u=u(x,y,t)\in\mathbb R.$

方程可写成：

$\displaystyle \boxed{u_t+u(u_x+u_y)-\nu\Delta u=f}$

在这里我曾经直接把导数推广到梯度，但不能直接将一维 Burgers 方程中的 $uu_x$ 替换为 $u\nabla u$。

因为：

$\displaystyle \begin{pmatrix}uu_x\\uu_y\end{pmatrix}$

是向量，而 $u_t$、$\Delta u$ 是标量。

有一种正确写法是引入对流速度：

$\displaystyle \mathbf b=(u,u)^T.$

于是：

$\displaystyle \mathbf b\cdot\nabla u=uu_x+uu_y.$

最终得到：

$\displaystyle \boxed{u_t+\mathbf b\cdot\nabla u-\nu\Delta u=f,\qquad\mathbf b=(u,u)^T.}$

## 1\.3 二维向量 Burgers 方程

如果未知函数本身就是二维向量：

$\displaystyle \mathbf u(x,y,t)=\begin{pmatrix}u(x,y,t)\\v(x,y,t)\end{pmatrix},$

那么可以得到二维耦合 Burgers 方程：

$\displaystyle \boxed{\mathbf u_t+(\mathbf u\cdot\nabla)\mathbf u-\nu\Delta\mathbf u=\mathbf f.}$

这里最重要的是对流项：

$\displaystyle (\mathbf u\cdot\nabla)\mathbf u.$

首先：

$\displaystyle \mathbf u\cdot\nabla=u\frac{\partial}{\partial x}+v\frac{\partial}{\partial y}.$

这是一个微分算子，让它作用于向量场本身：

$\displaystyle \begin{pmatrix}uu_x+vu_y\\uv_x+vv_y\end{pmatrix}.$

于是二维向量方程等价于：

$\displaystyle \boxed{\begin{cases}u_t+uu_x+vu_y-\nu(u_{xx}+u_{yy})=f_1,\\v_t+uv_x+vv_y-\nu(v_{xx}+v_{yy})=f_2.\end{cases}}$

两条方程之间存在耦合：第一条方程中包含 $v$，第二条方程中包含 $u$。

这与只有一个未知标量函数的二维标量 Burgers 不同。

## 1\.4 三维及一般 n 维向量形式

三维速度场为：

$\displaystyle \mathbf u=(u,v,w)^T.$

其自对流算子为：

$\displaystyle u\partial_x+v\partial_y+w\partial_z.$

因此：

$\displaystyle \begin{pmatrix}uu_x+vu_y+wu_z\\uv_x+vv_y+wv_z\\uw_x+vw_y+ww_z\end{pmatrix}.$

三维 Burgers 写作：

$\displaystyle \boxed{\mathbf u_t+(\mathbf u\cdot\nabla)\mathbf u-\nu\Delta\mathbf u=\mathbf f.}$

其对流项还可以写为：

$\displaystyle \boxed{(\mathbf u\cdot\nabla)\mathbf u=(D\mathbf u)\mathbf u.}$

这是雅可比矩阵与速度向量相乘。

## 1\.5 与 Navier–Stokes 方程的关系

对于密度为常数的不可压缩牛顿流体，假设动力黏度 $\mu$ 为常数，Navier–Stokes 方程为：

$\displaystyle \boxed{\begin{cases}\rho\left[\mathbf u_t+(\mathbf u\cdot\nabla)\mathbf u\right]=-\nabla p+\mu\Delta\mathbf u+\rho\mathbf b,\\\nabla\cdot\mathbf u=0.\end{cases}}$

其中：

- $\rho$：流体密度。

- $p$：压力。

- $\mu$：动力黏度。

- $\mathbf b$：单位质量所受的外力。

- $\mathbf u$：流体速度场。

令：

$\displaystyle \nu=\frac{\mu}{\rho},\qquad\pi=\frac p\rho,$

方程可以化为：

$\displaystyle \boxed{\begin{cases}\mathbf u_t+(\mathbf u\cdot\nabla)\mathbf u+\nabla\pi-\nu\Delta\mathbf u=\mathbf b,\\\nabla\cdot\mathbf u=0.\end{cases}}$

与向量 Burgers 对比：

$\displaystyle \text{Burgers:}\quad\mathbf u_t+(\mathbf u\cdot\nabla)\mathbf u-\nu\Delta\mathbf u=\mathbf f.$

两者具有相同形式的非线性自对流项和黏性扩散项。

需要注意的**一维 Burgers 并不等于一维不可压缩 NS。**

因为对于一维不可压缩速度场：

$\displaystyle \nabla\cdot\mathbf u=u_x=0,$

即速度在空间上必须保持常数，但是一维 Burgers 允许 $u_x\neq0$。

---

# 二、物理推导与守恒形式

## 2\.1 流体质点与加速度的描述

牛顿第二定律为：

$\displaystyle \mathbf F=m\mathbf a.$

对于一个质点，加速度是速度对时间的导数：

$\displaystyle \mathbf a=\frac{d\mathbf v}{dt}.$

但对于流体，速度并非只依赖时间，而是依赖空间与时间：

$\displaystyle \mathbf u=\mathbf u(\mathbf x,t).$

这意味着两个不同的观察过程：

**欧拉描述：** 固定某个空间位置x，观察流速随时间变化。

**拉格朗日描述：** 跟随某个流体质点，观察该质点经历的流速变化，即同时受x，t影响。

我们希望求出的加速度属于第二种情形。

假设某个流体质点在时刻 $t$ 的位置为：

$\displaystyle \mathbf X(t)=\mathbf x.$

经过短暂时间 $\Delta t$，它的位置变为：

$\displaystyle \mathbf X(t+\Delta t)=\mathbf x+\Delta\mathbf x.$

因此质点的加速度为：

$\displaystyle \mathbf a=\lim_{\Delta t\to0}\frac{\mathbf u(\mathbf x+\Delta\mathbf x,t+\Delta t)-\mathbf u(\mathbf x,t)}{\Delta t}.$

为了分别处理时间变化和空间变化，在分子中加减同一个量：

$\displaystyle \mathbf u(\mathbf x,t+\Delta t).$

于是：

$\displaystyle \begin{aligned}\mathbf a=\lim_{\Delta t\to0}\Bigg[&\frac{\mathbf u(\mathbf x,t+\Delta t)-\mathbf u(\mathbf x,t)}{\Delta t}\\+&\frac{\mathbf u(\mathbf x+\Delta\mathbf x,t+\Delta t)-\mathbf u(\mathbf x,t+\Delta t)}{\Delta t}\Bigg].\end{aligned}$

这样便将加速度分解为两部分。

## 2\.2 局部加速度

首先考察：

$\displaystyle \lim_{\Delta t\to0}\frac{\mathbf u(\mathbf x,t+\Delta t)-\mathbf u(\mathbf x,t)}{\Delta t}.$

由于空间位置 $\mathbf x$ 固定，只有时间发生变化，因此按照偏导数定义：

$\displaystyle \boxed{\lim_{\Delta t\to0}\frac{\mathbf u(\mathbf x,t+\Delta t)-\mathbf u(\mathbf x,t)}{\Delta t}=\frac{\partial\mathbf u}{\partial t}.}$

称其为局部加速度。

## 2\.3 对流加速度

接下来考察：

$\displaystyle \frac{\mathbf u(\mathbf x+\Delta\mathbf x,t+\Delta t)-\mathbf u(\mathbf x,t+\Delta t)}{\Delta t}.$

为了展开它，先考虑二维空间：

$\displaystyle \mathbf x=(x,y),\qquad\Delta\mathbf x=(\Delta x,\Delta y).$

由于两个速度函数的时间相同，可以在空间变量上进行多元 Taylor 展开：

$\displaystyle \begin{aligned}&\mathbf u(x+\Delta x,y+\Delta y,t+\Delta t)\\={}&\mathbf u(x,y,t+\Delta t)+\frac{\partial\mathbf u}{\partial x}\Delta x+\frac{\partial\mathbf u}{\partial y}\Delta y\\&\quad+o\left(\sqrt{(\Delta x)^2+(\Delta y)^2}\right).\end{aligned}$

假设速度场足够光滑。

将这一展开代入原来的差商，得到：

$\displaystyle \begin{aligned}&\frac{\mathbf u(\mathbf x+\Delta\mathbf x,t+\Delta t)-\mathbf u(\mathbf x,t+\Delta t)}{\Delta t}\\={}&\frac{\partial\mathbf u}{\partial x}\frac{\Delta x}{\Delta t}+\frac{\partial\mathbf u}{\partial y}\frac{\Delta y}{\Delta t}+\frac{o(|\Delta\mathbf x|)}{\Delta t}.\end{aligned}$

由于我们跟踪的是随流体运动的质点，其运动方程为：

$\displaystyle \frac{d\mathbf X}{dt}=\mathbf u(\mathbf X(t),t).$

因此：

$\displaystyle \lim_{\Delta t\to0}\frac{\Delta x}{\Delta t}=u,\qquad\lim_{\Delta t\to0}\frac{\Delta y}{\Delta t}=v.$

同时，由于位移是 $O(\Delta t)$，Taylor 展开余项除以 $\Delta t$ 后趋于零。

所以第二部分的极限为：

$\displaystyle u\frac{\partial\mathbf u}{\partial x}+v\frac{\partial\mathbf u}{\partial y}.$

根据：

$\displaystyle \mathbf u\cdot\nabla=u\partial_x+v\partial_y,$

可以写成：

$\displaystyle \boxed{(\mathbf u\cdot\nabla)\mathbf u.}$

这就是对流加速度。





# 三、有限元空间离散

## 3\.1 边界条件与弱形式

考虑需要求解的一维 Burgers 方程：

$\displaystyle u_t+uu_x-\nu u_{xx}=f,\quad x\in(0,1).$

取齐次 Dirichlet 边界条件：

$\displaystyle u(0,t)=u(1,t)=0.$

选取测试函数：

$\displaystyle v\in H_0^1(0,1).$

方程乘以 $v$，然后在区域上积分：

$\displaystyle \int_0^1u_tv,dx+\int_0^1uu_xv,dx-\nu\int_0^1u_{xx}v,dx=\int_0^1fv,dx.$

对扩散项使用分部积分：

$\displaystyle -\nu\int_0^1u_{xx}v\,dx=-\nu[u_xv]_0^1+\nu\int_0^1u_xv_x\,dx.$

由于：

$\displaystyle v(0)=v(1)=0,$

边界项消失。

因此得到弱形式：

$\displaystyle \boxed{\int_0^1u_tv,dx+\int_0^1uu_xv,dx+\nu\int_0^1u_xv_x,dx=\int_0^1fv,dx.}$

## 3\.2 有限元展开与半离散系统

令：

$\displaystyle u_h(x,t)=\sum_{j=1}^{N}U_j(t)\varphi_j(x),$

其中 $\varphi_j$ 是有限元基函数，$U_j(t)$ 是未知系数。

将其代入弱形式并取测试函数 $v=\varphi_i$，得到：

$\displaystyle \boxed{M\dot U+\nu KU+C(U)=F.}$

这里：

$\displaystyle M_{ij}=\int_0^1\varphi_j\varphi_i,dx$

是质量矩阵，

$\displaystyle K_{ij}=\int_0^1\varphi_j'\varphi_i',dx$

是刚度矩阵，

$\displaystyle C_i(U)=\int_0^1u_h(u_h)_x\varphi_i,dx$

是非线性对流向量。

## 3\.3 质量矩阵的推导

我们先看弱形式的第一项：

$\displaystyle \int_0^1(u_h)_tv_h\,dx.$

Galerkin 方法选取测试函数：

$\displaystyle v_h=\varphi_i.$

将有限元展开代入：

$\displaystyle \begin{aligned} \int_0^1(u_h)_t\varphi_i\,dx &=\int_0^1 \left(\sum_{j=1}^m\dot U_j\varphi_j\right) \varphi_i\,dx\\ &=\sum_{j=1}^m\dot U_j \underbrace{\int_0^1\varphi_j\varphi_i\,dx}_{M_{ij}}. \end{aligned}$

于是定义：

$\displaystyle \boxed{ M_{ij}=\int_0^1\varphi_i\varphi_j\,dx. }$

把 $i=1,\ldots,m$ 的方程排列起来，就得到：

$\displaystyle \boxed{M\dot U}.$

所以质量矩阵 $M$ 不是凭空定义的。

## 3\.4 刚度矩阵的推导

现在看扩散项：

$\displaystyle \nu\int_0^1(u_h)_x(v_h)_x\,dx.$

依然取：

$\displaystyle v_h=\varphi_i.$

因为：

$\displaystyle (u_h)_x=\sum_jU_j\varphi_j',$

所以：

$\displaystyle \begin{aligned} \nu\int_0^1(u_h)_x\varphi_i'\,dx &=\nu\sum_jU_j \int_0^1\varphi_j'\varphi_i'\,dx. \end{aligned}$

定义：

$\displaystyle \boxed{ K_{ij}=\int_0^1\varphi_i'\varphi_j'\,dx. }$

便得到：

$\displaystyle \boxed{\nu KU}.$

这里 $K$ 就是刚度矩阵。

## 3\.5 非线性对流向量的推导

现在终于来到与线性热方程不同的地方。

对流项为：

$\displaystyle \int_0^1u_h(u_h)_xv_h\,dx.$

同样选取：

$\displaystyle v_h=\varphi_i.$

由于：

$\displaystyle u_h=\sum_jU_j\varphi_j,$

$\displaystyle (u_h)_x=\sum_kU_k\varphi_k',$

因此：

$\displaystyle \begin{aligned} &\int_0^1u_h(u_h)_x\varphi_i\,dx\\ &=\int_0^1 \left(\sum_jU_j\varphi_j\right) \left(\sum_kU_k\varphi_k'\right) \varphi_i\,dx\\ &=\sum_{j,k}U_jU_k \int_0^1\varphi_j\varphi_k'\varphi_i\,dx. \end{aligned}$

注意这里出现了：

$\displaystyle \boxed{U_jU_k}.$

这就是我们不能把整个方程当成一个普通线性系统来求解的原因。

为了描述这部分，定义非线性向量：

$\displaystyle \boxed{ C_i(U)=\int_0^1u_h(u_h)_x\varphi_i\,dx. }$

于是对流项写作：

$\displaystyle \boxed{C(U)}.$

为什么这里是向量而不是矩阵？

因为对每个测试函数 $\varphi_i$，我们都会得到一个关于所有未知系数的表达式 $C_i(U)$。

这些表达式排列在一起就是一个向量。

## 3\.6 一维 P1 单元的局部对流向量

在一个单元内：

$\displaystyle u_h=U_L\varphi_L+U_R\varphi_R.$

它的一阶导数为：

$\displaystyle (u_h)_x=\frac{U_R-U_L}{h}.$

我们先计算左节点对应的对流分量：

$\displaystyle C_L^K(U) =\int_Ku_h(u_h)_x\varphi_Ldx.$

代入：

$\displaystyle C_L^K(U) =\frac{U_R-U_L}{h} \int_K(U_L\varphi_L+U_R\varphi_R)\varphi_Ldx.$

展开：

$\displaystyle C_L^K(U) =\frac{U_R-U_L}{h} \left[ U_L\int_K\varphi_L^2dx +U_R\int_K\varphi_R\varphi_Ldx \right].$

刚才已经算过这些积分：

$\displaystyle \int_K\varphi_L^2dx=\frac h3, \qquad \int_K\varphi_R\varphi_Ldx=\frac h6.$

因此：

$\displaystyle \boxed{ C_L^K(U)= \frac{U_R-U_L}{6}(2U_L+U_R). }$

同理，右节点对应：

$\displaystyle \boxed{ C_R^K(U)= \frac{U_R-U_L}{6}(U_L+2U_R). }$

合并得到：

$\displaystyle \boxed{ C^K(U)= \frac{U_R-U_L}{6} \begin{pmatrix} 2U_L+U_R\\ U_L+2U_R \end{pmatrix}. }$

可以发现，这个向量包含二次非线性。

也就是说，我们把ux那一项变成了由节点和步长表示的常数，之后就是一个向量形式的，和节点相关的量

## 3\.7 推广到二维标量 Burgers 方程弱形式

如果更高维的方程，我们又该如何求解非线性项呢？

好消息是，从一维推广到二维时，有限元的总体框架几乎不需要改变。

真正改变的是基函数、积分区域和梯度计算。

考虑二维标量 Burgers：

$\displaystyle u_t+u(u_x+u_y)-\nu\Delta u=f.$

它的弱形式为：

$\displaystyle \boxed{ \begin{aligned} \int_\Omega u_tv\,d\mathbf x &+\int_\Omega u(u_x+u_y)v\,d\mathbf x\\ &+\nu\int_\Omega\nabla u\cdot\nabla v\,d\mathbf x\\ &=\int_\Omega fv\,d\mathbf x, \end{aligned} }$

这里取齐次 Dirichlet 边界条件，以便暂时不讨论非零边界积分。

对应的三类离散对象变成：

$\displaystyle \boxed{ M_{ij}=\int_\Omega\varphi_i\varphi_j\,d\mathbf x }$

$\displaystyle \boxed{ K_{ij}=\int_\Omega\nabla\varphi_i\cdot\nabla\varphi_j\,d\mathbf x }$

$\displaystyle \boxed{ C_i(U)=\int_\Omega u_h \left( \frac{\partial u_h}{\partial x} +\frac{\partial u_h}{\partial y} \right)\varphi_i\,d\mathbf x. }$

可以看到：

- 一维的普通导数 $\varphi_i'$ 变成二维梯度 $\nabla\varphi_i$。

- 一维区间积分变成二维区域积分。

- 一维 P1 单元有两个局部节点，二维 P1 三角形单元有三个局部节点。

- 二维的局部质量、刚度矩阵因此都是 $3\times3$。

一维 P1 单元中，我们使用

$\displaystyle u_h'=\frac{U_1-U_0}{h}.$

那么二维三角形和三维四面体中，没有单独一个长度 $h$，究竟应该怎么求导？

核心答案是：

- 一维 P1 单元：由两个节点的值计算一个导数。

- 二维 P1 三角形：由三个节点的值计算一个二维梯度。

- 三维 P1 四面体：由四个节点的值计算一个三维梯度。

P1 有限元意味着：在这个三角形内部，近似函数是一次多项式：

$\displaystyle \boxed{u_h(x,y)=a+bx+cy}.$

因此：

$\displaystyle \boxed{u_{h,x}=b,\qquad u_{h,y}=c}.$

换句话说，我们只需要求出 $b,c$，就知道整个三角形内的梯度了。

假设节点的函数值分别为：

$\displaystyle u_h(A)=U_A,\quad u_h(B)=U_B,\quad u_h(C)=U_C.$

把三个节点的坐标代入：

在 $A=(0,0)$：

$\displaystyle a=U_A.$

在 $B=(1,0)$：

$\displaystyle a+b=U_B.$

在 $C=(0,1)$：

$\displaystyle a+c=U_C.$

所以：

$\displaystyle a=U_A,\qquad b=U_B-U_A,\qquad c=U_C-U_A.$

得到：

$\displaystyle \boxed{ u_h(x,y)=U_A+(U_B-U_A)x+(U_C-U_A)y. }$

现在求梯度：

$\displaystyle \boxed{ \nabla u_h= \begin{pmatrix} U_B-U_A\\ U_C-U_A \end{pmatrix}. }$



如果考虑二维标量 Burgers：

$\displaystyle u_t+u(u_x+u_y)-\nu\Delta u=f.$

它的非线性项为：

$\displaystyle u(u_x+u_y).$

我们已经知道如何展开：

$\displaystyle u_h=\sum_{j=1}^{3}U_j\varphi_j.$

以及：

$\displaystyle u_{h,x}+u_{h,y} =\sum_{j=1}^{3}U_j \left(\varphi_{j,x}+\varphi_{j,y}\right).$

由于 P1 形函数的梯度在单元内是常量，所以：

$\displaystyle \boxed{ q_K:=u_{h,x}+u_{h,y} }$

在整个单元 $K$ 内也是常量。

对刚才的单位直角三角形：

$\displaystyle q_K=(U_B-U_A)+(U_C-U_A).$

因此：

$\displaystyle \boxed{ q_K=U_B+U_C-2U_A. }$

这里的 $q_K$ 是当前单元内的对流导数系数，不是整个区域上都相同的常数。



非线性对流向量的第 $i$ 个局部分量为：

$\displaystyle C_i^K(U)=\int_Ku_h(u_{h,x}+u_{h,y})\varphi_i\,d\mathbf x.$

由于 $q_K$ 在单元内为常量，可以提出积分：

$\displaystyle C_i^K(U)=q_K\int_Ku_h\varphi_i\,d\mathbf x.$

再展开：

$\displaystyle \begin{aligned} C_i^K(U) &=q_K\int_K \left(\sum_{j=1}^3U_j\varphi_j\right)\varphi_i\,d\mathbf x\\ &=q_K\sum_{j=1}^3U_j \int_K\varphi_i\varphi_j\,d\mathbf x. \end{aligned}$

最后那个积分：

$\displaystyle \int_K\varphi_i\varphi_j\,d\mathbf x$

正是我们已经认识的局部质量矩阵元素

于是：

$\displaystyle \boxed{ C^K(U)=q_KM^KU. }$

这就是二维 P1 Burgers 非线性项一个非常简洁的精确单元表达式。

但请注意：$q_K$ 依赖未知节点值 $U$，所以它仍然是非线性的。

如果使用二次有限元 P2，例如：

$\displaystyle u_h(x,y)=a+bx+cy+dx^2+exy+fy^2,$

则：

$\displaystyle u_{h,x}=b+2dx+ey,$

梯度就不再是常量，也不能直接从单元积分中提出去。

# 四、时间离散

## 4\.1 空间半离散系统与时间离散的必要性

于是：

$\displaystyle \boxed{ M\dot U+\nu KU+C(U)=F(t). }$

这个式子叫作空间半离散系统。

需要注意：

我们现在得到的是一个有限维非线性常微分方程组，而不是已经能够直接求解的固定矩阵方程。

为什么？

因为：

$\displaystyle \dot U=\frac{dU}{dt}$

仍然包含连续时间导数。

因此，还需要离散时间。

## 4\.2 时间网格与时间层

假设物理时间从 $0$ 开始，每隔 $\Delta t$ 计算一次：

$\displaystyle t_n=n\Delta t.$

我们用：

$\displaystyle U^n\approx U(t_n)$

表示第 $n$ 个时间层上的有限元系数向量。

目标是：

已知 $U^n$，求下一时刻的 $U^{n+1}$。

这其实与 Euler 方法是一样的思想。

## 4\.3 后向 Euler 与全隐式格式

时间导数近似为：

$\displaystyle \dot U(t_{n+1}) \approx\frac{U^{n+1}-U^n}{\Delta t}.$

如果所有空间项也都放在新时间层，得到：

$\displaystyle M\frac{U^{n+1}-U^n}{\Delta t} +\nu KU^{n+1} +C(U^{n+1}) =F^{n+1}.$

乘以 $\Delta t$：

$\displaystyle \boxed{ (M+\Delta t\nu K)U^{n+1} +\Delta t C(U^{n+1}) =MU^n+\Delta t F^{n+1}. }$

这里的未知量是 $U^{n+1}$。

但是注意：

$\displaystyle C(U^{n+1})$

仍然是关于未知向量的非线性函数！

因此它不是普通的：

$\displaystyle AU^{n+1}=b.$

而是需要求解非线性代数方程组。

接下来，我们可以有不同的处理策略。

# 五、非线性项的处理与求解

## 5\.1 旧时间层显式处理对流项

最容易实现的一种办法是：

将对流项中的未知量全部使用上一时刻的已知数值：

$\displaystyle C(U^{n+1})\approx C(U^n).$

于是：

$\displaystyle M\frac{U^{n+1}-U^n}{\Delta t} +\nu KU^{n+1} +C(U^n) =F^{n+1}.$

整理：

$\displaystyle \boxed{ (M+\Delta t\nu K)U^{n+1} = MU^n+\Delta t F^{n+1}-\Delta t C(U^n). }$

这一次，右侧全部是已知量。

令：

$\displaystyle A=M+\Delta t\nu K,$

$\displaystyle b=MU^n+\Delta t F^{n+1}-\Delta t C(U^n),$

便得到：

$\displaystyle \boxed{AU^{n+1}=b}.$

这就是我们想要的线性代数方程组！

它的工作流程是：先利用上一时刻的解计算非线性项，然后组装右端向量，最后解一次线性方程。

这里需要特别区分：

对流项显式、扩散项隐式，并不意味着整个时间格式都是显式 Euler。 更准确地说，它是一种 IMEX（隐显混合）或半隐式时间格式。

一种二维标量 Burgers 处理策略的形式为：

$\displaystyle \frac{u^{n+1}-u^n}{\Delta t} +u^n(u_x^n+u_y^n) =\nu\Delta u^{n+1}.$

## 5\.2 Picard 迭代

刚才的方法计算起来非常方便，但我们可能希望对流项也使用新时间层的解。

于是需要求解：

$\displaystyle M\frac{U^{n+1}-U^n}{\Delta t} +\nu KU^{n+1} +C(U^{n+1}) =F^{n+1}.$

这里有一个很有用的想法：

对于：

$\displaystyle uu_x,$

我们把第一个 $u$ 暂时固定成一个已知函数 $w$，变成：

$\displaystyle wu_x.$

这样就从非线性运算变成了关于 $u$ 的线性运算。

定义一个依赖已知系数向量 $W$ 的对流矩阵：

$\displaystyle \boxed{ B_{ij}(W) = \int_0^1w_h\varphi_j'\varphi_i\,dx. }$

其中：

$\displaystyle w_h=\sum_jW_j\varphi_j.$

那么：

$\displaystyle C(U)=B(U)U.$

Picard 迭代的核心就是：

用上一轮迭代的解来构造对流矩阵，再求当前轮迭代的新解。

令第 $k$ 次迭代的解为 $U^{(k)}$。

我们求：

$\displaystyle \boxed{ \left(\frac M{\Delta t}+\nu K+B(U^{(k)})\right) U^{(k+1)} = \frac M{\Delta t}U^n+F^{n+1}. }$

第一次可以选择：

$\displaystyle U^{(0)}=U^n.$

然后不断更新：

$\displaystyle U^{(0)}\rightarrow U^{(1)} \rightarrow U^{(2)}\rightarrow\cdots.$

直到满足设定的迭代停止条件。

例如，可以同时检查：

$\displaystyle \frac{\|U^{(k+1)}-U^{(k)}\|} {1+\|U^{(k+1)}\|}<\mathrm{tol},$

以及原始非线性方程的残差足够小。

注意：只做一次冻结系数的线性求解，是一种半隐式近似；持续迭代到充分收敛，才是在求解相应的全隐式非线性方程。

### 5\.2\.1 与冻结旧时间层梯度的格式比较

还可考虑另一种线性化：

$\displaystyle u^{n+1}(u_x^n+u_y^n).$

这是将旧时间层的梯度固定，而把乘在前面的未知函数留在新时间层。

它也能形成线性方程，但与上面 Picard 中冻结对流速度的写法：

$\displaystyle u^n(u_x^{n+1}+u_y^{n+1})$

不相同。

这两者都可以讨论，但必须区分。不同线性化方式可能具有不同的精度与稳定性表现。

《基于 FEALPy 调和映射移动网格》编程数学文档\.pdf

## 5\.3 Newton 迭代

你之前学习最优化时，应该已经接触过 Newton 方法。

它也可以用于求解非线性方程组。

我们把全隐式格式整理为：

$\displaystyle \boxed{ R(U)= \frac M{\Delta t}(U-U^n)+\nu KU+C(U)-F^{n+1}. }$

我们的目标是找到：

$\displaystyle R(U)=0.$

Newton 方法在当前迭代值 $U^{(k)}$ 附近进行一阶线性化：

$\displaystyle R(U^{(k)}+\delta U) \approx R(U^{(k)})+J(U^{(k)})\delta U,$

其中 $J$ 是残差函数的雅可比矩阵。

要求右侧等于零：

$\displaystyle \boxed{ J(U^{(k)})\delta U=-R(U^{(k)}). }$

求出修正量后更新：

$\displaystyle \boxed{ U^{(k+1)}=U^{(k)}+\delta U. }$

对于 Burgers 方程，对流项的线性化尤其值得注意：

$\displaystyle \delta(uu_x) =(\delta u)u_x+u(\delta u)_x.$

因此对流向量的雅可比矩阵元素为：

$\displaystyle \boxed{ \frac{\partial C_i}{\partial U_j} = \int_0^1 \left[ \varphi_j(u_h)_x+ u_h(\varphi_j)_x \right]\varphi_i\,dx. }$

这是因为 $u$ 与 $u_x$ 都依赖未知系数，求导时必须使用乘积法则。

Newton 方法的迭代收敛可能很快，但每一步都要组装或更新非线性雅可比矩阵，并求解一个线性系统。

它也可能需要合理的初值或阻尼策略才能可靠收敛。



