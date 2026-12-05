# Burgers 方程学习笔记｜专题 A：非线性有限元矩阵与高阶装配

> **使用说明**：这份内容以我自己的第一版《Burgers 方程学习笔记》第三章为基础，建议接在 **§3.7 二维标量 Burgers 弱形式与 P1 对流向量** 后面，作为 §3.8—§3.16 的补充。它不依赖此前未采用的 v2.0 笔记。
>
> **本专题的边界**：我们只解决**空间离散**中“矩阵如何得到、如何计算、如何组装”的问题；把旧时间层的系数代进去只是说明矩阵的用途。半离散方程如何推进时间、不同时间格式是否稳定，留给专题 B、C。
>
> **研究模型**：固定网格上的二维标量黏性 Burgers 方程
>
> $$
> \boxed{u_t+u(u_x+u_y)-\nu\Delta u=f,\qquad \nu>0.}
> $$

---

## 3.8 先把几个容易混淆的对象分开

前面我们已经推导出有限元半离散方程：

$$
\boxed{M\dot U+\nu KU+C(U)=F(t).}
$$

其中：

- $M$：质量矩阵，由两个基函数相乘积分得到。
- $K$：刚度矩阵，由两个基函数的梯度做内积后积分得到。
- $C(U)$：**非线性对流向量**，不是一个固定矩阵。
- $U(t)$：所有自由度上、仍随时间变化的未知系数。

本专题经常使用以下记号：

$$
\mathbf s=(1,1)^T,\qquad D_su:=\mathbf s\cdot\nabla u=u_x+u_y.
$$

于是对流项可以简写为 $uD_su$。

注意区分四件事情：

1. **有限元展开**：$u_h=\sum_jU_j\varphi_j$，将未知函数表示成有限个系数。
2. **计算局部积分**：在一个三角形 $K$ 内求出 $M^K,K^K,C^K$ 或对流矩阵。
3. **全局装配**：按共享节点、共享边自由度的位置，将不同单元的贡献相加。
4. **时间离散及代数求解**：决定哪个时间层的 $U$ 已知、哪个未知，并解方程。这是后两个专题的主要内容。

换句话说，**“把非线性项写成矩阵乘向量”与“把非线性方程线性化”不是同一件事**。

---

## 3.9 回顾 P1：为什么有一个特别简单的公式？

### 3.9.1 任意直边三角形中的 P1 函数

设物理单元的三个顶点为

$$
P_0=(x_0,y_0),\quad P_1=(x_1,y_1),\quad P_2=(x_2,y_2).
$$

选择参考三角形

$$
\widehat K=\{(\xi,\eta):\xi\ge0,\eta\ge0,\xi+\eta\le1\}.
$$

利用仿射映射将参考单元变到物理单元：

$$
\begin{pmatrix}x\\y\end{pmatrix}
=\begin{pmatrix}x_0\\y_0\end{pmatrix}
+J_K\begin{pmatrix}\xi\\\eta\end{pmatrix},\qquad
J_K=\begin{pmatrix}
x_1-x_0&x_2-x_0\\
y_1-y_0&y_2-y_0
\end{pmatrix}.
$$

要求三角形不退化，即 $\det J_K\ne0$。参考单元的 P1 形函数是

$$
\widehat\lambda_0=1-\xi-\eta,\quad
\widehat\lambda_1=\xi,\quad
\widehat\lambda_2=\eta.
$$

物理单元上的梯度可以通过链式法则计算：

$$
\boxed{\nabla_{x,y}\lambda_i=J_K^{-T}\nabla_{\xi,\eta}\widehat\lambda_i.}
$$

于是单元内的近似解为

$$
 u_h\big|_K=\sum_{j=0}^2U_j^K\lambda_j,
\qquad \nabla u_h=\sum_{j=0}^2U_j^K\nabla\lambda_j.
$$

由于 P1 的 $\nabla\lambda_j$ 是**单元内的常向量**，定义

$$
 g_j=\mathbf s\cdot\nabla\lambda_j,
\qquad q_K=\mathbf s\cdot\nabla u_h=\sum_{j=0}^2g_jU_j^K=g^TU^K.
$$

注意 $q_K$ 只在**这个单元内部**是常数，不是全局常数，而且它仍然依赖节点系数 $U^K$。

### 3.9.2 从非线性积分得到 P1 的局部公式

第 $i$ 个局部对流分量为

$$
\begin{aligned}
C_i^K(U^K)
&=\int_K u_hD_su_h\,\lambda_i\,d\mathbf x\\
&=q_K\int_K u_h\lambda_i\,d\mathbf x\\
&=q_K\sum_jU_j^K\int_K\lambda_i\lambda_j\,d\mathbf x.
\end{aligned}
$$

最后的积分恰好是质量矩阵：

$$
M_{ij}^K=\int_K\lambda_i\lambda_j\,d\mathbf x
=\frac{|K|}{12}
\begin{pmatrix}2&1&1\\1&2&1\\1&1&2\end{pmatrix}_{ij}.
$$

因此

$$
\boxed{C^K(U^K)=(g^TU^K)M^KU^K.}
$$

这正是第一版笔记 §3.7 的结论。它看上去很简洁，是因为 **P1 的梯度为常数**，并不是对流项不再非线性。

同样地，局部刚度矩阵为

$$
K_{ij}^K=|K|\,\nabla\lambda_i\cdot\nabla\lambda_j.
$$

---

## 3.10 局部结果为什么能够拼成全局结果？

考虑正方形 $[0,1]^2$，顶点编号为

$$
P_0=(0,0),\quad P_1=(1,0),\quad
P_2=(0,1),\quad P_3=(1,1).
$$

将它分成两个三角形：

$$
K_1=(0,1,2),\qquad K_2=(1,3,2).
$$

两个单元的 P1 局部质量矩阵都是

$$
M^{K_e}=\frac1{24}
\begin{pmatrix}2&1&1\\1&2&1\\1&1&2\end{pmatrix},
\qquad e=1,2.
$$

按照单元的局部节点到全局节点的编号，将相同位置贡献累加，得到

$$
\boxed{
M=\frac1{24}
\begin{pmatrix}
2&1&1&0\\
1&4&2&1\\
1&2&4&1\\
0&1&1&2
\end{pmatrix}.}
$$

例如 $M_{11}=2/24+2/24=4/24$，是因为节点 $P_1$ 出现在两个单元中。

非线性向量也遵循**同一个装配规则**：先在每个单元代入本单元的节点值计算 $C^{K_e}(U^{K_e})$，再把局部向量按全局自由度编号累加。

为了写得紧凑，令 $P_e$ 为从全局向量中选取本单元自由度的提取矩阵，则

$$
U^{K_e}=P_eU,\qquad
\boxed{C(U)=\sum_eP_e^T C^{K_e}(P_eU).}
$$

线性矩阵则是

$$
M=\sum_eP_e^TM^{K_e}P_e,\qquad
K=\sum_eP_e^TK^{K_e}P_e.
$$

可以发现：**全局装配并不要求局部项是线性的。** 非线性向量照样可以先计算、再累加。

> 上面的小网格只是演示装配，尚未施加 Dirichlet 边界条件。正式求解时还要处理边界自由度。

---

## 3.11 从 P1 进入 P2：六节点元如何构造？

### 3.11.1 六个自由度从哪里来？

在一个直边三角形中，P2 的局部函数空间为

$$
P_2(K)=\operatorname{span}\{1,x,y,x^2,xy,y^2\}.
$$

其维数是 6。标准的拉格朗日 P2 三角形通常取：三个顶点，以及三条边各自的中点，共六个插值节点。

为什么特别选边中点？不仅因为容易计算，还因为**相邻三角形在公共边上的函数都是一元二次多项式**。只要边两端及中点的三个节点值一致，这两个一元二次多项式就在整条公共边上相等，从而保证拼接后 $u_h$ 连续。

需要注意：并不是任意摆放的六个节点都能唯一确定一个二维二次多项式；标准 P2 节点的几何布置满足唯一插值条件。

### 3.11.2 用重心坐标写出六个 P2 形函数

沿用 $\lambda_0,\lambda_1,\lambda_2$，满足

$$
\lambda_0+\lambda_1+\lambda_2=1.
$$

取局部自由度顺序为三个顶点 $0,1,2$，再依次为边中点 $01,12,20$。对应的六个 P2 形函数为

$$
\boxed{\begin{aligned}
\varphi_0&=\lambda_0(2\lambda_0-1),\\
\varphi_1&=\lambda_1(2\lambda_1-1),\\
\varphi_2&=\lambda_2(2\lambda_2-1),\\
\varphi_{01}&=4\lambda_0\lambda_1,\\
\varphi_{12}&=4\lambda_1\lambda_2,\\
\varphi_{20}&=4\lambda_2\lambda_0.
\end{aligned}}
$$

这些函数的共同特征是：**在自己的节点取 1，在其余五个插值节点取 0**。因此局部近似解可以写成

$$
\boxed{u_h\big|_K=\sum_{j=1}^6U_j^K\varphi_j.}
$$

如果是节点型 P2 基函数，这些系数正是六个插值节点上的函数值。

### 3.11.3 P2 的梯度为什么不能直接提出积分？

对顶点基函数和边中点基函数分别求梯度：

$$
\boxed{\nabla\varphi_i=(4\lambda_i-1)\nabla\lambda_i,\quad i=0,1,2,}
$$

$$
\boxed{\nabla\varphi_{ij}=4(\lambda_i\nabla\lambda_j+\lambda_j\nabla\lambda_i).}
$$

由于 $\lambda_i$ 本身随位置线性变化，这些梯度通常也是**单元内的一次函数**，不再是常向量。

例如，在参考三角形 $\widehat K$ 中：

$$
\lambda_0=1-x-y,\quad\lambda_1=x,\quad\lambda_2=y,
$$

所以

$$
\varphi_{01}=4x(1-x-y),\qquad
\nabla\varphi_{01}=\begin{pmatrix}4-8x-4y\\-4x\end{pmatrix}.
$$

这次不能把整个 $D_su_h$ 当成一个常数提出积分号。**但它仍是已知次数的多项式，只要计算积分就可以了。**

---

## 3.12 为什么非线性项会产生三阶张量？

这里重新从最普通的有限元展开出发。令一个单元有 $m$ 个自由度，对 P2 而言 $m=6$，则

$$
 u_h=\sum_{j=1}^mU_j\varphi_j,
\qquad D_su_h=\sum_{k=1}^mU_kD_s\varphi_k.
$$

对于测试函数 $\varphi_i$：

$$
\begin{aligned}
 C_i^K(U)
 &=\int_Ku_hD_su_h\,\varphi_i\,d\mathbf x\\
 &=\int_K\left(\sum_jU_j\varphi_j\right)
 \left(\sum_kU_kD_s\varphi_k\right)\varphi_i\,d\mathbf x\\
 &=\sum_{j,k}U_jU_k
 \underbrace{\int_K\varphi_i\varphi_jD_s\varphi_k\,d\mathbf x}_{T_{ijk}^K}.
\end{aligned}
$$

定义

$$
\boxed{T_{ijk}^K:=\int_K\varphi_i\varphi_jD_s\varphi_k\,d\mathbf x,\qquad
C_i^K(U)=\sum_{j,k}T_{ijk}^KU_jU_k.}
$$

**三个下标的来源：**

- $i$：当前测试函数（也就是结果向量的第几个分量）。
- $j$：前面的 $u_h$ 提供的基函数与系数。
- $k$：后面的 $D_su_h$ 提供的导数基函数与系数。

所以三阶张量并不神秘：**它就是一个需要三个下标才能查找的积分系数表**。P2 中的形状是 $6\times6\times6$，有 216 个数组位置，但不意味着要人工计算 216 次。

这个公式对于任意次数的拉格朗日多项式有限元都成立。二维三角形 P$p$ 元的局部自由度数为

$$
\boxed{m=\dim P_p(K)=\frac{(p+1)(p+2)}2.}
$$

例如 P1 为 3、P2 为 6、P3 为 10。对于直边仿射三角形及常方向 $\mathbf s$，被积函数 $\varphi_i\varphi_jD_s\varphi_k$ 的最高次数为

$$
\boxed{p+p+(p-1)=3p-1.}
$$

因此 P1 对应最高 2 次，P2 为 5 次，P3 为 8 次。若希望这些多项式积分精确，求积规则的代数精度至少应覆盖相应次数。

---

## 3.13 为什么同一个非线性项能写成两种对流矩阵？

三阶张量给出

$$
C_i^K(U)=\sum_{j,k}T_{ijk}^KU_jU_k.
$$

这里有两个 $U$，我们可以先把其中一个与 $T$ 求和，留下另一个构成矩阵与向量的乘积。

### 3.13.1 把前面的函数 $u$ 吸收到矩阵里：$B(W)$

给定已知系数 $W$，对应 $w_h=\sum_jW_j\varphi_j$。定义

$$
\boxed{B_{ik}^K(W)=\sum_jT_{ijk}^KW_j
=\int_Kw_h\varphi_iD_s\varphi_k\,d\mathbf x.}
$$

如果未知向量是 $U$，则

$$
\boxed{B^K(W)U\quad\longleftrightarrow\quad w_hD_su_h.}
$$

注意这里**冻结了前面的函数 $u$**，但新解的导数仍然未知，所以右侧对 $U$ 是线性的。

### 3.13.2 把后面的导数 $D_su$ 吸收到矩阵里：$G(W)$

这次定义

$$
\boxed{G_{ij}^K(W)=\sum_kT_{ijk}^KW_k
=\int_K(D_sw_h)\varphi_i\varphi_j\,d\mathbf x.}
$$

于是

$$
\boxed{G^K(W)U\quad\longleftrightarrow\quad u_hD_sw_h.}
$$

这次**冻结的是后面的导数**。

### 3.13.3 为什么两种写法并不矛盾？

若两个因子使用的是**同一个向量** $U$，

$$
\boxed{B^K(U)U=G^K(U)U=C^K(U).}
$$

因为它们只是同一个乘积中的两个求和次序。

但一旦把矩阵所依赖的系数固定为另一个已知向量 $W$，一般就有

$$
\boxed{B^K(W)U\ne G^K(W)U.}
$$

这才是两种不同的线性化方式。**仅写成 $C(U)=B(U)U$ 并没有消除非线性**，因为 $B(U)$ 自身还依赖未知量；真正形成线性系统要先固定 $W$。

| 处理方式 | 连续表达 | 矩阵表达 | 冻结的对象 |
|---|---|---|---|
| 前因子冻结 | $w_hD_su_h$ | $B(W)U$ | $u$ |
| 后因子冻结 | $u_hD_sw_h$ | $G(W)U$ | $D_su$ |

> **关于名称**：后续研究提纲把“冻结前因子”的矩阵记作 $A(W)$；为了与前面聊天及第一版笔记 §5.2 保持连续性，这里统一记作 **$B(W)$**。它们指同一种积分矩阵，后文的 $A_\nu=M/\Delta t+\nu K$ 则是另一类矩阵，不能混淆。

---

## 3.14 亲自计算一个 P2 矩阵元素：从节点值到积分结果

这是整个专题最重要的一次数值演示。我们不计算完整 $6\times6$ 矩阵，只计算其中**一个元素**，但每一步都走完。

### 第一步：选参考三角形和六节点函数

取

$$
K=\{(x,y):x\ge0,\ y\ge0,\ x+y\le1\}.
$$

选边 $12$ 中点的 P2 形函数

$$
\boxed{\varphi_{12}=4xy.}
$$

假设已知函数是

$$
\boxed{w_h(x,y)=x^2.}
$$

这确实属于 P2 空间。按“顶点 $0,1,2$；边中点 $01,12,20$”的顺序，它的六个节点值为

$$
\boxed{W=(0,\ 1,\ 0,\ 1/4,\ 1/4,\ 0)^T.}
$$

也就是说，这个已知函数可以完全由 P2 节点系数表示，并非随意假设一个与有限元无关的函数。

### 第二步：计算冻结梯度对应的矩阵 $G(W)$

先求已知函数的导数：

$$
D_sw_h=\partial_x(x^2)+\partial_y(x^2)=2x.
$$

注意：$2x$ **不是常数**，但因为 $w_h$ 已经给定，所以它是**已知的空间函数**。

我们计算 $G(W)$ 中行、列都对应 $\varphi_{12}$ 的那个元素：

$$
\begin{aligned}
G_{12,12}^K(W)
&=\int_K(D_sw_h)\varphi_{12}^2\,dx\,dy\\
&=\int_K(2x)(4xy)^2\,dx\,dy\\
&=32\int_Kx^3y^2\,dx\,dy.
\end{aligned}
$$

对于标准三角形，单项式积分满足

$$
\boxed{\int_Kx^ay^b\,dx\,dy=\frac{a!b!}{(a+b+2)!},\qquad a,b\in\mathbb N_0.}
$$

所以

$$
\begin{aligned}
G_{12,12}^K(W)
&=32\frac{3!\,2!}{7!}
=32\cdot\frac1{420}\\
&=\boxed{\frac8{105}\approx0.07619047619}.
\end{aligned}
$$

这已经是真正算出来的一个 **P2 局部对流矩阵元素**。

### 第三步：同一个 $w_h$，换成冻结前因子的矩阵 $B(W)$

现在再计算同一行列位置的 $B$：

$$
\begin{aligned}
B_{12,12}^K(W)
&=\int_Kw_h\varphi_{12}D_s\varphi_{12}\,dx\,dy\\
&=\int_Kx^2(4xy)\,4(x+y)\,dx\,dy\\
&=16\int_K(x^4y+x^3y^2)\,dx\,dy\\
&=\boxed{\frac4{35}\approx0.11428571429}.
\end{aligned}
$$

结果是

$$
\boxed{G_{12,12}^K(W)=\frac8{105}\ne\frac4{35}=B_{12,12}^K(W).}
$$

注意这里比较的是**两个矩阵的一个元素**，并不与 $B(W)W=G(W)W=C(W)$ 矛盾；整个矩阵与同一个 $W$ 相乘后，两种表示仍然给出相同的非线性向量。

这个例子说明：即便 P2 梯度不是常数，已知 $W$ 后，$B(W)$、$G(W)$ 的每个元素仍然都是可以计算的普通积分。

---

## 3.15 实际计算中为什么使用数值求积？

刚才的 $x^3y^2$ 很容易直接积分，但一个 P2 单元有 36 个矩阵位置，整个网格还有许多单元。实际计算通常将积分转化为若干求积点的加权求和。

### 3.15.1 参考单元与物理单元的求积公式

在参考三角形 $\widehat K$ 上，选求积点 $\widehat{\mathbf x}_q$ 和权重 $\widehat\omega_q$，则

$$
\int_Kh(\mathbf x)\,d\mathbf x
\approx\sum_{q=1}^Q\widehat\omega_q|\det J_K|\,h(\mathbf x_q),
\qquad\mathbf x_q=F_K(\widehat{\mathbf x}_q).
$$

于是冻结梯度矩阵为

$$
\boxed{
G_{ij}^K(W)\approx
\sum_{q=1}^Q\widehat\omega_q|\det J_K|
\,[D_sw_h](\mathbf x_q)
\varphi_i(\mathbf x_q)\varphi_j(\mathbf x_q).
}
$$

冻结函数矩阵则为

$$
\boxed{
B_{ik}^K(W)\approx
\sum_{q=1}^Q\widehat\omega_q|\det J_K|
\,w_h(\mathbf x_q)
\varphi_i(\mathbf x_q)[D_s\varphi_k](\mathbf x_q).
}
$$

如果已将物理单元缩放吸收到积分权重 $\omega_q^K$ 中，就不能再额外乘一遍 $|\det J_K|$。

这些数值计算只涉及**已知的节点系数、形函数及其梯度、积分点和权重**。

### 3.15.2 使用太低阶的积分规则会怎样？

我们还用上节的例子：

$$
G_{12,12}^K(W)=32\int_Kx^3y^2\,dx\,dy=\frac8{105}.
$$

先试一个常见的三点规则：

$$
(x_q,y_q)=\left(\frac16,\frac16\right),\quad
\left(\frac23,\frac16\right),\quad
\left(\frac16,\frac23\right),
$$

每个参考三角形求积权重为 $1/6$。代入得

$$
\begin{aligned}
G_{12,12}^{K,\,3\mathrm{pt}}
&=\frac16\sum_{q=1}^3 32x_q^3y_q^2\\
&=\boxed{\frac1{18}\approx0.05555555556}.
\end{aligned}
$$

与精确值 $8/105\approx0.07619$ 不同。不是有限元本身算不出来，而是**三点规则仅能精确积分到二次多项式，无法精确计算这个五次被积函数**。

### 3.15.3 选用五次精度的七点规则

在参考三角形中，可以使用标准的七点五次精度求积规则。下表将对称的三个点归为一组；权重已经是适用于面积 $1/2$ 的参考三角形的权重。

| 点组 | $(x,y)$ | 每点权重 | 点数 |
|---|---|---:|---:|
| 中心 | $(1/3,1/3)$ | $0.112500000000000$ | 1 |
| 第 1 组 | $(a,a),(a,b),(b,a)$，$a=0.470142064105115,\ b=0.059715871789770$ | $0.066197076394253$ | 3 |
| 第 2 组 | $(c,c),(c,d),(d,c)$，$c=0.101286507323456,\ d=0.797426985353087$ | $0.062969590272414$ | 3 |

将 $h(x,y)=32x^3y^2$ 代入，三组分别贡献约

$$
0.01481481481,\qquad0.04954044803,\qquad0.01183521334.
$$

相加得到

$$
\boxed{G_{12,12}^{K,\,7\mathrm{pt}}\approx0.07619047619=\frac8{105}\ \text{（到舍入误差）}.}
$$

因此，对于直边仿射三角形的 P2 Burgers 对流项，使用能精确积分五次多项式的求积规则，便可以把这些局部矩阵积分精确计算出来（除数值舍入）。

**为什么说 P2 最高五次？** 因为对流积分含两个 P2 基函数（各最高二次）和一个 P2 基函数的方向导数（最高一次），次数总和 $2+2+1=5$。

> 本节使用了“恒定对流方向 $\mathbf s=(1,1)$、直边仿射单元、无额外非多项式系数”这些条件。如果以后变成曲边单元或更复杂的系数，积分未必仍是五次多项式，不能机械套用同一个精确度结论。

---

## 3.16 P2 局部矩阵如何装配到整个网格？

现在我们已经知道如何在一个三角形上计算

$$
M^K,\quad K^K,\quad C^K(U^K),\quad B^K(W^K),\quad G^K(W^K).
$$

P2 的局部矩阵为 $6\times6$，局部对流向量为 6 维。全局装配仍然只看**每个局部自由度在整个网格中的全局编号**。

局部到全局的对应必须同时处理：

- 顶点自由度：相邻单元共享同一个顶点编号。
- 边中点自由度：相邻单元共享同一条边，必须共享该边中点对应的全局自由度。
- 单元内部自由度：标准 P2 拉格朗日三角形没有内部节点；P3 开始会出现三角形内部自由度。

举例：把一个正方形划成两个三角形，有 4 个顶点、5 条不同的边（4 条外边和 1 条内部对角线），因此标准 P2 元共有

$$
\boxed{4+5=9\text{ 个全局自由度},}
$$

**不是** $2\times6=12$，因为两个单元共享顶点与公共边中点。

在齐次 Dirichlet 边界条件下，外边界顶点及外边界边中点需要施加指定边界值。上面这个极小示例会只剩下内部对角线中点一个自由度；它适合说明装配，不适合作为精度研究的正式网格。

如果用 $P_e$ 提取第 $e$ 个单元的 6 个全局自由度，仍然有

$$
\boxed{
\begin{aligned}
C(U)&=\sum_eP_e^T C^{K_e}(P_eU),\\
B(W)&=\sum_eP_e^TB^{K_e}(P_eW)P_e,\\
G(W)&=\sum_eP_e^TG^{K_e}(P_eW)P_e.
\end{aligned}}
$$

**计算局部积分的方式随 P1、P2、P3 变化，但“按照全局自由度编号累加”的装配规则不变。**

---

## 专题 A 总结：我最终需要真正理解什么？

我们可以把专题 A 归纳为这样一条数学链条：

$$
\boxed{
\begin{gathered}
\text{网格与有限元次数}\ \longrightarrow\ \text{形函数 }\varphi_j\\
\longrightarrow\ u_h=\sum_jU_j\varphi_j\\
\longrightarrow\ C_i^K(U)=\int_Ku_hD_su_h\,\varphi_i\\
\longrightarrow\ T_{ijk}^K=\int_K\varphi_i\varphi_jD_s\varphi_k\\
\longrightarrow\ C^K(U),\ B^K(W),\ G^K(W)\\
\longrightarrow\ \text{按全局自由度装配}.
\end{gathered}}
$$

回顾四个最重要的结论：

**第一，P1 和 P2 不存在原理上的断裂。** P1 的常梯度使 $C^K(U)=(g^TU)M^KU$ 成立；P2 不能直接提出梯度，但积分仍可通过多项式积分或数值求积计算。

**第二，三阶张量只是系数表。** 它的三个下标分别来自测试函数、前面的未知函数和后面的未知导数；不必把它视为新的物理量。

**第三，两种矩阵来自同一个乘积。** 冻结前面的 $u$ 使用 $B(W)$；冻结后面的 $D_su$ 使用 $G(W)$。当 $W=U$ 时 $B(U)U=G(U)U=C(U)$，当 $W$ 与 $U$ 不同时两种线性形式一般不同。

**第四，线性化和时间离散要分开。** 只有当 $W$ 已知时，$B(W)U$ 或 $G(W)U$ 才关于未知 $U$ 线性。选 $W=U^n$ 只是常见做法之一；它与同一时间步内部用 Picard 迭代更新 $W$ 的意义不同。

### 和后续专题的衔接

专题 A 解决的是“**给定一个有限元函数，我怎样计算空间离散中的各项？**”

下一专题 B 要解决的是“**空间离散后得到 $M\dot U+\nu KU+C(U)=F(t)$，这个有限维非线性常微分方程组如何从 $t_n$ 推进到 $t_{n+1}$？**”

随后才是专题 C 的四种 $n/n+1$ 时间格式、不同黏性系数，以及专题 D 的稳定性与收敛阶验证。

### 可以自检的三个问题

1. 为什么 P2 的 $G_{ij}(W)$ 虽然含位置变化的梯度，但在给定 $W$ 后仍然可以计算成一个具体数字？
2. 为什么 $B(U)U=G(U)U$，却不能断言 $B(W)=G(W)$？
3. 如果两个相邻 P2 三角形共用一条边，那么这条边的中点为什么必须使用同一个全局自由度编号？

只要能够解释清楚这三点，就具备进入专题 B 的空间离散基础。
