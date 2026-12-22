[第二章目录](README.md) · 2.1 · [第一章的重叠积分](../02-bond.md#重叠积分-s)

# 为什么 H 作用在 B 上，会出现 A 的分量？

**先分清两个问题。**「现在测量，电子占据哪个轨道？」看波函数。「接下来这个状态可能向哪个方向变化？」看哈密顿算符作用在波函数上的结果。这两个函数连单位都不相同。

## 一、为什么不能只看重叠积分

一个固定质子附近的氢原子 1s 能量约为 −13.6 eV。现在保留两个质子、一个电子。两核相隔非常远时，有两种近似等能的选择：电子在 A 附近或在 B 附近。两个不同的态具有相同能量叫作**简并**。对于这里的氢分子离子，严格相同是相距无穷远的极限。

把 B 核单独存在时的 1s 轨道叫作 $`\chi_B`$ 。固定核、只写电子部分：

```math
\hat H_B=\hat T+V_B,\qquad
\hat H_B\chi_B=E_B^{(0)}\chi_B.
```

$`\hat T`$ 是电子动能算符， $`V_B`$ 是 B 核的吸引势能， $`E_B^{(0)}`$ 是孤立原子的能量。上标 0 指还没有加入另一个核。算符作用后只把原函数乘了一个常数，这就是能量本征态。

现在加入 A 核。把旧轨道代入新的算符，不需要猜新波函数：

```math
\begin{aligned}
\hat H &= -\frac{\hbar^2}{2m}\nabla^2+V_B+V_A,\\
\hat H\chi_B &=(\hat H_B+V_A)\chi_B\\
&=E_B^{(0)}\chi_B+V_A(\mathbf r)\chi_B.
\end{aligned}
```

$`m`$ 是电子质量， $`\hbar`$ 是约化普朗克常数， $`\nabla^2`$ 是三个空间方向二阶导数之和。 $`V_A(\mathbf r)`$ 随位置 $`\mathbf r`$ 改变，一般不能把它当成常数提出来。于是原来的 $`\chi_B`$ 通常不再是新系统的本征态。固定核间排斥在给定距离时只是共同能量平移，这里未计入。

先用 A 的孤立轨道检查这一步：

```math
\begin{aligned}
S &=\int\chi_A^*\chi_B\,dV,\\
K_{AB}&=\int\chi_A^*(\hat H\chi_B)\,dV\\
&=E_B^{(0)}S+\int\chi_A^*V_A\chi_B\,dV.
\end{aligned}
```

星号是复共轭， $`dV`$ 是小体积，积分遍及全空间。S 是无量纲的内积； $`K_{AB}`$ 是**原始非正交基**里的能量矩阵元。最后一项还依赖势能如何分布。仅凭一个 S，不能直接读出耦合。尤其不能把这里的 $`K_{AB}`$ 直接换成后文正交模型的 −t。

## 二、把一个函数沿两个方向分开

先换到两条正交归一的局域轨道。记号 $`\langle f|g\rangle`$ 只是下列积分的缩写：

```math
\langle f|g\rangle=\int f^*(\mathbf r)g(\mathbf r)\,dV,\qquad
\langle\phi_i|\phi_j\rangle=
\begin{cases}
1,&i=j,\\
0,&i\ne j.
\end{cases}
```

$`f,g`$ 是两个函数， $`i,j`$ 取 A 或 B。每个轨道与自己内积为 1 叫归一化，两个不同轨道内积为 0 叫正交。**正交不要求两个函数没有共同出现的空间。** 正负贡献可以抵消。

在只保留两个轨道的模型中，把任意一个状态写成：

```math
\Psi=c_A\phi_A+c_B\phi_B.
```

$`c_A,c_B`$ 是两个无量纲的概率振幅，可以是复数。先在两边乘以 A 的复共轭并积分，再对 B 做一次：

```math
\begin{aligned}
\langle\phi_A|\Psi\rangle&=c_A\cdot1+c_B\cdot0=c_A,\\
\langle\phi_B|\Psi\rangle&=c_A\cdot0+c_B\cdot1=c_B,\\
1=\langle\Psi|\Psi\rangle&=|c_A|^2+|c_B|^2.
\end{aligned}
```

前两行就是**投影**：想读哪一个系数，就用哪个基函数做内积。末行用归一化得到两种轨道测量结果的概率之和。 $`|c_A|^2`$ 不是把真实空间切成左右半边后，左半边密度的积分。

## 三、用同一招取出能量系数

把 $`\hat H\phi_B`$ 叫作 F。它是一个新函数，不是下一瞬间的波函数。真实空间里它可能还有两个轨道描述不了的部分，因此先写完整：

```math
F=\hat H\phi_B=a\phi_A+b\phi_B+r_\perp,\qquad
\langle\phi_A|r_\perp\rangle=\langle\phi_B|r_\perp\rangle=0.
```

$`a,b`$ 是待定的**能量**系数， $`r_\perp`$ 是与两条轨道都正交的剩余部分。展开 F 并不会自动让这个余项消失。用刚学的投影法：

```math
\begin{aligned}
\int\phi_A^*(\hat H\phi_B)\,dV
&=a\cdot1+b\cdot0+0=a,\\
\int\phi_B^*(\hat H\phi_B)\,dV
&=a\cdot0+b\cdot1+0=b.
\end{aligned}
```

每行最后一个零来自余项的正交性。把结果按「左边读哪个，右边作用在哪个」命名：

```math
\begin{aligned}
a&=H_{AB}\equiv\langle\phi_A|\hat H|\phi_B\rangle=-t,\\
b&=H_{BB}\equiv\langle\phi_B|\hat H|\phi_B\rangle=\varepsilon_B.
\end{aligned}
```

$`H_{AB}`$ 是非对角矩阵元，描述 B 与 A 的耦合，称为跳跃矩阵元；本章把它写成 −t。 $`H_{BB}`$ 是对角矩阵元，即处于 B 轨道时整个系统电子哈密顿量的平均值，叫原位能量。两者单位都是 eV。负号是约定，不能解释成负概率。

只保留 A、B 两个方向，把投影后的算符记作 $`\hat H_2`$ ，于是：

```math
\boxed{\hat H_2\phi_B=-t\phi_A+\varepsilon_B\phi_B}.
```

这就是之前直接写出的那行公式。它是**模型内的等式**。如果原来的哈密顿量会把状态带到其他轨道，使用这两个轨道描述真实系统就是近似。

**代数字。** 设 B 的原位能量为 −10 eV，t 为 1 eV，那么 F 在 A 方向的系数是 −1 eV，在 B 方向是 −10 eV。若初始态就是 B，**现在**测到 A 的概率仍是零。−1 eV 要先进入[含时方程](04-time.md)，才会影响之后的 A 振幅。

## 四、为什么要写成矩阵

对 A 轨道做同样的展开。哈密顿量是厄米的，即 $`H_{BA}=H_{AB}^*`$ ，本章用实参数，所以反方向也是 −t。

```math
\begin{aligned}
\hat H_2\phi_A&=\varepsilon_A\phi_A-t\phi_B,\\
\hat H_2\phi_B&=-t\phi_A+\varepsilon_B\phi_B.
\end{aligned}
```

第一行说输入 A 会得到什么，第二行说输入 B 会得到什么。用算符的线性性质，把任意输入拆开计算：

```math
\begin{aligned}
\hat H_2\Psi
&=c_A\hat H_2\phi_A+c_B\hat H_2\phi_B\\
&=(\varepsilon_A c_A-tc_B)\phi_A
+(-tc_A+\varepsilon_B c_B)\phi_B .
\end{aligned}
```

括号分别是输出的 A 和 B 分量。矩阵只是把这两行计算排成一个表，**列是输入，行是输出**：

```math
\begin{pmatrix}\varepsilon_A&-t\\-t&\varepsilon_B\end{pmatrix}
\begin{pmatrix}c_A\\c_B\end{pmatrix}
=
\begin{pmatrix}\varepsilon_A c_A-tc_B\\-tc_A+\varepsilon_B c_B\end{pmatrix}.
```

第一行乘第一列向量，按位置分别相乘再相加。若输入是 B，即上面填 0、下面填 1，输出刚好是矩阵的第二列。**这就是为什么看非对角元素能看出耦合。**

## 选读：第一章的 S 去哪里了

第一章的两个氢 1s 轨道，在约 1.06 Å 的核间距时，S 约为 0.586。第二章没有把它改成零，而是换了基函数。下面是保持左右对称的一种做法，假设两原始轨道已分别归一化，S 为实数且 $`|S|<1`$ 。

### 先构造一对正交组合

```math
g=\frac{\chi_A+\chi_B}{\sqrt{2(1+S)}},\qquad
u=\frac{\chi_A-\chi_B}{\sqrt{2(1-S)}}.
```

$`g,u`$ 分别是对称与反对称组合。分母来自 [第一章的归一化推导](../02-bond.md#重叠积分-s)。交叉内积的分子是 $`1-S+S-1=0`$ ，所以它们正交。

### 再组合回以左右为中心的轨道

```math
\phi_A=\frac{g+u}{\sqrt2},\qquad
\phi_B=\frac{g-u}{\sqrt2}.
```

$`\phi_A,\phi_B`$ 是本章用的局域基的一种构造。展开可得 $`\langle\phi_A|\phi_B\rangle=(1-0+0-1)/2=0`$ ，各自的模平方积分为 1。两次变换都能倒过来，还能表达同一组状态。**换基没有删去物理状态；只保留两个轨道才是截断。**

### 换基后为什么耦合还在

设原始基中两个对角能量相等，记作 d，交叉矩阵元为实数 v。对称性使 g 与 u 之间的能量矩阵元为零：交换左右后，算符不变而内积变号，故只能为零。于是：

```math
\begin{aligned}
E_g&=\frac{d+v+v+d}{2(1+S)}=\frac{d+v}{1+S},\\
E_u&=\frac{d-v-v+d}{2(1-S)}=\frac{d-v}{1-S}.
\end{aligned}
```

$`d=K_{AA}=K_{BB}`$ ， $`v=K_{AB}=K_{BA}`$ 。分子来自四个能量矩阵元，分母来自归一化。这里的 $`E_g,E_u`$ 是两轨道子空间的本征能量，不是完整分子的精确解。

把正交局域轨道代回能量积分：

```math
\begin{aligned}
\varepsilon&=\langle\phi_A|\hat H|\phi_A\rangle
=\frac{E_g+E_u}{2}=\frac{d-Sv}{1-S^2},\\
-t&=\langle\phi_A|\hat H|\phi_B\rangle
=\frac{E_g-E_u}{2}=\frac{v-Sd}{1-S^2}.
\end{aligned}
```

$`\varepsilon`$ 是新基中的共同原位能量。第二行说明两个正交轨道的耦合仍可非零。假如改用 g 和 u 当基底，哈密顿量反而是对角的，能级差却不变。所以报告 t 时要说清楚用了哪组轨道。

<details>
<summary>不想换基，能直接求能量吗？</summary>

能。令 $`\Psi=d_A\chi_A+d_B\chi_B`$ ，这里带下标的 d 是展开系数。在 $`\hat H\Psi=E\Psi`$ 两边分别与两个原始轨道做内积：

$`\displaystyle \begin{pmatrix}d&v\\v&d\end{pmatrix}\begin{pmatrix}d_A\\d_B\end{pmatrix}=E\begin{pmatrix}1&S\\S&1\end{pmatrix}\begin{pmatrix}d_A\\d_B\end{pmatrix}.`$

右边多出的矩阵是重叠矩阵。取 $`d_B=\pm d_A`$ 就得到同样的两个能量。此时不能把两个系数的模平方直接当成两种互斥结果的概率。

</details>

**一句英文：** The overlap measures an inner product. The hopping matrix element tells us how the Hamiltonian couples two chosen orbitals.

**核对出处：** [Feynman 第三卷 8–5](https://www.feynmanlectures.caltech.edu/III_08.html) 讲哈密顿矩阵；[Mochizuki §41.2.3](https://mochizuki-tus.github.io/QM_Textbook_EN/ch41_band_1d_chain.html) 可对照保留重叠积分的写法。上面的两步换基是按本章记号补全的推导。

[下一讲：用这张两行表算出成键和反键能量](02-pair.md) · [选读：从两个氢 1s 轨道算出 t](01a-hydrogen.md)
