[学习吧 · 目录](README.md) · 03 / 06

# 电子云在中点为零，为什么平均动能反而可能更大？

用两行数字看清楚问题。沿两核连线取三个很近的位置，表中是**波函数**，不是概率。

| 教学示意，相同单位 | 左 | 中 | 右 |
|:---|---:|---:|---:|
| 成键态 | +0.24 | +0.23 | +0.24 |
| 反键态 | +0.09 | 0 | −0.09 |

第一行在中点不为零，左右对称，那里斜率为零。第二行穿过零，左右变化却更大。**函数的值和它的斜率回答两个不同的问题。** 单看这三个位置还不能比较整个电子的平均动能。

## 先搞清楚“平均”是什么意思

教学算例：若测量动能只有两种可能，80% 测到 2 eV，20% 测到 8 eV，平均值就是 0.8 × 2 + 0.2 × 8 = **3.2 eV**。没有一次必须恰好测到 3.2 eV。

量子力学把这个加权平均写成：

```math
\langle T\rangle=\int\psi^*(x)\,[\hat T\psi(x)]\,dx.
```

这里用一维归一化波函数 $`\psi`$ ， $`x`$ 是位置， $`dx`$ 是小段长度，星号表示复共轭。 $`\hat T`$ 是动能算符，即对右边波函数做的数学操作。尖括号表示对相同制备条件重复测量的平均，单位为能量。

<details>
<summary>为什么左边要乘复共轭？把上面的 3.2 eV 用积分再算一次</summary>

选两个不同动能的本征态，即动能测量结果确定的状态。它们构成这个例子的正交归一基：

$`\displaystyle \psi=c_1\phi_1+c_2\phi_2,\qquad \hat T\phi_i=T_i\phi_i,\qquad \int\phi_i^*\phi_j\,dx=\delta_{ij}.`$

$`\phi_i`$ 是第 $`i`$ 个态， $`T_i`$ 是它的动能。 $`\delta_{ij}`$ 在两下标相同时为 1，不同时为 0。按玻恩规则，测到 $`T_i`$ 的概率是对应振幅 $`c_i`$ 的模平方。

把左右两边的波函数分别展开，得到四项。两项交叉积分为零，另外两项各留下一个振幅乘它的复共轭：

$`\displaystyle \int\psi^*\hat T\psi\,dx =\sum_{i,j=1}^2 c_i^*c_j T_j\delta_{ij} =|c_1|^2T_1+|c_2|^2T_2=3.2\,\mathrm{eV}.`$

求和遍历两种状态， $`i`$ 标记左边， $`j`$ 标记右边。左边的复共轭使保留下来的权重为 $`c_i^*c_i=|c_i|^2`$ ，也就是 0.8 和 0.2。这里用到了量子测量规则；只靠经典动能公式推不出概率规则。

**和上一节的区别：** 两个中心不同的 1s 轨道通常不正交，也不是动能本征态，不能在那道题里直接删去交叉项。

</details>

## 为什么动能和波函数的变化有关？

非相对论、无磁场时，动能等于动量平方除以两倍质量。对平面波做一次微分会提出波数，做两次就会提出波数的平方。

<details>
<summary>推导第一步：从德布罗意关系到动能算符</summary>

$`\displaystyle \psi_k(x)=Ae^{ikx},\quad p=\hbar k,\quad -i\hbar\frac{d\psi_k}{dx}=\hbar k\psi_k.`$

$`A`$ 为常数， $`i^2=-1`$ ， $`k`$ 是带方向符号的波数， $`|k|=2\pi/\lambda`$ ， $`\lambda`$ 是波长。 $`\hbar=h/(2\pi)`$ ， $`h`$ 是普朗克常数， $`p`$ 是动量。最后一步用到指数函数求导。平面波用于识别动量的作用方式，本身不在无限直线上归一化。

一般波包能分解为不同波数的平面波。于是位置表象中的动量和动能算符是：

$`\displaystyle \hat p=-i\hbar\frac{d}{dx},\qquad \hat T=\frac{\hat p^2}{2m}=-\frac{\hbar^2}{2m}\frac{d^2}{dx^2}.`$

$`m`$ 是电子质量。把 $`\hat p`$ 连续作用两次，带来两次求导；负号来自 $`(-i)^2=-1`$ 。

</details>

<details>
<summary>推导第二步：为什么二阶导数变成了一阶导数的模平方？</summary>

对光滑、在远处充分衰减的束缚态，分部积分一次：

$`\displaystyle \int_{-\infty}^{+\infty}\psi^*\psi''\,dx =[\psi^*\psi']_{-\infty}^{+\infty} -\int_{-\infty}^{+\infty}(\psi')^*\psi'\,dx.`$

一撇是对位置的一阶导数，两撇是二阶导数。方括号表示两端取值之差，在这里为零。最后一项的乘积是斜率的模平方。积分前面的负号与动能算符中的负号相消。

</details>

所以，对上面的一维束缚态：

```math
\boxed{\langle T\rangle=\frac{\hbar^2}{2m}
\int_{-\infty}^{+\infty}\left|\frac{d\psi}{dx}\right|^2 dx}
```

$`d\psi/dx`$ 描述波函数随位置的变化。积分要考虑**整个空间**；三维时还要把另外两个方向的导数模平方加进来，并对体积积分。不能把节面上的一点解释成“电子在那里跑得特别快”。

**这个积分里没有 L，宽度怎么会影响动能？** 宽度藏在波函数的形状里。可以先看[怎样量出 6 Å](04-localization.md#特征宽度-l-怎么量)，再跟着 [04A 的五步推导](04a-width-energy.md)算一遍：压到 3 Å 后，斜率模平方变为 8 倍，为什么动能只变为 4 倍？

**试着讲一句：** A node is a place where the wave function vanishes. Its slope there can still be large.

[UC Davis §7.3，动量算符](https://phys.libretexts.org/Courses/University_of_California_Davis/UCD%3A_Physics_9D__Modern_Physics/7%3A_Matter_Waves/7.3%3A_Operators_and_Observables) · [Atkins 等 §1.11，测量与期望值](https://web.stanford.edu/~oas/SI/QM/atkins_mqm_ch01.pdf#page=13) · [Tamvakis，习题 1.2(c)，分部积分](https://faculty.washington.edu/seattle/physics441/problems/Tamvakis.pdf#page=13)

[下一节：局域化为什么可能有利？](04-localization.md)
