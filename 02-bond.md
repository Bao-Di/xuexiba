[学习吧 · 目录](README.md) · 02 / 06

# 分开写两个轨道，会不会漏掉一个核？

**不会，前提是计算能量时用的是两个核同时存在的方程。** 想清楚这一点，先把“物理环境”和“我们拿什么函数描述电子”分成两行看。

## 物理环境：两个质子始终同时吸引电子

固定两个质子，相距 $`R`$ ，暂时不算核的运动。一个电子的薛定谔方程是：

$$
\underbrace{\left(\hat T-\frac{K}{r_A}-\frac{K}{r_B}\right)}_{\hat H_e}\Psi
=E_e\Psi,\qquad K=\frac{e^2}{4\pi\varepsilon_0}.
$$

$`\hat T`$ 是电子动能算符， $`r_A,r_B`$ 是电子位置到两核的距离。 $`e`$ 是元电荷的大小， $`\varepsilon_0`$ 是真空介电常数。两个负号表示吸引。 $`\hat H_e`$ 是电子哈密顿算符， $`\Psi`$ 是待求的空间波函数， $`E_e`$ 是对应的电子能量。若距离用 Å， $`K`$ 约为 14.4 eV·Å。

即便电子云主要集中在 A 附近，B 的吸引项也没有消失。比较不同核间距时，还要加上核间排斥能 $`+K/R`$ 。

## 近似在哪里？

我们只选两个已知的氢原子 1s 轨道，尝试组合出分子轨道：

$$
\Psi \approx c_A\phi_A+c_B\phi_B.
$$

$`\phi_A,\phi_B`$ 分别以 A、B 为中心，叫作基函数； $`c_A,c_B`$ 是待求的无量纲系数。这就是原子轨道线性组合（linear combination of atomic orbitals，LCAO）。

只有两个固定形状的函数，未必能描述电子云的一切变形。我们限制的是**可以尝试的波函数形状**。求基态时，在这些组合中寻找平均总能量最低的那个。一般不能把它代进去就假定薛定谔方程在每一点精确成立。

## 加号和减号是怎样出现的？

两个核相同、没有外场。以两个同号的 1s 轨道为起点，左右翻转会交换 A 和 B。利用[上节](01-wave.md)的结论：

| 对称性 | 系数关系 | 中点 M |
|:---|:---|:---|
| 翻转后不变 | $`c_A=c_B`$ | 两个贡献相加 |
| 翻转后整体变号 | $`c_A=-c_B`$ | 两个贡献抵消 |

这两个解在**同一个核间距**下都存在。反对称态不只在 M 处为零，整个核间垂直平分面上的两项都抵消，这个面叫节面（nodal plane）。

## 重叠积分 S

**S 是要算出来的量。** 先给定两个原子轨道的形状和核间距，就能算 S。即使还不知道组合系数，也能完成这一步。

### 1. 两个系数去哪了？

先保留 $`c_A,c_B`$ ，不要求它们相等。这里两个 1s 轨道都已分别归一化，波函数和系数都取实数。把组合波函数平方，要求在整个空间找到这个电子的总概率为 1：

$$
\begin{aligned}
1 &= \int (c_A\phi_A+c_B\phi_B)^2\,dV \\
  &= c_A^2\underbrace{\int\phi_A^2\,dV}_{1}
   + c_B^2\underbrace{\int\phi_B^2\,dV}_{1}
   + 2c_Ac_B\underbrace{\int\phi_A\phi_B\,dV}_{S}.
\end{aligned}
$$

$`dV=dx\,dy\,dz`$ 是一小块空间体积。每个积分都遍及整个三维空间。前两项的积分各为 1。第三项来自完全平方公式中的交叉项；系数不随位置改变，所以能提到积分号外。

**我们把剩下的轨道乘积积分叫作重叠积分（overlap integral）。** 一般定义和本例的归一化条件分别是：

$$
S\equiv\int\phi_A^*(\mathbf r)\phi_B(\mathbf r)\,dV,\qquad
1=c_A^2+c_B^2+2c_Ac_BS.
$$

$`\mathbf r`$ 是空间中的同一个位置。星号表示复共轭，这里的实 1s 轨道取共轭后不变。右式采用上面说的实数条件。**S 只描述所选的两个轨道， $`2c_Ac_BS`$ 才是它们在这个组合里的交叉贡献。** S 没有单位，不是电子落在两核之间的概率。

### 2. 已知核间距，怎么把 S 算成一个数？

    A ----------- M ----------- B
    |<----------- R ----------->|

$`R`$ 是两个核之间的固定距离。积分时，取样点在空间各处移动，它到 A、B 的距离 $`r_A,r_B`$ 随之改变。只有在正中点 M，两个距离才都等于 $`R/2`$ 。

沿用[第一节的氢原子基态](01-wave.md)，把同样的 1s 轨道分别放在两个核上：

$$
\phi_A(\mathbf r)=\frac{e^{-r_A/a_0}}{\sqrt{\pi a_0^3}},
\qquad
\phi_B(\mathbf r)=\frac{e^{-r_B/a_0}}{\sqrt{\pi a_0^3}}.
$$

$`a_0\approx0.529`$ Å是玻尔半径；这里指数函数的底 $`e`$ 是自然常数。把两个分母相乘、指数相加，得到：

$$
S(R)=\frac{1}{\pi a_0^3}\iiint_{\mathbb R^3}e^{-(r_A+r_B)/a_0}\,dx\,dy\,dz .
$$

三重积分表示在每个位置先乘两个波函数，再把所有小体积的贡献加起来。积分的体积单位与前面的 $`1/a_0^3`$ 相消。对这两个固定形状的氢 1s 轨道，积分的[解析结果](https://chem.libretexts.org/Bookshelves/Physical_and_Theoretical_Chemistry_Textbook_Maps/Supplemental_Modules_%28Physical_and_Theoretical_Chemistry%29/Quantum_Mechanics/11%3A_Molecules/Overlap_Integral)是：

$$
\boxed{S(R)=e^{-q}\left(1+q+\frac{q^2}{3}\right)},\qquad q=\frac{R}{a_0}.
$$

$`q`$ 表示核间距是玻尔半径的多少倍。这个简式不能直接套到不同形状的轨道上，例如 Bi 6s 和 O 2p。

**算一次：** 取 $`R=2a_0\approx1.06`$ Å，即下方能量表的第二行。此时 $`q=2`$ ，所以 $`S=e^{-2}(1+2+4/3)\approx0.58645`$ 。它是从距离算出的结果，不是先假定一个 S 再去调系数。

<details>
<summary>选读：三重积分怎么变成上面的一行式子？</summary>

两个轨道的乘积只取决于到两核的**距离之和**。令 $`t=r_A+r_B`$ 。把所有距离之和相同的点放在一起，得到以 A、B 为焦点的椭球面。最小的 $`t`$ 是核间距 $`R`$ 。

椭球的长半轴为 $`t/2`$ ，另两条半轴均为 $`\sqrt{t^2-R^2}/2`$ 。由椭球体积公式得到：

$`\displaystyle V(t)=\frac{\pi}{6}t(t^2-R^2),\qquad dV=\frac{\pi}{6}(3t^2-R^2)\,dt.`$

$`V(t)`$ 是椭球包围的体积，这里的 $`dV`$ 是相邻两层椭球面之间的薄壳体积。每层内的轨道乘积近似相同，就可以按薄壳从内向外累加。

把 $`u=t/a_0`$ 作为无量纲的积分变量，下限变成 $`q=R/a_0`$ ：

$`\displaystyle S=\frac16\int_q^\infty (3u^2-q^2)e^{-u}\,du.`$

分部积分两次得到 $`\int_q^\infty u^2e^{-u}\,du=(q^2+2q+2)e^{-q}`$ ，而 $`\int_q^\infty e^{-u}\,du=e^{-q}`$ 。代回上式：

$`\displaystyle S=\frac{3(q^2+2q+2)-q^2}{6}e^{-q}=\left(1+q+\frac{q^2}{3}\right)e^{-q}.`$

</details>

### 3. 算出 S 之后怎么用？

先用对称性确定两项的**比例**，再用归一化条件确定它们的**大小**。将上面的比例分别代入 $`1=c_A^2+c_B^2+2c_Ac_BS`$ ：

| 组合 | 原来的两个系数 | 归一化条件 | 取上例的 S |
|:---|:---|:---|:---|
| 成键 | $`c_A=c_B=N_+`$ | $`2N_+^2(1+S)=1`$ | $`N_+\approx0.5614`$ |
| 反键 | $`c_A=N_-,\ c_B=-N_-`$ | $`2N_-^2(1-S)=1`$ | $`N_-\approx1.0996`$ |

因此两种归一化的分子轨道为：

$$
\Psi_\pm=N_\pm(\phi_A\pm\phi_B),\qquad
N_\pm=\frac{1}{\sqrt{2(1\pm S)}}.
$$

成键态两处都取加号，反键态两处都取减号。两个系数没有消失，只是把它们共有的大小提到了括号外。两个核很远时， $`S\to0`$ ，这时两个归一化系数才都趋近 $`1/\sqrt2`$ 。

<details>
<summary>自测：反键系数 1.0996 大于 1，是不是概率超过了 100%？</summary>

不是。反键组合的两项互相抵消，未归一化时的模平方积分只有 $`2(1-S)\approx0.8271`$ 。因此要把整个波函数放大一些，平方积分才能回到 1。两个 1s 轨道并不正交，不能直接把两个系数的平方分别当作占据 A、B 的概率。

极限检查：当两个中心完全重合时， $`S=1`$ ，两个相同函数相减只剩零函数，不能再用上式归一化成反键轨道。

</details>

<details>
<summary>有了 S，还需要什么才能计算成键和反键能量？</summary>

用同一个双核哈密顿算符计算两种组合的平均能量：

$`\displaystyle H_{ij}=\int\phi_i\hat H_e\phi_j\,dV,\qquad U_\pm(R)=\frac{H_{AA}\pm H_{AB}}{1\pm S}+\frac{K}{R}.`$

$`i,j`$ 取 A 或 B。 $`H_{ij}`$ 是能量矩阵元，单位 eV； $`\hat H_e`$ 作用于右侧的轨道。利用左右等价及实函数，两个对角项相等、两个交叉项也相等。 $`U_\pm`$ 是包括核间排斥的总能量。注意，**连 $`H_{AA}`$ 里也包含核 B 的吸引**。

</details>

## 到底能不能结合，怎么看？

把相距无穷远的氢原子加一个质子的能量定为零。下面是按 [Ackland §7.3 的双 1s 轨道公式](https://phys.libretexts.org/Bookshelves/Quantum_Mechanics/Quantum_Physics_%28Ackland%29/07%3A_Hydrogen_ion_and_Covalent_Bonding/7.03%3A_The_Electronic_Ground_State)计算的模型值，**不是实验键长或实验能量**。

| 核间距（Å） | 相加态（eV） | 相减态（eV） |
|---:|---:|---:|
| 0.53 | +5.76 | +28.45 |
| 1.06 | −1.46 | +9.23 |
| 1.32 | −1.76 | +5.70 |
| 2.12 | −1.00 | +1.50 |
| 无穷远 | 0 | 0 |

从表底向上读。相加态先降低，靠得过近又升高；曲线在有限距离有低于分离极限的最低点，称为成键态（bonding）。相减态在这个模型中没有这样的最低点，称为反键态（antibonding）。所以**不是两个核越近越好**。换成有正负叶瓣的 p 轨道时，也不能只看纸上的加减号就认定成键。

**试着讲一句：** We approximate the electron's wave function with two atomic orbitals, but we include both nuclei when we calculate the energy.

[教材：Zielinski 等 §10.4，式 10.13–10.23 和图 10.4.1](https://chem.libretexts.org/Bookshelves/Physical_and_Theoretical_Chemistry_Textbook_Maps/Book%3A_Quantum_States_of_Atoms_and_Molecules_%28Zielinksi_et_al%29/10%3A_Theories_of_Electronic_Molecular_Structure/10.04%3A_The_Case_of_H)（教材把核间排斥写在算符里，这里在最后加一次。）

[下一节：平均动能为什么和斜率有关？](03-energy.md)
