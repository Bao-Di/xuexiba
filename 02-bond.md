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

<details>
<summary>为什么前面的系数通常不是 1/√2？怎样求两个能量？</summary>

两个归一化的实 1s 轨道在空间中重叠。先计算重叠积分，再归一化：

$`\displaystyle S=\int\phi_A\phi_B\,dV,\qquad \Psi_\pm=\frac{\phi_A\pm\phi_B}{\sqrt{2(1\pm S)}}.`$

$`S`$ 是无量纲的重叠积分， $`dV`$ 是微小体积。展开分子的平方再积分，两个单独的平方项各给 1，交叉项给 $`\pm2S`$ ，因此要除以上面的平方根。也正因为有交叉项，不能把这里的两个系数模平方直接当作原子占有概率。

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
