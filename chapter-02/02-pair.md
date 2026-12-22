[第二章目录](README.md) · 2.2 · [上一讲：投影与跳跃积分](01-projection.md)

# 两个位置：怎样从 t 算出两个能级？

上一讲给了计算规则，现在把它真正用起来。假设 A、B 等价，原位能量都是 −10 eV，相邻耦合写作 −1 eV。**为什么只改变两部分之间的正负号，就会得到 −11 eV 和 −9 eV？**

## 一、什么是特征向量和特征值

想先看符号推导、暂时不代数字？从[两列系数怎样填进矩阵](01b-basis.md#把两列填回去)开始，再看[把算符逐项作用在成键和反键波函数上](01b-basis.md#五对应的能量究竟是怎么算出来的)。

把一个波函数写成两个系数。对它作用一次哈密顿量后，有些组合会改变 A、B 之间的比例，有些不会：

```math
\hat H_2\Psi=E\Psi
\quad\Longleftrightarrow\quad
\begin{pmatrix}\varepsilon&-t\\-t&\varepsilon\end{pmatrix}
\begin{pmatrix}c_A\\c_B\end{pmatrix}
=E\begin{pmatrix}c_A\\c_B\end{pmatrix}.
```

$`\Psi=c_A\phi_A+c_B\phi_B`$ 。 $`\varepsilon`$ 是共同原位能量， $`t>0`$ 是耦合参数。若非零的系数列作用后只乘上同一个数 E，这列系数就是**特征向量**，E 是**特征值**。在这里它们给出能量本征态和本征能量。无需先学行列式。

试乘两个未经归一化的向量，矩阵里的数字单位为 eV：

```math
\begin{aligned}
\begin{pmatrix}-10&-1\\-1&-10\end{pmatrix}
\begin{pmatrix}1\\1\end{pmatrix}
&=\begin{pmatrix}-11\\-11\end{pmatrix}
=-11\begin{pmatrix}1\\1\end{pmatrix},\\
\begin{pmatrix}-10&-1\\-1&-10\end{pmatrix}
\begin{pmatrix}1\\-1\end{pmatrix}
&=\begin{pmatrix}-9\\9\end{pmatrix}
=-9\begin{pmatrix}1\\-1\end{pmatrix}.
\end{aligned}
```

第一行的两个分量同号，第二行反号。两种输入都保持了各自的比例。相比之下，只给 B 输入，输出是 (−1,−10)，与输入 (0,1) 不成比例，所以 B 本身不是能量本征态。

## 二、不猜答案也能求出来

把第一条矩阵等式拆成两行：

```math
\begin{aligned}
\varepsilon c_A-tc_B &= E c_A,\\
-tc_A+\varepsilon c_B &= E c_B.
\end{aligned}
```

每一行都在说：这个位置自己的贡献，加上来自邻居的贡献，等于能量 E 乘以这里的系数。

把两式相加，再用第一式减第二式：

```math
\begin{aligned}
(\varepsilon-t-E)(c_A+c_B)&=0,\\
(\varepsilon+t-E)(c_A-c_B)&=0.
\end{aligned}
```

每行两个因子的乘积为零，至少有一个因子为零。 $`c_A+c_B`$ 和 $`c_A-c_B`$ 不可能同时为零，否则整个波函数消失。且 t 非零，E 不可能同时等于两个不同的数。

1. 若和不为零，第一行要求 $`E=\varepsilon-t`$ 。第二行前面的因子变为 2t，所以差为零，即 $`c_A=c_B`$ 。
2. 若差不为零，第二行要求 $`E=\varepsilon+t`$ 。第一行前面的因子变为 −2t，所以和为零，即 $`c_A=-c_B`$ 。

确定比例后还要确定大小。两种情况都有：

```math
1=|c_A|^2+|c_B|^2=2|c_A|^2
\quad\Rightarrow\quad |c_A|=|c_B|=\frac{1}{\sqrt2}.
```

这里没有第一章中的 S 交叉项，因为 A、B 是正交局域轨道。选 A 的系数为正实数，只是在选择整体相位。

```math
\begin{aligned}
\psi_+&=\frac{\phi_A+\phi_B}{\sqrt2},
& E_+&=\varepsilon-t,\\
\psi_-&=\frac{\phi_A-\phi_B}{\sqrt2},
& E_-&=\varepsilon+t .
\end{aligned}
```

下标 ± 表示**波函数是加还是减**。在本章固定的轨道相位和 −t 约定下，相加态低、相减态高。分别称为成键组合和反键组合。真实分子是否稳定还要比较不同核间距下的总能量，包括核间排斥。

## 三、两边占据各半，为什么能量不同

两个解测到 A 或 B 的概率都各为一半。区分它们的是相对相位。直接把任意归一化态代入能量期望值：

```math
\begin{aligned}
\langle H_2\rangle
&=c_A^*(\varepsilon c_A-tc_B)
+c_B^*(-tc_A+\varepsilon c_B)\\
&=\varepsilon(|c_A|^2+|c_B|^2)-t(c_A^*c_B+c_B^*c_A)\\
&=\varepsilon-2t\,\mathrm{Re}(c_A^*c_B).
\end{aligned}
```

星号表示复共轭， $`\mathrm{Re}`$ 表示取实部。两个交叉项互为复共轭，相加等于两倍实部。两端的概率没有保留这个相位信息。

| 初始状态 | A 的概率 | B 的概率 | 交叉乘积的实部 | 平均能量 |
|:---|---:|---:|---:|---:|
| 同相成键态 | 1/2 | 1/2 | +1/2 | −11 eV |
| 反相反键态 | 1/2 | 1/2 | −1/2 | −9 eV |
| 只在 A | 1 | 0 | 0 | −10 eV |

最后一行的 −10 eV 是平均值，并不是第三个能级。将两个归一化解相加得 $`\phi_A=(\psi_++\psi_-)/\sqrt2`$ ，所以测能量会以各一半概率得到 −11 eV 或 −9 eV。

## 四、怎样用能级分裂反推 t

```math
\begin{aligned}
\Delta E&=E_--E_+=(\varepsilon+t)-(\varepsilon-t)=2t,\\
t&=\frac{\Delta E}{2},\qquad
\varepsilon=\frac{E_++E_-}{2}.
\end{aligned}
```

$`\Delta E`$ 表示上、下两个能级之差。先相减消去共同的原位能量，再相加消去耦合。若不指定哪个组合更低，能级差给出的是 $`2|t|`$ 。

| t（eV） | 低能级（eV） | 高能级（eV） | 能级差（eV） |
|---:|---:|---:|---:|
| 0 | −10 | −10 | 0 |
| 0.1 | −10.1 | −9.9 | 0.2 |
| 0.5 | −10.5 | −9.5 | 1 |
| 1 | −11 | −9 | 2 |
| 2 | −12 | −8 | 4 |

当 t = 0 且两个位置等价，任何线性组合都是同一能量的本征态。可以选两个正交的基底态，不能说这时只允许相加和相减两种写法。

## 五、如果 A 和 B 不等价呢

这一步用来避免把任意两个实验峰的间距除以 2 就叫作 t。设两处的原位能量不同。将 E 移到左边：

```math
(\varepsilon_A-E)c_A=tc_B,\qquad
(\varepsilon_B-E)c_B=tc_A.
```

$`\varepsilon_A,\varepsilon_B`$ 分别是两个位置的原位能量。第一式乘以第二式左侧的能量因子，再代入第二式：

```math
(\varepsilon_B-E)(\varepsilon_A-E)c_A
=t(\varepsilon_B-E)c_B=t^2 c_A.
```

当 t 非零，若 $`c_A=0`$ ，第一式就迫使 $`c_B=0`$ ，不符合归一化。因此可约掉 $`c_A`$ 。定义平均值和半差来配方：

```math
\bar\varepsilon=\frac{\varepsilon_A+\varepsilon_B}{2},
\qquad \delta=\frac{\varepsilon_A-\varepsilon_B}{2}.
```

于是 $`\varepsilon_A=\bar\varepsilon+\delta`$ ， $`\varepsilon_B=\bar\varepsilon-\delta`$ 。利用平方差公式：

```math
\begin{aligned}
(\bar\varepsilon-E)^2-\delta^2&=t^2,\\
E_{\rm low,high}&=\bar\varepsilon\mp\sqrt{t^2+\delta^2},\\
\Delta E&=2\sqrt{t^2+\delta^2}.
\end{aligned}
```

low 取减号、high 取加号。这里的 $`\delta`$ 是能量差的一半，不是整个差。取两处分别为 −9 和 −11 eV，t 为 1 eV，间距为 $`2\sqrt2`$ eV，不再是 2 eV。甚至 t 为零时，两个原位能量的差也能产生两个不同能级。

**一句英文：** For two equivalent sites, the level splitting is twice the magnitude of the hopping matrix element.

**核对出处：** [Feynman 第三卷第 9 章，式 9.1 至 9.9](https://www.feynmanlectures.caltech.edu/III_09.html) 用氨分子的两个构型讨论同样的二态数学。本章只借用二态模型，并不把氨分子的实验数据当作电子跳跃参数。

[下一讲：多一个位置，为什么会多出一个非键态？](03-three.md)
