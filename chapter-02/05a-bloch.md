[第二章目录](README.md) · 2.5A · [上一讲：从 N 个位置到能带](05-chain.md)

# 为什么不同 k 的 Bloch 态可以相加？

四个位置 A、B、C、D，只有**一个电子**。每个单独的 Bloch 态在四个轨道上的概率都是 25%。那能不能让电子在初始时刻只占据 A 轨道？

**能。相加的是波函数，不是波矢，也不是概率。** 每个波函数都给出 A、B、C、D 四个轨道的概率幅。把对应轨道的振幅相加，有些位置增强，有些位置抵消。最后才取模平方。

先看这三个结果。表中的百分数表示反复制备后，在同一时刻测量各局域轨道占据的概率。

| 怎样制备一个电子 | A | B | C | D |
|:---|---:|---:|---:|---:|
| 只取一个 Bloch 态 | 25% | 25% | 25% | 25% |
| 把下面的同相态和交替变号态等权相加 | 50% | 0% | 50% | 0% |
| 把本页选定相位的四个 Bloch 态等权相加 | 100% | 0% | 0% | 0% |

先读前三节，算出第二行。只想看最后一行，可以直接跳到[怎样只留下 A](#五怎样只留下-a)。

## 一、为什么波函数变成了四个数

先回忆[两个位置的例子](04-time.md#初态一从-a-出发)。把成键态和反键态写开，B 前面一正一负，正好消掉：

```math
\frac{\psi_++\psi_-}{\sqrt 2}
=\frac{(\phi_A+\phi_B)+(\phi_A-\phi_B)}{2}
=\phi_A .
```

$`\psi_+,\psi_-`$ 是两个能量本征态， $`\phi_A,\phi_B`$ 是正交归一的局域轨道。等号左右是**同一个态的两种写法**。换基底这个数学操作本身不会把电子从一个地方搬到另一个地方。

现在把局域轨道增加到四个。固定顺序 A、B、C、D，它们仍然正交归一。一个电子的空间波函数可以写成：

```math
\begin{aligned}
\Psi(x)&=c_A\phi_A(x)+c_B\phi_B(x)+c_C\phi_C(x)+c_D\phi_D(x)\\
&=\begin{pmatrix}\phi_A(x)&\phi_B(x)&\phi_C(x)&\phi_D(x)\end{pmatrix}
\begin{pmatrix}c_A\\c_B\\c_C\\c_D\end{pmatrix}.
\end{aligned}
```

x 是空间坐标。 $`\phi_A(x)`$ 是局域在 A 附近的基函数， $`c_A`$ 是它前面的系数。其余三项同理。固定基底后，写右边那一列数就足够了。**第一行是 A 轨道的系数，不是把 x 取成 A 的位置后算出的函数值。**

归一化要求四个概率加起来为 1。若四个振幅的大小都为 C，就有 $`4C^2=1`$ ，即 $`C=1/2`$ 。所以一列数前面的 1/2 是振幅的大小，每个轨道的概率才是 1/4。

## 二、晶格没变，为什么有四个 k

这次用[上一讲第五节](05-chain.md#五为什么带宽是四倍的-t)的**周期边界**，不是两端断开的开链。一个位置一个轨道，不计自旋。D 与 A 也相邻。

    编号 n       0       1       2       3       4
    位置         A ───── B ───── C ───── D ───── A
                                                 ↑
                                          回到原来的 A

晶格间距 a 决定势能的重复距离。波矢 k 标记的是**电子态每前进一格，振幅的相位改变多少**。在这组轨道的相位约定下，一个 Bloch 态满足：

```math
V(x+a)=V(x),\qquad c_{n+1}=e^{ika}c_n,\qquad c_n=\frac12 e^{ikna}.
```

V 是势能，n 是格点编号， $`i^2=-1`$ 。若 a 用 Å，k 就用 Å⁻¹，ka 是相邻相位差。我们把每个态在 A 上的系数都选成正实数 1/2。

走四步回到 A，振幅要回到原值。于是：

```math
c_4=c_0\ \Rightarrow\ e^{i4ka}=1
\ \Rightarrow\ 4ka=2\pi j
\ \Rightarrow\ k=\frac{j\pi}{2a}.
```

j 是整数。j 增加 4 时，k 增加 $`2\pi/a`$ ，每个格点多出的因子 $`e^{i2\pi n}`$ 都等于 1，所以只需四个不同的代表。下表用 $`+\pi/a`$ 表示上一讲的 $`-\pi/a`$ ，它们是同一个格点态，不重复计数。

| 波矢 k | 每一步乘以 | A | B | C | D |
|:---|:---:|---:|---:|---:|---:|
| 0 | +1 | +1 | +1 | +1 | +1 |
| $`\pi/a`$ | −1 | +1 | −1 | +1 | −1 |
| $`\pi/(2a)`$ | +i | +1 | +i | −1 | −i |
| $`-\pi/(2a)`$ | −i | +1 | −i | −1 | +i |

**表中 A 到 D 四列都省略了共同因子 1/2。** 例如第二行， $`e^{i\pi}=-1`$ ，从 A 出发每一步乘 −1，得到 +1、−1、+1、−1。负号表示相位差，概率仍是正的。

## 三、为什么相加后有两个位置消失了

取表中前两行。下标标记波矢，竖着的四个数依次对应 A、B、C、D：

```math
\Psi_0=\frac12\begin{pmatrix}1\\1\\1\\1\end{pmatrix},
\qquad
\Psi_{\pi/a}=\frac12\begin{pmatrix}1\\-1\\1\\-1\end{pmatrix}.
```

它们的内积是 $`(1-1+1-1)/4=0`$ ，各自的模长都是 1。把两个正交归一的态直接相加，模长平方为 2，所以再除以 $`\sqrt 2`$ 。

```math
\begin{aligned}
\Psi_{\mathrm{AC}}
&=\frac{\Psi_0+\Psi_{\pi/a}}{\sqrt2}\\
&=\frac{1}{2\sqrt2}
\begin{pmatrix}1+1\\1-1\\1+1\\1-1\end{pmatrix}
=\frac1{\sqrt2}\begin{pmatrix}1\\0\\1\\0\end{pmatrix}\\
&=\frac{\phi_A+\phi_C}{\sqrt2}.
\end{aligned}
```

$`\Psi_{\mathrm{AC}}`$ 是我们给这个初态起的名字。B 和 D 上的**振幅**抵消，A 和 C 各留下 $`1/\sqrt2`$ 。取模平方就得到开头第二行。

### 两个 k 各占一半，为什么不等于随机抽一个

只看 B。两种制备方式在测 k 时给出相同的 50% 和 50%，但在测局域轨道时结果不同：

```math
\begin{aligned}
P_B^{\rm coherent}
 &=\left|\frac{1}{\sqrt2}\left(\frac12-\frac12\right)\right|^2=0,\\
P_B^{\rm mixture}
 &=\frac12\left|\frac12\right|^2+\frac12\left|-\frac12\right|^2=\frac14 .
\end{aligned}
```

第一行是**相干叠加**：每次都制备同一个具有确定相对相位的态，先加振幅，再平方。第二行是**统计混合**：每次随机选一个 Bloch 态，分别算概率，再按抽取比例平均。两次不同实验的振幅不会互相抵消。

再做一个检查：把叠加式的加号换成减号，测 k 的概率仍然各半，但电子现在只会在 B 或 D 轨道上被测到。可见，**只告诉你两个 k 各占一半，还不足以确定电子的空间分布。**

## 四、为什么这样做不违反平移对称性

先分清两个问题：**什么是允许的量子态？什么是具有确定 k 的量子态？** 后者还多了一个要求：平移一次，所有分量必须一起乘上同一个相位。一般的电子态没有这个要求。

令 T 表示把波函数的自变量从 x 改成 x+a。上面两个 Bloch 态一个不变，另一个变号：

```math
T\Psi_0=\Psi_0,\qquad T\Psi_{\pi/a}=-\Psi_{\pi/a}.
```

对初态整体平移一次：

```math
T\Psi_{\mathrm{AC}}
=\frac{\Psi_0-\Psi_{\pi/a}}{\sqrt2}
=\frac{\phi_B+\phi_D}{\sqrt2}.
```

原来只占 A、C，平移后只占 B、D。乘一个共同相位不可能把概率从 0 变为 1/2。所以这个态没有唯一的 k，既不能把两个 k 相加，也不能把它们的平均数当成测量结果。

**晶格的平移对称性保证平移后的态服从同一套运动方程，不要求每个初态平移后仍是自己。** 这也不表示晶格已经畸变或出现了自发电荷有序。

### 能量不同也能相加吗

可以。量子叠加原理允许我们在同一个单电子态空间里选取归一化的线性组合。再检查它怎样随时间演化：若两个含时解 u、v 都满足同一个含时薛定谔方程，那么

```math
\begin{aligned}
i\hbar\frac{\partial}{\partial\tau}(\alpha u+\beta v)
&=\alpha i\hbar\frac{\partial u}{\partial\tau}
+\beta i\hbar\frac{\partial v}{\partial\tau}\\
&=\alpha\hat H u+\beta\hat H v\\
&=\hat H(\alpha u+\beta v).
\end{aligned}
```

$`\tau`$ 是时间， $`\hbar`$ 是约化普朗克常数， $`\hat H`$ 是共同的哈密顿算符。 $`\alpha,\beta`$ 是不随时间改变的复系数；若 u 和 v 正交归一，就取 $`|\alpha|^2+|\beta|^2=1`$ 。最后一步用到了算符的线性。

相加后依然是**含时方程的解**，却不一定是**定态方程的本征态**。例如这里的两个能量是 $`E_0=\varepsilon-2t`$ 和 $`E_{\pi/a}=\varepsilon+2t`$ 。 $`\varepsilon`$ 是各格点相同的在位能， $`-t`$ 是相邻矩阵元，取 $`t>0`$ 。两个分量的能量不同，不能把同一个能量从两项中提出来。

## 五、怎样只留下 A

把第二节表中的四行一起加。每个 Bloch 态本身带一个 1/2；四个正交归一态等权叠加还要再乘一个 1/2。所以每一行的总因子是 1/4。

```math
\begin{aligned}
&\frac12\left(\Psi_0+\Psi_{\pi/a}
+\Psi_{\pi/(2a)}+\Psi_{-\pi/(2a)}\right)\\
&\quad=\frac14\begin{pmatrix}
1+1+1+1\\
1-1+i-i\\
1+1-1-1\\
1-1-i+i
\end{pmatrix}
=\begin{pmatrix}1\\0\\0\\0\end{pmatrix}
=\phi_A .
\end{aligned}
```

四个态在 A 上同相，另外三个位置都抵消了。**在这个初始时刻，测局域轨道一定得到 A，换一批相同初态测 k 则四种结果各占 25%。** 这两个概率表回答的是不同问题。

### 推广到第 m 个格点

对 N 个格点的周期链，若希望在 m 处同相，就把每个 Bloch 态先乘以 $`e^{-ikma}`$ ，抵消它在 m 处原有的相位：

```math
\Psi_k=\frac1{\sqrt N}\sum_{n=0}^{N-1}e^{ikna}\phi_n,
\qquad
\phi_m=\frac1{\sqrt N}\sum_k e^{-ikma}\Psi_k .
```

n 遍历格点，m 是目标格点，k 遍历 N 个互不等价的允许波矢。左右采用相反的指数符号。这对公式就是本模型中的离散傅里叶变换和逆变换。

把左式代入右式，观察第 n 个局域轨道前的系数：

```math
c_n=\frac1N\sum_{j=0}^{N-1}e^{2\pi i j(n-m)/N}
=\begin{cases}1,& n=m,\\0,& n\ne m.\end{cases}
```

这里用 $`k=2\pi j/(Na)`$ 。当 n=m 时，N 项全是 1。否则，令 $`z=e^{2\pi i(n-m)/N}`$ ，就有 $`z\ne1`$ 但 $`z^N=1`$ 。等比求和得到 $`(1-z^N)/(1-z)=0`$ 。这就是四格点算例中相消的普遍原因。

## 六、初始时刻只占 A 和 C，之后呢

回到第三节的**两态叠加**，不是刚才的四态叠加。每个能量分量带自己的时间相位。以 A、B 为例：

```math
\begin{aligned}
c_A(\tau)&=\frac{e^{-iE_0\tau/\hbar}+e^{-iE_{\pi/a}\tau/\hbar}}{2\sqrt2},\\
c_B(\tau)&=\frac{e^{-iE_0\tau/\hbar}-e^{-iE_{\pi/a}\tau/\hbar}}{2\sqrt2}.
\end{aligned}
```

两式只差一个符号。初始时刻两个指数都是 1，因此 B 上完全抵消。代入能量，提取共同相位 $`e^{-i\varepsilon\tau/\hbar}`$ 。令 $`\theta=2t\tau/\hbar`$ ，剩下的两项是 $`e^{i\theta}`$ 和 $`e^{-i\theta}`$ 。它们的和为 $`2\cos\theta`$ ，差为 $`2i\sin\theta`$ 。取模平方得到：

```math
P_A=P_C=\frac12\cos^2\!\left(\frac{2t\tau}{\hbar}\right),
\qquad
P_B=P_D=\frac12\sin^2\!\left(\frac{2t\tau}{\hbar}\right).
```

P 是相应轨道的占据概率。四项之和始终为 1。第一次完全转到 B、D 时，余弦的角度为 $`\pi/2`$ ，即 $`\tau=\pi\hbar/(4t)`$ 。这是两组格点之间的概率振荡，不是沿一个方向的净电流。

为什么这里没有把两个 k 相加，却在干涉公式里看见 k 的差？因为取模平方要把一个振幅的复共轭乘上另一个振幅。只看空间因子：

```math
\left(e^{ik_1na}\right)^* e^{ik_2na}
=e^{-ik_1na}e^{ik_2na}=e^{i(k_2-k_1)na}.
```

星号表示复共轭。 $`k_2-k_1`$ 决定两项的相对相位逐格怎样变，不是新态唯一的波矢。若把 t 降到零，这条带所有 k 的能量相同，时间相位成了共同因子，任何初始分布都保持不变。这是本章模型中最简单的平带极限。

**一句英文：** We add the probability amplitudes of different Bloch states, not their wave vectors. Their relative phases determine where they interfere constructively or destructively.

**核对出处：** [《费曼物理学讲义》第三卷 6–1，式 (6.1) 至 (6.4)](https://www.feynmanlectures.caltech.edu/III_06.html) 讲基底间的振幅变换；[第三卷 13–3，图 13–5 前后](https://www.feynmanlectures.caltech.edu/III_13.html) 讲不同 k 的晶格态如何叠加、干涉并随时间演化。上面的四格点表和概率是按本章模型推算的教学例子，不是教材中的实验数据。

[回到 2.5：能带和带宽](05-chain.md) · [下一页：第二章复习与推导索引](review.md)
