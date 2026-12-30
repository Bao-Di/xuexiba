[学习吧](../README.md) · [第二章](README.md) · 2.1B 对话复习

# 矩阵从哪来？为什么换一组基底？

**我们想问：把电子制备在 A，等一段时间，再测量它是否占据 B，概率是多少？** 求能量时可以一直用原来两个氢原子轨道。想把「占据 A」和「占据 B」作为一次测量的两个互斥结果，就得先说清楚这两个状态怎么选。

第一次只读前三节。会把矩阵拆回两行方程、会解释为什么换基，就可以停。下一次从[给定波函数，算出对应能量](#五对应的能量究竟是怎么算出来的)接着读。

## 一、先有两行方程，才有矩阵

先不谈电子。把两个数 x、y 代进两条式子，得到 u、v：

```math
\begin{aligned}
ax+by&=u,\\
cx+dy&=v.
\end{aligned}
```

第一行的系数依次是 a、b，第二行是 c、d。保持顺序，把四个系数抄成两行，这张表就是矩阵（matrix）：

```math
\begin{pmatrix}a&b\\c&d\end{pmatrix}
\begin{pmatrix}x\\y\end{pmatrix}
=\begin{pmatrix}ax+by\\cx+dy\end{pmatrix}
=\begin{pmatrix}u\\v\end{pmatrix}.
```

读第一行时，a 乘 x，b 乘 y，再相加。读第二行时，换成 c 和 d，仍然乘同一对 x、y。**写成矩阵没有增加任何条件。**

反过来，只让第一个输入为 1、第二个为 0，看看输出：

```math
\begin{pmatrix}a&b\\c&d\end{pmatrix}
\begin{pmatrix}1\\0\end{pmatrix}
=\begin{pmatrix}a\\c\end{pmatrix}.
```

这就是第一列。换成只输入第二项，就会读到第二列。等一下要用这条规则读哈密顿矩阵。

## 二、不换基底，薛定谔方程怎样变成两张表

固定两个等价的核，考虑一个电子。取两个氢原子的实 1s 轨道，它们分别归一化、形状相同，中心不同。先写：

```math
\Psi=d_A\chi_A+d_B\chi_B,\qquad
S=\int\chi_A^*\chi_B\,dV .
```

这里的**基底**（basis）就是一组选来表示其他函数的、彼此独立的已知函数。本模型用 $`\chi_A,\chi_B`$ 这两条； $`d_A,d_B`$ 是描述这个电子态的系数。 $`S`$ 是两轨道的重叠积分，这里介于 0 与 1 之间。星号是复共轭， $`dV`$ 是体积元。所有空间积分都遍及三维全空间。

我们要解的是 $`\hat H\Psi=E\Psi`$ 。只保留两个轨道是近似，不能指望这个等式在空间中每一点都精确成立。我们要求它在两个选定方向上都成立：对方程左右两边乘上同一条轨道的复共轭，再积分。这叫**投影**。

### 先用 A 读一遍

```math
\begin{aligned}
&\int\chi_A^*\hat H\Psi\,dV=E\int\chi_A^*\Psi\,dV,\\[4pt]
&d_A\int\chi_A^*\hat H\chi_A\,dV
+d_B\int\chi_A^*\hat H\chi_B\,dV\\
&\quad=E\left(d_A\int\chi_A^*\chi_A\,dV
+d_B\int\chi_A^*\chi_B\,dV\right).
\end{aligned}
```

$`\hat H`$ 是同时包含两个核吸引势的电子哈密顿算符，E 是要找的能量。第二行只是把 $`\Psi`$ 换成两项之和。系数不随空间位置变化，可以移到积分外。

四个积分从左到右，分别记作：

| 左边乘什么 | 右边算什么 | 积分结果 |
|:---|:---|:---|
| $`\chi_A^*`$ | $`\hat H\chi_A`$ | $`\alpha`$ ，能量 |
| $`\chi_A^*`$ | $`\hat H\chi_B`$ | $`\beta`$ ，能量 |
| $`\chi_A^*`$ | $`\chi_A`$ | 1，自身已归一化 |
| $`\chi_A^*`$ | $`\chi_B`$ | S，两条轨道不正交 |

因此第一行是 $`\alpha d_A+\beta d_B=E(d_A+Sd_B)`$ 。这里的 $`\alpha,\beta`$ 就是 [2.1](01-projection.md#换基后为什么耦合还在) 的 $`K_{AA},K_{AB}`$ ，也记作 d、v。没有下标的 d 是能量，带下标的 $`d_A,d_B`$ 是无量纲系数。

### 再用 B 读一遍

```math
\begin{aligned}
\int\chi_B^*\hat H\Psi\,dV
 &=E\int\chi_B^*\Psi\,dV,\\
\beta d_A+\alpha d_B&=E(Sd_A+d_B).
\end{aligned}
```

现在换成 B 读，遇到 A 时是交叉项，遇到 B 时是自身项。左右等价使两个自身能量相同；这里取实轨道、实对称的哈密顿矩阵，所以两个交叉能量也相同。

### 把两行并排核对

```math
\begin{aligned}
\alpha d_A+\beta d_B&=E(1d_A+Sd_B),\\
\beta d_A+\alpha d_B&=E(Sd_A+1d_B).
\end{aligned}
```

按第一节的规则，左边抄一次系数，右边先提出 E，再抄一次系数：

```math
\underbrace{\begin{pmatrix}\alpha&\beta\\\beta&\alpha\end{pmatrix}}_{\mathbf K}
\begin{pmatrix}d_A\\d_B\end{pmatrix}
=E\underbrace{\begin{pmatrix}1&S\\S&1\end{pmatrix}}_{\mathbf S}
\begin{pmatrix}d_A\\d_B\end{pmatrix}.
```

左表 $`\mathbf K`$ 记录带有 $`\hat H`$ 的四个积分，单位为能量。右表 $`\mathbf S`$ 记录没有 $`\hat H`$ 的四个积分，没有单位。**右边为什么也有一张表？** 因为拿 A 去读整个波函数时，B 那一项也留下了 $`Sd_B`$ 。

**到这里已经可以求能量。** 代入同号和反号的两种组合，两行都给出同样的条件：

```math
\begin{aligned}
d_B=d_A:\quad &\alpha+\beta=E_+(1+S)
 &&\Rightarrow E_+=\frac{\alpha+\beta}{1+S},\\
d_B=-d_A:\quad &\alpha-\beta=E_-(1-S)
 &&\Rightarrow E_-=\frac{\alpha-\beta}{1-S}.
\end{aligned}
```

每行都约去了非零的 $`d_A`$ 。为什么试这两种？把原来两条方程相加就能提出 $`d_A+d_B`$ ，相减就能提出 $`d_A-d_B`$ ，所以这两种组合各自单独满足一条能量方程。

## 三、能量已经算出来了，为什么还要换基底

做一个检查。把电子制备成原始 A 轨道，即 $`\Psi=\chi_A`$ 。此时展开系数是 $`d_A=1,d_B=0`$ 。现在分别问两个问题：

```math
\begin{aligned}
P(\chi_A)&=\left|\int\chi_A^*\Psi\,dV\right|^2=1,\\
P(\chi_B)&=\left|\int\chi_B^*\Psi\,dV\right|^2=S^2.
\end{aligned}
```

第一行问「是不是 A 这个态」，第二行问「是不是 B 这个态」。第二行虽然 $`d_B=0`$ ，答案却不为零。**这是两批相同制备上做的两种是非测量，不能把两行加成一次二选一的概率。** 没有违反概率守恒，电子也没有在零时间内跳走。

换个角度，直接把整个态归一化：

```math
1=\int|\Psi|^2dV
=|d_A|^2+|d_B|^2+2S\,\mathrm{Re}(d_A^*d_B).
```

最后一项是交叉项，Re 表示实部。原始系数的模平方之和通常不等于 1。要把两个**轨道占据**定义为互斥且完备的两种结果，我们选择正交归一的局域轨道 $`\phi_A,\phi_B`$ 。这是在定义要测的两个态，不是把原来的 S 改成零。

| 要回答的问题 | 用哪组函数方便 |
|:---|:---|
| 两个原子靠近，原始轨道有多少重叠？ | $`\chi_A,\chi_B`$ ，保留 S |
| 可能测到哪些能量？ | $`\psi_+,\psi_-`$ ，每一条有确定的能量 |
| 现在测 A、B 轨道的占据，各有多大概率？ | $`\phi_A,\phi_B`$ ，两种结果互斥 |

三个问题使用同一个两轨道空间。测轨道占据与测电子在真实空间左半边还是右半边仍是不同实验，后者要在指定区域积分概率密度。

**先停在这里：** 为什么在原来的基底里，B 的展开系数等于零，投影到 B 的概率却可以不为零？回看第一行右边的 $`Sd_B`$ ，再想想第二行里的 $`Sd_A`$ 。

**想亲手把重叠矩阵变成单位矩阵？** [用两个数写一个轨道，从头算一次](01b-overlap.md)。那里先保留 A，只改 B；下面换一种做法，让两个等价位置得到同样的处理。

## 四、怎样换基，又怎样读出耦合

**先换成确定能量的两个态。** 用第二节的两组系数，按[归一化条件](01-projection.md#系数去了哪里)定出大小：

```math
\psi_+=\frac{\chi_A+\chi_B}{\sqrt{2(1+S)}},
\qquad
\psi_-=\frac{\chi_A-\chi_B}{\sqrt{2(1-S)}}.
```

正负号指相加或相减。下文用 $`\langle f|g\rangle=\int f^*g\,dV`$ 缩写积分。两态的内积是 $`(1-S+S-1)/(2\sqrt{1-S^2})=0`$ ，它们已经互相正交，但都分布在两边。

**再组合成偏向左右两边的态。** 原始两个 1s 取同号。相加时 A 附近的振幅增强，B 附近部分抵消；相减时反过来。选取保持左右对称的一种局域基：

```math
\begin{aligned}
\phi_A&=\frac{\psi_++\psi_-}{\sqrt2}\\
&=\frac12\left(\frac{\chi_A+\chi_B}{\sqrt{1+S}}
+\frac{\chi_A-\chi_B}{\sqrt{1-S}}\right),\\
\phi_B&=\frac{\psi_+-\psi_-}{\sqrt2}\\
&=\frac12\left(\frac{\chi_A+\chi_B}{\sqrt{1+S}}
-\frac{\chi_A-\chi_B}{\sqrt{1-S}}\right).
\end{aligned}
```

这就是 S 的去向。 $`\phi_A`$ 不再是孤立原子的 $`\chi_A`$ ，B 也一样。将两条新轨道相乘再积分：

```math
\begin{aligned}
\langle\phi_A|\phi_B\rangle
&=\tfrac12(1-0+0-1)=0,\\
\langle\phi_A|\phi_A\rangle
&=\langle\phi_B|\phi_B\rangle=1.
\end{aligned}
```

第一行的两个 1 来自两条能量本征态各自的归一化，两个 0 来自它们的正交性。现在把**同一个态**写成 $`\Psi=c_A\phi_A+c_B\phi_B`$ ，新系数就等于投影：

```math
\begin{aligned}
\langle\phi_B|\Psi\rangle&=0c_A+1c_B=c_B,\\
P_B&=|c_B|^2,\qquad P_A+P_B=1.
\end{aligned}
```

本页沿用 [2.4](04-time.md) 的记号，新基底用 $`c_A,c_B`$ ，原始基底用 $`d_A,d_B`$ 。只改写同一态不会改变物理预测；把制备从 $`\chi_A`$ 换成 $`\phi_A`$ 则真的换了初态。

### 为什么正交了还有耦合

只看一个输入 $`\phi_A`$ 。不作用算符时，投影到 B 是零。先作用哈密顿算符呢？

```math
\begin{aligned}
\hat H_2\phi_A
&=\frac{E_+\psi_++E_-\psi_-}{\sqrt2},\\
\langle\phi_B|\hat H_2|\phi_A\rangle
&=\tfrac12(E_+-0+0-E_-)\\
&=\frac{E_+-E_-}{2}\equiv -t .
\end{aligned}
```

$`\hat H_2`$ 只保留[两个轨道内的分量](01-projection.md#三用同一招取出能量系数)。第一行用的是能量本征态的定义。第二行从左边乘上 $`(\psi_+^*-\psi_-^*)/\sqrt2`$ 再积分。原来相减的是 1 和 1，现在相减的是两个**不同的能量**，不能再抵消。

把左边改成 A，自身项相加，得到共同的原位能量 $`\varepsilon`$ （on-site energy）。用第二节的结果可核对：

```math
\begin{aligned}
\varepsilon&=\frac{E_++E_-}{2}=\frac{\alpha-S\beta}{1-S^2},\\
t&=\frac{E_--E_+}{2}=\frac{\alpha S-\beta}{1-S^2}.
\end{aligned}
```

这里 $`t`$ 是跳跃积分（hopping integral），单位和能量相同。我们选取相加态较低、 $`t>0`$ 的情形。只有在这对等价位置和上述基底约定下，才可这样从能级差读出 t。原来的 $`\beta`$ 一般不等于 $`-t`$ 。

### 把两列填回去

```math
\begin{aligned}
\hat H_2\phi_A&=\varepsilon\phi_A-t\phi_B,\\
\hat H_2\phi_B&=-t\phi_A+\varepsilon\phi_B .
\end{aligned}
```

第一行的输入是 A，把两个输出系数竖着填进第一列。第二行的输入是 B，填进第二列：

| 读哪个输出 | 输入 A | 输入 B |
|:---|:---:|:---:|
| 读 A | $`\varepsilon`$ | $`-t`$ |
| 读 B | $`-t`$ | $`\varepsilon`$ |

```math
\mathbf H_2=\begin{pmatrix}\varepsilon&-t\\-t&\varepsilon\end{pmatrix},
\qquad \mathbf S_{\rm new}=\begin{pmatrix}1&0\\0&1\end{pmatrix}.
```

右表乘任何系数列都原样返回，因此新方程右侧只写 E 乘系数列。**两张表都更新了**，不能只把旧表的 S 擦掉。左表的每一项都是能量，绝不是占据概率。

## 五、对应的能量究竟是怎么算出来的

现在反过来核对：只拿上面两条作用规则，不用行列式，直接给出一个波函数，看看算符作用后是否等于**同一个波函数乘一个数**。如果是，这个数就是确定的能量。

把第四节定义的两个局域轨道相加，就得到 $`\phi_A+\phi_B=\sqrt2\,\psi_+`$ 。用它检查成键态：

```math
\begin{aligned}
\hat H_2\psi_+
&=\frac{\hat H_2\phi_A+\hat H_2\phi_B}{\sqrt2}\\
&=\frac{(\varepsilon\phi_A-t\phi_B)+(-t\phi_A+\varepsilon\phi_B)}{\sqrt2}\\
&=\frac{(\varepsilon-t)\phi_A+(\varepsilon-t)\phi_B}{\sqrt2}\\
&=(\varepsilon-t)\frac{\phi_A+\phi_B}{\sqrt2}\\
&=(\varepsilon-t)\psi_+ .
\end{aligned}
```

两个分量都乘了同一个数，所以 $`E_+=\varepsilon-t`$ 。反键态改为相减。注意第二个括号前面的减号，它会改变括号内**两项**的符号：

```math
\begin{aligned}
\hat H_2\psi_-
&=\frac{\hat H_2\phi_A-\hat H_2\phi_B}{\sqrt2}\\
&=\frac{(\varepsilon\phi_A-t\phi_B)-(-t\phi_A+\varepsilon\phi_B)}{\sqrt2}\\
&=\frac{\varepsilon\phi_A-t\phi_B+t\phi_A-\varepsilon\phi_B}{\sqrt2}\\
&=\frac{(\varepsilon+t)\phi_A-(\varepsilon+t)\phi_B}{\sqrt2}\\
&=(\varepsilon+t)\psi_- .
\end{aligned}
```

因此 $`E_-=\varepsilon+t`$ 。这两次是从新矩阵**核对**旧能量，也可以[只给矩阵、从头求两个态](02-pair.md#二不猜答案也能求出来)。

**为什么 A 本身没有一个确定能量？** 当 t 非零， $`\hat H_2\phi_A`$ 中多了 B 项，无法从头到尾只写成某个数乘 $`\phi_A`$ 。由于 $`\phi_A=(\psi_++\psi_-)/\sqrt2`$ ，测能量时两个能级各有一半概率。平均为 $`\varepsilon`$ ，它不是第三个能级。

## 六、这和平均动能有什么关系

把电子哈密顿量拆成动能和势能。在固定核间距下，两个态使用同一个势能函数 V，但概率密度不同，因此平均势能也可以不同：

```math
\begin{aligned}
E_\pm&=\langle T\rangle_\pm+\langle V\rangle_\pm,\qquad
\langle V\rangle_\pm=\int V(\mathbf r)|\psi_\pm|^2\,dV,\\
2t&=(\langle T\rangle_--\langle T\rangle_+)
+(\langle V\rangle_--\langle V\rangle_+).
\end{aligned}
```

尖括号表示相同制备下反复测量的平均。第二行用的是「反键减成键」。核间排斥对同一核间距的两态完全相同，相减时抵消。**只知道平均动能差还不够求 t。** [单独推导：为什么只看中点的斜率不够？](01c-kinetic.md)

## 七、从能量回到时间

把初态制备成 $`\phi_A`$ 。开始时两项在 B 恰好抵消。等了时间 $`\tau`$ 后，每个能量本征态分别多了相位因子。再投影到 B：

```math
\begin{aligned}
c_B(\tau)&=\tfrac12(e^{-iE_+\tau/\hbar}-e^{-iE_-\tau/\hbar})\\
&=i e^{-i\varepsilon\tau/\hbar}\sin(t\tau/\hbar),\\
P_B(\tau)&=|c_B(\tau)|^2=\sin^2(t\tau/\hbar).
\end{aligned}
```

$`i^2=-1`$ ， $`\hbar`$ 是约化普朗克常数， $`t`$ 是能量， $`\tau`$ 才是时间。两个指数之间的减号来自 B 轨道中反键态的负号。开始时两项都是 1，差为零；两项相位相差 π 时，B 的概率达到 1。整个过程不需要假设电子沿一条确定路线运动。

若初态改为成键态，只有一个能量，相位整体变化，B 占据始终为一半。以上结论限于固定、等价、与环境隔离的双轨道模型，不能直接当作实际材料的导电速率。

**用一句话复述：** 矩阵把两次投影排在一起，换基让我们能把 A、B 作为二选一的测量结果，能级差决定两个分量的相对相位变化有多快。

**继续读：** [平均动能的全空间证明](01c-kinetic.md) · [2.2 为何占据各半而能量不同](02-pair.md#三两边占据各半为什么能量不同) · [2.4 从含时方程推到正弦平方](04-time.md#初态一从-a-出发)

**推导依据：** 本页按本章两轨道模型整理。非正交投影、矩阵元与教材对照见 [2.1](01-projection.md)，二态本征值与时间演化的教材出处分别见 [2.2](02-pair.md) 和 [2.4](04-time.md) 末尾。
