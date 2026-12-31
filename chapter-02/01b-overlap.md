[学习吧](../README.md) · [第二章](README.md) · [2.1B 矩阵与换基](01b-basis.md) · 入门手算

# 为什么要把重叠矩阵变成单位矩阵？

我们想读懂跳跃积分 $`t`$。把哈密顿算符作用在 B 轨道上，再拿 A 做内积，得到的数就是结果里 A 前面的系数吗？**如果 A、B 不正交，B 那一项也会贡献一个数。** 正交归一后，才能对任意输入都这样直接读系数。

**下次复习，从这里选一条路：**

- 忘了什么是内积：从第 1 节开始。前四节只用左右两格，不需要本征向量。
- 记得例子，忘了为什么要减去 S 倍的 A：[从两格推广到任意两个轨道](#从两格推广到任意两个轨道)。
- 想知道为什么要费力气换基：[从 x + yS 到跳跃积分](#怎样读出跳跃积分)。这一节也可以单独读。

**先分清三样东西。** $`\chi_A,\chi_B`$ 是原来的两个轨道，$`\phi_A,\phi_B`$ 是重新组合出的两个轨道。两组都是用来表示电子态 $`\Psi`$ 的**基底**。换基就是用另一组函数写出同一个 $`\Psi`$。如果把电子从原来的 B 态换成新的 B 态，那是改变了电子态，和换基不同。

先做一个小检查。假设电子处于原 B 轨道，写成原 A、B 两项时，A 前面的系数是 0。那我拿 A 去和这个波函数做内积，**能不能也得到 0？**

## 1. 用两个数写一个波函数

把空间简化成左、右两格。括号里第一个数是左格的振幅，第二个是右格的振幅。这里用实数，**振幅可以为负，平方才是对应格子的概率**。这些数是为了练习选的，不是实际氢原子的数据。

| 选来表示电子态的函数 | 左格振幅 | 右格振幅 | 两格概率之和 |
|:---|---:|---:|:---|
| 原轨道 A：$`\chi_A`$ | 0.8 | 0.6 | $`0.8^2+0.6^2=1`$ |
| 原轨道 B：$`\chi_B`$ | 0 | 1 | $`0^2+1^2=1`$ |

两个函数各自的概率之和都是 1，这叫**归一化**。现在把 A 和 B 进行比较：左格的两个振幅相乘，右格的两个振幅相乘，最后相加。

```math
S=\langle\chi_A|\chi_B\rangle
  =0.8\times0+0.6\times1=0.6.
```

$`\langle f|g\rangle`$ 读作「函数 f 和 g 的内积」。这里的 S 是**一个数**，叫重叠积分（overlap integral）。在连续空间，这个加法就变成[对整个空间积分](01-projection.md#重叠积分-s-怎么求)。S 不等于 0，所以这两个轨道虽然分别归一化，却**不正交**。

## 2. 一个 S 怎么变成了一张表？

两个轨道可以做四次比较。行表示拿谁来比，列表示和谁比。

| 内积 | 和 A 比 | 和 B 比 |
|:---|:---|:---|
| 拿 A | $`0.8^2+0.6^2=1`$ | $`0.8\times0+0.6\times1=0.6`$ |
| 拿 B | $`0\times0.8+1\times0.6=0.6`$ | $`0^2+1^2=1`$ |

把答案按原位置抄下来，就是**重叠矩阵**（overlap matrix）：

```math
\mathbf S_{\mathrm{old}}
=\begin{pmatrix}1&S\\ S&1\end{pmatrix}
=\begin{pmatrix}1&0.6\\0.6&1\end{pmatrix}.
```

普通的 $`S`$ 是一个交叉内积；粗体的 $`\mathbf S_{\mathrm{old}}`$ 是原轨道的整张表。对角线上的两个 1 来自归一化，另两个数记录 A、B 的内积。

**回到开头。** 让电子处于原来的 B 态。用 $`\Psi`$ 表示这个电子态，$`d_A,d_B`$ 表示原轨道前面的系数：

```math
\Psi=0\chi_A+1\chi_B=\chi_B=(0,1).
```

这里 $`d_A=0,\ d_B=1`$。但拿 A 和整个波函数做内积，结果是：

```math
\begin{aligned}
\langle\chi_A|\Psi\rangle
&=0\langle\chi_A|\chi_A\rangle
 +1\langle\chi_A|\chi_B\rangle\\
&=0\times1+1\times0.6=0.6.
\end{aligned}
```

这个 0.6 全部来自 **B 那一项**。所以「A 前面的系数是 0」和「拿 A 做内积得到 0.6」并不矛盾。电子没有移动，我们只做了两种不同的计算。

## 3. 怎样让两个轨道的内积变成零？

先保留 A。我们想修改 B，让 A 和新 B 做内积时，原来的 0.6 恰好被抵消。**为什么试着减去一点 A？** 因为 A 和自身的内积是 1，每减去一份 A，内积就减少 1。设要减的份数为 p：

```math
\begin{aligned}
0&=\langle\chi_A|\chi_B-p\chi_A\rangle\\
 &=\langle\chi_A|\chi_B\rangle-p\langle\chi_A|\chi_A\rangle\\
 &=0.6-p\times1.
\end{aligned}
```

所以 $`p=0.6`$，恰好就是 S。现在逐格相减：

```math
\begin{aligned}
\tilde{\phi}_B
&=(0,1)-0.6(0.8,0.6)\\
&=(0-0.48,\ 1-0.36)=(-0.48,0.64).
\end{aligned}
```

波浪号表示还没归一化。两个数的平方和是 $`0.48^2+0.64^2=0.64`$。要让平方和变成 1，两个振幅都要除以 $`\sqrt{0.64}=0.8`$。于是新的两个轨道是：

```math
\phi_A=\chi_A=(0.8,0.6),\qquad
\phi_B=\frac{(-0.48,0.64)}{0.8}=(-0.6,0.8).
```

$`\phi_A,\phi_B`$ 是新基底。这个先保留 A、再修改 B 的做法叫施密特正交化（Gram–Schmidt）。它不要求两种原子相同，只要求起初的两个函数彼此线性独立，即谁也不是另一个的常数倍。

**自己核对一次：**

```math
\langle\phi_A|\phi_B\rangle
=0.8(-0.6)+0.6(0.8)
=-0.48+0.48=0.
```

左格和右格的贡献正好抵消。两个轨道在两格里都不为零，照样可以正交。再算各自的平方和，都是 1。把四次内积重新填表：

```math
\mathbf S_{\mathrm{new}}
=\begin{pmatrix}
\langle\phi_A|\phi_A\rangle&\langle\phi_A|\phi_B\rangle\\
\langle\phi_B|\phi_A\rangle&\langle\phi_B|\phi_B\rangle
\end{pmatrix}
=\begin{pmatrix}1&0\\0&1\end{pmatrix}
=\mathbf I.
```

$`\mathbf I`$ 叫**单位矩阵**（identity matrix）。两个 1 是归一化的结果，两个 0 是正交的结果。**原来那两个函数的内积依旧是 0.6。等于零的是新函数的内积。**

### 从两格推广到任意两个轨道

两格换成整个空间后，做法不变：把格子里的乘积求和换成积分。只考虑两个分别归一化、线性独立的实轨道：

```math
\langle f|g\rangle=\int f(\mathbf r)g(\mathbf r)\,d^3r,\qquad
S=\langle\chi_A|\chi_B\rangle,\qquad |S|<1.
```

f、g 是任意两个实函数，$`\mathbf r`$ 是空间位置，$`d^3r=dx\,dy\,dz`$ 是微小体积。内积对全空间积分。S 是原轨道的交叉内积，无量纲。若 $`|S|=1`$，两条归一化实轨道只可能相同或互差一个负号，凑不出两个独立的方向。

**第一步，消掉交叉项。** 令 $`\phi_A=\chi_A`$，试着取 $`\tilde{\phi}_B=\chi_B-p\chi_A`$。把「要正交」翻译成方程：

```math
\begin{aligned}
0&=\langle\phi_A|\tilde{\phi}_B\rangle\\
 &=\langle\chi_A|\chi_B\rangle-p\langle\chi_A|\chi_A\rangle\\
 &=S-p,\qquad p=S.
\end{aligned}
```

p 是要减掉的倍数。减去的是整个函数 $`S\chi_A`$，不是把空间中某一块电子云挖掉。此时已经正交，但还不知道新 B 的长度。

**第二步，算出新 B 的长度。** 函数的长度平方就是它与自己的内积。把括号里的两项各乘一次：

```math
\begin{aligned}
\langle\tilde{\phi}_B|\tilde{\phi}_B\rangle
&=\langle\chi_B-S\chi_A|\chi_B-S\chi_A\rangle\\
&=\langle\chi_B|\chi_B\rangle-S\langle\chi_B|\chi_A\rangle\\
&\quad-S\langle\chi_A|\chi_B\rangle+S^2\langle\chi_A|\chi_A\rangle\\
&=1-S\times S-S\times S+S^2\times1\\
&=1-S^2.
\end{aligned}
```

两个交叉内积都等于 S，因此各贡献 $`-S^2`$。这里算出的是**长度的平方**。要把长度变成 1，就要除以长度 $`\sqrt{1-S^2}`$，而不是除以 $`1-S^2`$。

**第三步，归一化并验算。**

```math
\phi_A=\chi_A,\qquad
\phi_B=\frac{\chi_B-S\chi_A}{\sqrt{1-S^2}}.
```

两条新轨道分别是原来的 A、以及减去投影后再缩放的 B。除以一个非零常数不会破坏正交性：原来的交叉内积是零，除完仍是零。

```math
\begin{aligned}
\langle\phi_A|\phi_B\rangle&=\frac{S-S}{\sqrt{1-S^2}}=0,\\
\langle\phi_B|\phi_B\rangle&=\frac{1-S^2}{(\sqrt{1-S^2})^2}=1.
\end{aligned}
```

A 始终归一化，另一方向的交叉内积也等于零。每一步把四个内积填回去：

```math
\begin{pmatrix}1&S\\ S&1\end{pmatrix}
\longrightarrow
\begin{pmatrix}1&0\\0&1-S^2\end{pmatrix}
\longrightarrow
\begin{pmatrix}1&0\\0&1\end{pmatrix}.
```

第一步改掉两个非对角元，同时改变了右下角。第二步把右下角恢复成 1。代回两格例子，$`S=0.6`$，中间的右下角正是 $`1-0.6^2=0.64`$。

## 4. 电子没动，为什么系数变了？

还是开头那个 $`\Psi=(0,1)`$。不换电子态，只换写法。把刚才减去的部分加回去：

```math
\begin{aligned}
0.8\phi_B&=\chi_B-0.6\chi_A,\\
\Psi=\chi_B&=0.6\phi_A+0.8\phi_B.
\end{aligned}
```

第一行来自刚才的归一化，第二行用到了 $`\phi_A=\chi_A`$。新系数是 $`c_A=0.6,\ c_B=0.8`$。我们可以逐格检查：

| 电子的振幅 | 换基前 | 换基后 |
|:---|---:|:---|
| 左格 | 0 | $`0.6\times0.8+0.8\times(-0.6)=0`$ |
| 右格 | 1 | $`0.6\times0.6+0.8\times0.8=1`$ |

现在拿新 A 轨道来做内积。把新旧两次计算放在一起：

```math
\begin{aligned}
\langle\chi_A|\Psi\rangle&=d_A\times1+d_B\times0.6=0.6,\\
\langle\phi_A|\Psi\rangle&=c_A\times1+c_B\times0=c_A=0.6.
\end{aligned}
```

两次都保留了 A 轨道，内积也一直是 0.6。**原来的 A 系数是 0，新的 A 系数是 0.6。** 只有换基后，内积才直接等于这一项的系数。原因就在单位矩阵的第一行：1 保留了 A 项，0 消去了 B 项。

再用单位矩阵的第二行试试：

```math
\langle\phi_B|\Psi\rangle=c_A\times0+c_B\times1=c_B=0.8.
```

这次读出的是新 B 的系数。即使换一个电子态，前面这两步也分别给出它的新系数 $`c_A,c_B`$。

**两个容易混淆的问题：**

| 测量什么？ | 这个例子的答案 |
|:---|:---|
| 电子在左格还是右格？ | 左格 0%，右格 100%。换基前后都一样。 |
| 把电子投影到新 A、新 B 两条正交轨道上，分别有多大概率？ | 新 A 为 $`0.6^2=36\%`$，新 B 为 $`0.8^2=64\%`$。 |

新 A 轨道本身在右格也有振幅，所以「测到新 A 轨道」和「在左格找到电子」不是同一件事。

<details>
<summary>换成任意一个电子态，怎么保证没有丢掉信息？</summary>

把新 B 轨道定义式的分母乘回去，再把减掉的一项移到另一边：

```math
\chi_A=\phi_A,\qquad
\chi_B=S\phi_A+\sqrt{1-S^2}\,\phi_B.
```

这两式能把旧轨道从新轨道里完整还原。现在代入任意一个由旧轨道表示的电子态：

```math
\begin{aligned}
\Psi&=d_A\chi_A+d_B\chi_B\\
&=d_A\phi_A+d_B(S\phi_A+\sqrt{1-S^2}\,\phi_B)\\
&=(d_A+Sd_B)\phi_A+d_B\sqrt{1-S^2}\,\phi_B.
\end{aligned}
```

所以旧系数 $`d_A,d_B`$ 要换成 $`c_A=d_A+Sd_B`$ 和 $`c_B=d_B\sqrt{1-S^2}`$。两种写法在空间的每一点都相等。只选两个原子轨道来近似真实分子是一个近似；在这两个轨道能表示的范围内换基，没有再做近似。

</details>

**第一次读到这里就可以停。** 你已经能解释：为什么开头 A 的系数是 0、内积却是 0.6；以及正交归一后为什么两者相等。

## 5. 回到薛定谔方程，哪张表变成了单位矩阵？

刚才只比较了波函数。现在要找能量 E，把定态方程 $`\hat H\Psi=E\Psi`$ 的两边分别与 A、B 做内积。$`\hat H`$ 是电子的哈密顿算符，包括动能和势能。左边得到哈密顿矩阵，右边提出 E 后得到重叠矩阵。比较两张表的**右上角**：

```math
\begin{aligned}
K_{AB}&=\langle\chi_A|\hat H|\chi_B\rangle,\\
S_{AB}&=\langle\chi_A|\chi_B\rangle.
\end{aligned}
```

上面一行先让哈密顿算符作用于 B，再与 A 做内积，单位是能量，例如 eV。下面一行直接比较 A 和 B，没有单位。**如果你记得的是 $`\mathbf H\mathbf d=E\mathbf S\mathbf d`$，这里沿用第二章的 $`\mathbf K`$ 表示左边的同一张哈密顿矩阵。**

现在把试探态写成 $`\Psi=d_A\chi_A+d_B\chi_B`$，这就是原子轨道线性组合（LCAO）。在定态方程两边先拿 A 做内积，利用线性把系数提出来：

```math
\begin{aligned}
\langle\chi_A|\hat H|\Psi\rangle
  &=E\langle\chi_A|\Psi\rangle,\\
d_A K_{AA}+d_B K_{AB}
  &=E(d_A\cdot1+d_B\cdot S).
\end{aligned}
```

左边是两个能量矩阵元乘各自系数。右边的 $`Sd_B`$ 正是第 2 节看到的 B 项。再拿 B 做一次，右边遇到 A 时是 S，遇到 B 自己时是 1：

```math
d_A K_{BA}+d_B K_{BB}=E(d_A\cdot S+d_B\cdot1).
```

每个 $`K_{ij}`$ 的第二个下标 j 是送入算符的轨道，第一个下标 i 是拿来做内积的轨道。把这两行中 $`d_A,d_B`$ 前面的数按顺序排列，右边先提出 E：

```math
\begin{pmatrix}K_{AA}&K_{AB}\\K_{BA}&K_{BB}\end{pmatrix}
\begin{pmatrix}d_A\\d_B\end{pmatrix}
=E\begin{pmatrix}1&S\\S&1\end{pmatrix}
\begin{pmatrix}d_A\\d_B\end{pmatrix}.
```

这就是 $`\mathbf K\mathbf d=E\mathbf S\mathbf d`$。$`\mathbf d`$ 是上下排列的两个未知系数；此处要找的能量本征态不一定是前四节的 B 态。**不换基也能求 E**，这叫广义本征值问题。[回看两个投影的完整积分](01b-basis.md#先用-a-读一遍)

换成正交归一轨道后，用新轨道重新算左表，也重新写系数：

```math
\begin{aligned}
\begin{pmatrix}\varepsilon_A&-t\\-t&\varepsilon_B\end{pmatrix}
\begin{pmatrix}c_A\\c_B\end{pmatrix}
&=E\begin{pmatrix}1&0\\0&1\end{pmatrix}
\begin{pmatrix}c_A\\c_B\end{pmatrix}\\
&=E\begin{pmatrix}c_A\\c_B\end{pmatrix}.
\end{aligned}
```

$`\varepsilon_A,\varepsilon_B`$ 是两条新轨道各自的平均能量。这里选实对称的哈密顿矩阵，把交叉能量写作 $`-t`$，t 叫跳跃积分。$`c_A,c_B`$ 是新系数。单位矩阵乘一个列向量，两个数原样返回，所以第二行可以省去它。这叫普通本征值问题。

### 怎样读出跳跃积分

**先搞清楚我们在分解哪个函数。** 想知道 B 会不会和 A 耦合，先把 B 轨道送入哈密顿算符。结果记作 F。在只保留 A、B 两条轨道的模型里，F 可以用它们表示：

```math
F=\hat H_2\chi_B=x\chi_A+y\chi_B.
```

$`\hat H_2`$ 是投影到两轨道空间内的哈密顿算符。完整算符作用后，可能出现无法用 A、B 表示的部分；这里只保留能用这两个轨道表示的部分。丢下的部分与 A、B 都正交，所以拿它们做内积时，得到的仍是原来的 $`K_{AB},K_{BB}`$。

x、y 是 F 在旧基底下的两个展开系数，**单位是能量**。F 不是下一秒的波函数，x 也不是跳跃概率。这里没有假设 B 是能量本征态。

**为什么不能从原矩阵右上角直接读出 x？** 分别用原来的 A、B 对 F 做内积：

```math
\begin{aligned}
K_{AB}&=\langle\chi_A|F\rangle\\
&=x\langle\chi_A|\chi_A\rangle+y\langle\chi_A|\chi_B\rangle
=x+yS,\\
K_{BB}&=\langle\chi_B|F\rangle\\
&=x\langle\chi_B|\chi_A\rangle+y\langle\chi_B|\chi_B\rangle
=Sx+y.
\end{aligned}
```

两行都以 B 为第二个下标，因为输入一直是 B。第一行多出来的 $`yS`$ 就是 B 部分对这个内积的贡献。只看第一行，分不清哪部分来自 x，哪部分来自 y。

**不正交化也能算 x。** 将第二行乘 S，再用第一行减掉它：

```math
\begin{aligned}
K_{AB}-S K_{BB}
&=(x+yS)-S(Sx+y)\\
&=x+yS-S^2x-Sy=(1-S^2)x,\\
x&=\frac{K_{AB}-S K_{BB}}{1-S^2}.
\end{aligned}
```

这里解出的是原来 $`\hat H_2\chi_B`$ 中 $`\chi_A`$ 的系数。**不要把它直接改名为 $`-t`$。** 接下来我们要问的是另一个问题。

**换成正交归一的局域轨道后，输入也改成新 B。** 用撇号区别两次计算：

```math
F'=\hat H_2\phi_B=x'\phi_A+y'\phi_B.
```

算符没变，但 $`\phi_B`$ 通常不等于 $`\chi_B`$，因此 $`F'`$ 通常也不同于 F。这与第 4 节保持电子态不动、只换写法不同。现在计算新矩阵的第二列：

```math
\begin{aligned}
\langle\phi_A|F'\rangle&=x'\times1+y'\times0=x'\equiv -t,\\
\langle\phi_B|F'\rangle&=x'\times0+y'\times1=y'\equiv\varepsilon_B.
\end{aligned}
```

这两行的 1、0 和 0、1 正是单位矩阵的两行。所以**新矩阵的右上角直接给出新 A 的系数**。本章把它写成 $`-t`$，负号是约定；右下角是新 B 的在位能 $`\varepsilon_B`$。二者的单位都是能量。

### 为什么正交了还有跳跃积分？

**用同一个例子把三个数算出来。** 保留前四节的两个原轨道和 $`S=0.6`$。还缺能量信息，所以另外给出一张教学用的原始哈密顿矩阵。这不是从 S 算出来的，也不是氢分子的实测数据。

```math
\mathbf K=\begin{pmatrix}-10&-6.8\\-6.8&-10\end{pmatrix}\mathrm{eV},
\qquad
\mathbf S=\begin{pmatrix}1&0.6\\0.6&1\end{pmatrix}.
```

第一张表里 $`K_{AA}=K_{BB}=-10`$ eV，$`K_{AB}=K_{BA}=-6.8`$ eV。第二张表没有单位。先按刚才的消元法计算旧系数：

```math
x=\frac{-6.8-0.6(-10)}{1-0.6^2}\,\mathrm{eV}
=\frac{-0.8}{0.64}\,\mathrm{eV}=-1.25\,\mathrm{eV}.
```

原矩阵元是 −6.8 eV，原 A 系数却是 −1.25 eV。现在用第 3 节的构造，保留 A，把新 B 的定义直接代入跳跃矩阵元：

```math
\begin{aligned}
-t&=\langle\phi_A|\hat H_2|\phi_B\rangle\\
&=\frac{\langle\chi_A|\hat H_2|\chi_B\rangle
-S\langle\chi_A|\hat H_2|\chi_A\rangle}{\sqrt{1-S^2}}\\
&=\frac{K_{AB}-S K_{AA}}{\sqrt{1-S^2}}\\
&=\frac{-6.8-0.6(-10)}{0.8}\,\mathrm{eV}=-1\,\mathrm{eV}.
\end{aligned}
```

这里减的是 $`S K_{AA}`$，因为新 B 中减去的是 $`S\chi_A`$。分母只有一个平方根，因为只替换了右侧的 B。这个换算公式只适用于本页「保留 A」的构造。

| 结果 | 两边用的是谁？ | 数值 |
|:---|:---|---:|
| 原矩阵元 $`K_{AB}`$ | 原 A 与 $`\hat H_2\chi_B`$ 做内积 | −6.8 eV |
| 原系数 x | 将 $`\hat H_2\chi_B`$ 按旧轨道展开，取原 A 前面的数 | −1.25 eV |
| 新矩阵元 $`-t=x'`$ | 将 $`\hat H_2\phi_B`$ 按新轨道展开，取新 A 前面的数 | −1 eV |

回看第 3 节，明明 $`\langle\phi_A|\phi_B\rangle=0`$，现在却算出 $`\langle\phi_A|\hat H_2|\phi_B\rangle=-1`$ eV。前者拿 A 比较 **B 本身**，后者拿 A 比较 **算符作用后的结果**。正交只约束前者。

<details>
<summary>验算：右下角是多少？左边的矩阵也要换吗？</summary>

```math
\begin{aligned}
\varepsilon_B
&=\langle\phi_B|\hat H_2|\phi_B\rangle\\
&=\frac{K_{BB}-S K_{BA}-S K_{AB}+S^2 K_{AA}}{1-S^2}\\
&=\frac{-10+4.08+4.08-3.6}{0.64}\,\mathrm{eV}
=-8.5\,\mathrm{eV}.
\end{aligned}
```

左右两侧都用了新 B，两个平方根相乘，所以分母是 $`1-S^2`$。A 没有改变，左上角仍为 −10 eV。新矩阵是实对称的，另一个交叉项也是 −1 eV：

```math
\mathbf H_{\mathrm{new}}
=\begin{pmatrix}-10&-1\\-1&-8.5\end{pmatrix}\mathrm{eV},
\qquad\mathbf S_{\mathrm{new}}=\mathbf I.
```

新矩阵的两个对角元不再一样，因为这次保留 A，只修改了 B。没有移动原子核。下一节会用同样的数据比较另一种选法。

</details>

## 6. 为什么还要把成键和反键态重新组合？

回到两个等价氢原子核、一个电子的模型。我们可以先在原基底求解，也可以先正交化。先求解时，会得到成键态和反键态。它们已经正交归一了，为什么还要继续？

| 选哪两条轨道 | 重叠矩阵是单位矩阵吗？ | 最方便回答的问题 |
|:---|:---:|:---|
| 孤立的两个氢 1s 轨道 | 否，有限核间距下有重叠 | 两个原始轨道重叠多少？ |
| 成键态和反键态 | 是 | 能量是多少？ |
| 正交归一的 A、B 局域轨道 | 是 | 分别占据 A、B 轨道的概率是多少？ |

成键态和反键态都分布在两边。我们再把它们组合，是想让一条轨道主要在 A 附近，另一条主要在 B 附近，同时保留正交归一。**正交归一解决的是「怎样直接读出系数」，局域化解决的是「这个系数对应哪个位置附近的轨道」。** 两个要求不同。

第 3 节先保留 A 是为了方便手算，不是唯一选法。对两个等价位置，[2.1B 第四节](01b-basis.md#四怎样换基又怎样读出耦合)会同时修改 A、B，让两条局域轨道互为镜像。不同方法得到的「新 A」不必是同一个态。改写同一个物理状态时，基底、系数和算符的矩阵要一起换。

<details>
<summary>进阶验算：同一组数据，两个不同的 t，为什么能级相同？</summary>

沿用第 5 节给出的两张数表做代数检验。这里 A、B 的对角能量相同，交换 A、B 后两张表都不变。这是矩阵的对称性，不是说第 1 节的两格数字互为镜像。

**先算能量，不改基底。** 旧方程第一行是 $`K_{AA}d_A+K_{AB}d_B=E(d_A+Sd_B)`$。若两个系数相等，约去共同系数，得第一式；若互为相反数，得第二式。由于两张表对交换 A、B 都不变，这两种选法也都满足第二行。

```math
\begin{aligned}
E_+&=\frac{K_{AA}+K_{AB}}{1+S}
=\frac{-10-6.8}{1.6}\,\mathrm{eV}=-10.5\,\mathrm{eV},\\
E_-&=\frac{K_{AA}-K_{AB}}{1-S}
=\frac{-10+6.8}{0.4}\,\mathrm{eV}=-8\,\mathrm{eV}.
\end{aligned}
```

$`E_+,E_-`$ 是这个模型允许的两个能量，正负号指原轨道相加、相减。若直接把旧重叠矩阵的 S 擦成 0，分母就会错误地变成 1，结果会是 −16.8 和 −3.2 eV。

**做法一：保留 A。** 用上一节算出的新矩阵，分别乘两组系数。以下把能量单位 eV 省略：

```math
\begin{aligned}
\begin{pmatrix}-10&-1\\-1&-8.5\end{pmatrix}
\begin{pmatrix}1\\0.5\end{pmatrix}
&=\begin{pmatrix}-10.5\\-5.25\end{pmatrix}
=-10.5\begin{pmatrix}1\\0.5\end{pmatrix},\\
\begin{pmatrix}-10&-1\\-1&-8.5\end{pmatrix}
\begin{pmatrix}1\\-2\end{pmatrix}
&=\begin{pmatrix}-8\\16\end{pmatrix}
=-8\begin{pmatrix}1\\-2\end{pmatrix}.
\end{aligned}
```

这两个系数比来自第 4 节的换基公式：原来的 $`(1,1)`$ 变成 $`(1.6,0.8)`$，原来的 $`(1,-1)`$ 变成 $`(0.4,-0.8)`$。分别除以第一项，就有上面的两列。这里只查比例，不用它们算概率。左右都乘同一个常数不会改变能量。

**做法二：平等地处理 A 和 B。** 把归一化的相加态、相减态叫作 $`g,u`$。它们正交，在这组数据下分别有确定能量 $`E_+,E_-`$。取另一对轨道：

```math
w_A=\frac{g+u}{\sqrt2},\qquad w_B=\frac{g-u}{\sqrt2}.
```

用 w 是为了和第 3 节保留 A 构造的 $`\phi`$ 区分。由于 $`\langle g|u\rangle=0`$，算能量矩阵元时交叉项为零。对角项取两能量的平均，非对角项取它们的差的一半：

```math
\begin{aligned}
\varepsilon&=\frac{E_++E_-}{2}=-9.25\,\mathrm{eV},\\
-t&=\frac{E_+-E_-}{2}=-1.25\,\mathrm{eV}.
\end{aligned}
```

两个在位能相同，所以用 $`\varepsilon-t`$、$`\varepsilon+t`$ 就分别得到 −10.5 和 −8 eV。[展开这两个内积的完整步骤](01b-basis.md#为什么正交了还有耦合)

| 正交基底 | A、B 的在位能（eV） | t（eV） | 两个能级（eV） |
|:---|:---|---:|:---|
| 保留 A，只改 B | −10，−8.5 | 1 | −10.5，−8 |
| 两边一起改 | −9.25，−9.25 | 1.25 | −10.5，−8 |

第一行的在位能不同，**不能套用能级差等于两倍 t**。两种做法定义了不同的 A、B 轨道，但它们表示的是同一个两轨道系统，所以能量相同。讨论电子「从 A 到 B」前，也要先说明 A、B 指哪一对态。

**为什么这里的 −1.25 eV 和原来的 x 一样？** 将本节的两个能量通分相减：

```math
\begin{aligned}
-t&=\tfrac12\left(\frac{K_{AA}+K_{AB}}{1+S}
                -\frac{K_{AA}-K_{AB}}{1-S}\right)\\
&=\frac{K_{AB}-S K_{AA}}{1-S^2}.
\end{aligned}
```

第 5 节的 x 在分子里用的是 $`K_{BB}`$。本例有 $`K_{AA}=K_{BB}`$，而且此处选择的是平等处理两边的那对轨道，所以两式给出相同数字。上一行「保留 A」构造出来的 $`-t=-1`$ eV 已经说明它们并不总是相等。

</details>

## 合上笔记前

**用一句话复述：** 我们要看哈密顿算符作用在 B 上后有多少 A 分量。原轨道有重叠，拿 A 做内积读到的是 $`x+yS`$。换成正交归一的局域轨道，再对新 B 做同样的事，拿新 A 做内积就能直接读到 $`x'=-t`$。

<details>
<summary>自测：只改右边，把原来的 S 擦成 0，哪里会出错？</summary>

如果仍用原来的两个轨道，回到第 2 节，B 的系数是 1。拿 A 做内积明明应该得到 0.6，擦成 0 后却会得到 0。这样就改错了方程。真正的正交化会换函数、重算两张表，并用新系数表示同一个态。

</details>

<details>
<summary>自测：若原轨道的 S = 0.6，算符作用于原 B 后只剩 2 eV 乘原 B，原矩阵右上角是多少？</summary>

此时 $`x=0`$，$`y=2\,\mathrm{eV}`$，所以 $`K_{AB}=x+yS=1.2\,\mathrm{eV}`$。输出里没有原 A 项，但与原 A 做内积仍不为零。如果能解释这个结果，就知道为什么不能直接把非正交基底的右上角当作 A 的展开系数。

</details>

[回到 2.1B：用同一对轨道核对两个能量](01b-basis.md#五对应的能量究竟是怎么算出来的) · [下一步：从 A 出发，什么时候会测到 B？](04-time.md#初态一从-a-出发)
