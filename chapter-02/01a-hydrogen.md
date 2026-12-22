[第二章目录](README.md) · 2.1A 选读 · [正交化与换基](01-projection.md#选读第一章的-s-去哪里了)

# 不先给 t，能不能从氢原子的波函数算出来？

可以。前面各讲为了集中精力看物理，把 t 设为 1 eV。这里换回[第一章的氢分子离子](../02-bond.md#到底能不能结合怎么看)：两个质子、一个电子，固定核间距，取两个**没有调节形状**的氢 1s 轨道。目的不是拟合材料，而是从已知的波函数一步步计算一个耦合。

**先看结果：** 在核间距约 1.06 Å 时，第一章算出的两个总能量约为 −15.07 与 −4.38 eV，相差约 10.69 eV。下面从空间积分出发，得到正交局域基里的 t 约为 5.35 eV，正好是分裂的一半。两个核的吸引和原子轨道的非正交性都要计入。

## 一、把距离和能量改成容易计算的单位

这里使用原子单位。以玻尔半径 $`a_0\approx0.529177`$ Å 为长度单位，以 Hartree（ $`E_h\approx27.211386`$ eV）为能量单位。公式中的距离和能量先用这些单位的数值，最后再换回 eV。

```math
q=\frac{R}{a_0},\qquad
\chi_A=\frac{e^{-r_A}}{\sqrt\pi},\quad
\chi_B=\frac{e^{-r_B}}{\sqrt\pi},\qquad
\hat H=-\frac12\nabla^2-\frac1{r_A}-\frac1{r_B}.
```

R 是实际核间距，q 是用玻尔半径量的核间距。 $`r_A,r_B`$ 也用玻尔半径量； $`\nabla^2`$ 对应这套坐标。这里的算符暂时不含核间排斥。对单独的 B 核，1s 能量是 −1/2，所以

```math
\hat H\chi_B=
\left(-\frac12-\frac1{r_A}\right)\chi_B.
```

括号里的前一项是孤立 B 核的本征能量，后一项是另一个核的额外吸引。同理可把 A、B 对换。

## 二、把两个能量积分拆开

定义两个正数 J、X，分别把 A 的势能大小与两种不同的轨道乘积相乘：

```math
J=\int\frac{\chi_B^2}{r_A}\,dV,\qquad
X=\int\frac{\chi_A\chi_B}{r_A}\,dV .
```

J 用 B 自己的密度来加权；X 用两个不同的轨道乘积来加权。 $`dV`$ 是原子单位下的体积元。这两个轨道是实数。于是对角元 d 和交叉元 v 分别是：

```math
\begin{aligned}
d&=\int\chi_B\hat H\chi_B\,dV
=-\tfrac12\underbrace{\int\chi_B^2\,dV}_{1}-J,\\
v&=\int\chi_A\hat H\chi_B\,dV
=-\tfrac12\underbrace{\int\chi_A\chi_B\,dV}_{S}-X .
\end{aligned}
```

S 是[第一章已经用椭球薄壳算过的重叠积分](../02-bond.md#2-已知核间距怎么把-s-算成一个数)。将 d、v 代入正交局域基的换算式，孤立原子的共同能量恰好消失：

```math
\begin{aligned}
t&=\frac{Sd-v}{1-S^2}\\
&=\frac{S(-1/2-J)-(-S/2-X)}{1-S^2}
=\boxed{\frac{X-SJ}{1-S^2}}.
\end{aligned}
```

这个 t 只适用于这里的对称正交化和这对轨道。它不是非正交原子轨道矩阵元 v 的简单负值。只想代数值时，先用下面三条结果，[直接跳到算例](#四代入第一章的核间距)：

```math
\begin{aligned}
S&=e^{-q}(1+q+q^2/3),\\
J&=\frac1q-\left(1+\frac1q\right)e^{-2q},\\
X&=(1+q)e^{-q}.
\end{aligned}
```

S 没有单位，J 和 X 按 Hartree 计。三式只用核间距 q 这一个输入，是因为轨道形状已经固定。接下来推导新出现的两项。

## 三、怎样做这两个三维积分

### 算 J：以 B 为中心分球壳

记 $`r=r_B`$ ，把从 B 指向 A 的方向作为极轴。θ 是电子位置与极轴的夹角， $`u=\cos\theta`$ 。利用余弦定理：

```math
r_A=\sqrt{r^2+q^2-2rqu},\qquad
dV=r^2\sin\theta\,dr\,d\theta\,d\varphi .
```

$`\varphi`$ 是绕轴转动的方位角。积分与它无关，积一圈得到 2π。把 $`\chi_B^2=e^{-2r}/\pi`$ 代入，再用 $`du=-\sin\theta\,d\theta`$ ：

```math
J=2\int_0^\infty r^2 e^{-2r}
\left[\int_{-1}^1\frac{du}{\sqrt{r^2+q^2-2rqu}}\right]dr .
```

里面的角度积分可直接对根号求导来检查：

```math
\begin{aligned}
\int_{-1}^1\frac{du}{r_A}
&=\left[-\frac{\sqrt{r^2+q^2-2rqu}}{rq}\right]_{-1}^{1}\\
&=\frac{r+q-|r-q|}{rq}.
\end{aligned}
```

当球壳半径小于核间距时，绝对值里的差是负数，要把它反过来：

```math
q > r > 0:\qquad \frac{r+q-(q-r)}{rq}=\frac{2r}{rq}=\frac{2}{q}.
```

当球壳半径等于或大于核间距时，差已经是非负数：

```math
r\ge q:\qquad \frac{r+q-(r-q)}{rq}=\frac{2q}{rq}=\frac{2}{r}.
```

两式在 r = q 处给出相同的值。r = 0 处取第一式的极限。把这两段结果代回去，外层积分也在 r = q 处分开：

```math
J=\frac4q\int_0^q r^2 e^{-2r}dr
+4\int_q^\infty r e^{-2r}dr .
```

两项各做分部积分，或对下面的方括号求导检查：

```math
\begin{aligned}
\int_0^q r^2e^{-2r}dr
&=\left[-e^{-2r}\left(\frac{r^2}{2}+\frac r2+\frac14\right)\right]_0^q,\\
\int_q^\infty r e^{-2r}dr
&=\left[-e^{-2r}\left(\frac r2+\frac14\right)\right]_q^\infty .
\end{aligned}
```

方括号表示上限的值减去下限的值。在无穷远指数衰减让对应项为零。代回并合并：

```math
J=\frac1q-e^{-2q}(2q+2+1/q)+e^{-2q}(2q+1)
=\frac1q-(1+1/q)e^{-2q}.
```

### 算 X：换一个积分变量

沿用上面的 r 和 u。差别是分子变成 $`\chi_A\chi_B=e^{-(r_A+r)}/\pi`$ 。仍先做角度积分，令 $`s=r_A`$ ：

```math
s^2=r^2+q^2-2rqu,\qquad
2s\,ds=-2rq\,du,\qquad \frac{du}{s}=-\frac{ds}{rq}.
```

这里的小写 s 是到 A 的距离，不是大写的重叠积分 S。u 从 −1 变到 1 时，s 从 r+q 变到 |r−q|。交换积分上下限消去负号：

```math
\begin{aligned}
X&=2\int_0^\infty r^2e^{-r}\left[\int_{-1}^1\frac{e^{-s}}s\,du\right]dr\\
&=\frac2q\int_0^\infty r e^{-r}
\left[\int_{|r-q|}^{r+q}e^{-s}ds\right]dr\\
&=\frac2q\int_0^\infty r e^{-r}
\left(e^{-|r-q|}-e^{-(r+q)}\right)dr .
\end{aligned}
```

最后一行的第一项在 r 小于 q 时，两个指数相乘变成 $`e^{-q}`$ ；在 r 大于 q 时则是 $`e^q e^{-2r}`$ 。第二项不用拆开：

```math
X=\frac2q\left[
e^{-q}\int_0^q r\,dr+
e^q\int_q^\infty r e^{-2r}dr-
e^{-q}\int_0^\infty r e^{-2r}dr\right].
```

第一项的积分是 $`q^2/2`$ ，后两项用上面算 J 时的原函数：

```math
X=\frac{2e^{-q}}q
\left[\frac{q^2}2+\left(\frac q2+\frac14\right)-\frac14\right]
=(1+q)e^{-q}.
```

## 四、代入第一章的核间距

取 q = 2，实际距离约为 1.058 Å。计算以下中间量，表中保留六位小数：

| 量 | 数值 | 含义 |
|:---|---:|:---|
| S | 0.586453 | 两个孤立 1s 的内积，无量纲 |
| J | 0.472527 | 另一核吸引势能的大小按密度平均，Hartree |
| X | 0.406006 | 交叉项，Hartree |
| d | −0.972527 | 原始对角元，Hartree |
| v | −0.699232 | 原始交叉元，Hartree |

```math
t=\frac{0.406006-0.586453\times0.472527}{1-0.586453^2}
\approx0.196459\,E_h\approx5.346\ \mathrm{eV}.
```

与此对比，直接用 −v 会得到约 19.03 eV，差别很大。原始基函数的非正交性不能忽略。

### 用不同的能量零点核对

正交局域基的电子原位能量是 $`\varepsilon=(d-Sv)/(1-S^2)`$ ，约为 −23.329 eV。要与第一章包含核间排斥的总能量表比较，还需把相同的 $`E_h/q`$ 加到两个电子能量上：

```math
\begin{aligned}
U_g&=\varepsilon-t+E_h/q\approx -15.069\ \mathrm{eV},\\
U_u&=\varepsilon+t+E_h/q\approx -4.377\ \mathrm{eV}.
\end{aligned}
```

$`U_g,U_u`$ 是固定核间距下的两态总能量，均以两个质子和电子都分开且静止为零点。两者相差 10.692 eV。若把分开的氢原子和质子改成零点，两行都加约 13.606 eV，变成 −1.46 和 +9.23 eV，能级差不变。**不要把核间排斥加两次。**

### 核间距变大时会怎样

| 核间距（玻尔半径） | S | t（eV） | 分裂 2t（eV） |
|---:|---:|---:|---:|
| 2 | 0.58645 | 5.346 | 10.692 |
| 3 | 0.34851 | 2.606 | 5.212 |
| 4 | 0.18926 | 1.251 | 2.503 |
| 6 | 0.04710 | 0.259 | 0.518 |
| 8 | 0.01018 | 0.048 | 0.095 |

各列用未取整的数独立舍入。这里 S 是换基**之前**的内积；换基之后，两条局域轨道的内积在每一行都等于零，但 t 随距离变化。这个对照说明了为什么 S 和 t 不能互相替代。

**核对出处：** [Rioux，Physical Nature of the Covalent Bond，第 1 页](https://faculty.csbsju.edu/frioux/h2pvirial/h2p-calc.pdf#page=1) 列出了带轨道指数参数的动能和势能矩阵元。这里把指数固定为 1，从电子哈密顿量出发另算 J 和 X，最后才加核间排斥。该资料没有给出这里的 t 表，表格由上述换基和积分计算。不是实验测量，也不能移作 Bi–O 的参数。

[回到 2.2：已知 t，怎样求两个能量本征态？](02-pair.md)
