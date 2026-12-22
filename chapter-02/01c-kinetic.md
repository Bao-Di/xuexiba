[第二章目录](README.md) · 2.1C 选读 · [回到矩阵与换基](01b-basis.md#六这和平均动能有什么关系)

# 平均动能：只看两核中点，能比较大小吗？

**不能。** 中点斜率只描述一个位置。即使知道整条核间连线上的斜率，也还没有计算三维空间的积分。这一页只证明一件事：在两个固定形状的氢 1s 轨道组成的模型里，为什么成键态的平均动能比反键态低。

## 一、先区分算符和测量结果

在一维、非相对论、无磁场条件下：

```math
\hat p\psi=-i\hbar\frac{d\psi}{dx},\qquad
\hat T\psi=\frac{\hat p^2}{2m}\psi
=-\frac{\hbar^2}{2m}\frac{d^2\psi}{dx^2}.
```

$`\hat p`$ 是动量算符， $`\hat T`$ 是动能算符。 $`x`$ 是位置， $`i^2=-1`$ ， $`\hbar`$ 是约化普朗克常数， $`m`$ 是电子质量。上述两个算符作用后一般都得到一个函数。要说动量确定为 p，必须有 $`\hat p\psi=p\psi`$ ，不能把动能算符的输出直接读成动量。

若两种动量 $`+p_0,-p_0`$ 等概率出现，平均动量为零，动量平方的平均值却是 $`p_0^2`$ 。平均动能要用后者。在三维中，对归一化、远处充分衰减的束缚态，[分部积分](../03-energy.md)给出：

```math
\langle T\rangle
=\frac{\langle\mathbf p^2\rangle}{2m}
=\frac{\hbar^2}{2m}\int_{\mathbb R^3}|\nabla\psi|^2\,dV .
```

$`\nabla\psi`$ 收集波函数沿三个坐标轴的变化率，模平方是三个分量模平方的和。 $`dV`$ 是体积元。积分结果对应多次相同制备下测动能的平均值，不能把某个位置的斜率当作在那里测出的动能。

## 二、同相为什么不代表斜率相同

取两条处处为正的实 1s 轨道 $`\chi_A=Ne^{-r_A/a_0}`$ 和 $`\chi_B=Ne^{-r_B/a_0}`$ 。N 使各轨道归一化， $`a_0`$ 是玻尔半径， $`r_A,r_B`$ 是到两核的距离。把 A 放在 x = 0，B 放在 x = R，固定 $`R>0`$ 。

只在两核之间，沿连线向右走时 $`r_A=x`$ 增大、 $`r_B=R-x`$ 减小。用链式法则：

```math
\begin{aligned}
\chi_A'(x)&=-\frac{\chi_A}{a_0}\frac{dr_A}{dx}=-\frac{\chi_A}{a_0},\\
\chi_B'(x)&=-\frac{\chi_B}{a_0}\frac{dr_B}{dx}=+\frac{\chi_B}{a_0}.
\end{aligned}
```

撇号表示沿 x 求导。第二行变成正号，是因为 $`dr_B/dx=-1`$ 。不是因为同相。换到两核左边，两条函数一起上升；换到两核右边，两条一起下降。要比较能量，必须连核间连线以外的区域也算上。

## 三、把两个归一化态代入

原始轨道的重叠积分是 $`S=\int\chi_A\chi_B\,dV`$ ，本例 $`0 < S < 1`$ 。[归一化后的波函数](01-projection.md#先构造一对正交组合)及梯度为：

```math
\psi_\pm=\frac{\chi_A\pm\chi_B}{\sqrt{2(1\pm S)}},
\qquad
\nabla\psi_\pm=\frac{\nabla\chi_A\pm\nabla\chi_B}{\sqrt{2(1\pm S)}}.
```

上面的符号取成键态，下面的取反键态。固定核间距时 S 不随电子坐标变化。为看清每一项，先给两个积分取名字：

```math
\begin{aligned}
T_0&=\frac{\hbar^2}{2m}\int|\nabla\chi_A|^2\,dV
=\frac{\hbar^2}{2m}\int|\nabla\chi_B|^2\,dV,\\
T_{AB}&=\frac{\hbar^2}{2m}\int\nabla\chi_A\cdot\nabla\chi_B\,dV .
\end{aligned}
```

$`T_0`$ 是孤立氢 1s 的平均动能，两条轨道只相差平移。 $`T_{AB}`$ 是**原始非正交轨道之间**的动能矩阵元，不是跳跃积分。点号表示向量点积。

展开两向量之和或差的模平方，两个自身项相加，交叉项出现两次：

```math
\begin{aligned}
|\nabla\chi_A\pm\nabla\chi_B|^2
&=|\nabla\chi_A|^2+|\nabla\chi_B|^2
\pm2\nabla\chi_A\cdot\nabla\chi_B,\\
\langle T\rangle_\pm
&=\frac{T_0+T_0\pm2T_{AB}}{2(1\pm S)}
=\frac{T_0\pm T_{AB}}{1\pm S}.
\end{aligned}
```

两个分母不同，所以只看交叉项的符号还不够。统一用**反键减成键**，与 $`2t=E_--E_+`$ 的方向一致：

```math
\begin{aligned}
\langle T\rangle_- -\langle T\rangle_+
&=\frac{T_0-T_{AB}}{1-S}-\frac{T_0+T_{AB}}{1+S}\\
&=\frac{(T_0-T_{AB})(1+S)-(T_0+T_{AB})(1-S)}{1-S^2}\\
&=\frac{2(ST_0-T_{AB})}{1-S^2}.
\end{aligned}
```

分母为正。剩下的问题就只有： $`ST_0-T_{AB}`$ 是不是正的？

## 四、把所有位置都算进去

取空间中任意一点 P。从 A、B 两核分别指向 P 的单位向量记作 $`\hat{\mathbf r}_A,\hat{\mathbf r}_B`$ ，两者夹角记作 $`\theta`$ 。离开任一核时对应的 1s 函数都衰减，因此对 $`j=A,B`$ 有：

```math
\nabla\chi_j=-\frac{\chi_j}{a_0}\hat{\mathbf r}_j,\qquad
\nabla\chi_A\cdot\nabla\chi_B
=\frac{\chi_A\chi_B}{a_0^2}\cos\theta.
```

两条梯度的负号相乘得到正号，点积留下夹角的余弦。两核本身是零体积的点，不影响积分。利用单位向量长度为 1 和单个轨道的归一化：

```math
T_0=\frac{\hbar^2}{2ma_0^2}\int\chi_A^2\,dV
=\frac{\hbar^2}{2ma_0^2},\qquad
T_{AB}=T_0\int\chi_A\chi_B\cos\theta\,dV .
```

把 S 也写成积分，问题就清楚了：

```math
\begin{aligned}
ST_0-T_{AB}
&=T_0\int\chi_A\chi_B\,dV
-T_0\int\chi_A\chi_B\cos\theta\,dV\\
&=T_0\int\chi_A\chi_B(1-\cos\theta)\,dV>0 .
\end{aligned}
```

这里两条 1s 函数都是正的， $`1-\cos\theta`$ 在每个位置都不小于零，并且在连线以外的有体积区域严格大于零。**这才是全空间比较的依据。** 不需要假设所有地方的斜率相反。

## 五、动能较低就算出跳跃积分了吗

还没有。给定同一个核间距，两个态的电子势能函数 V 相同，但平均势能要用各自的概率密度加权：

```math
\begin{aligned}
2t=E_- - E_+
&=\frac{2(ST_0-T_{AB})}{1-S^2}\\
&\quad+\int V(\mathbf r)(|\psi_-|^2-|\psi_+|^2)\,dV .
\end{aligned}
```

第一行是本页刚证明为正的动能差，第二行是势能差。共同的核间排斥在两边相减时抵消。只有在这对等价位置及[约定的正交局域基底](01b-basis.md#为什么正交了还有耦合)中，才按这里的符号把能量差写成两倍的 t。

**适用范围：** 上面的不等式是固定形状、同一指数的双氢 1s 模型的推导。它比较同一核间距的两个态，不能直接用来判断真实分子从分离到平衡时动能一定降低。要核对动能、势能各自的数值，展开[第一章能量表下的说明](../02-bond.md#到底能不能结合怎么看)。

[回到主线：两种能量怎样改变测到 B 的概率？](01b-basis.md#七从能量回到时间) · [完整时间推导](04-time.md#初态一从-a-出发)
