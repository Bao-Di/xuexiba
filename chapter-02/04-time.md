[第二章目录](README.md) · 2.4 · [双站点的两个能量本征态](02-pair.md)

# 耦合和时间是什么关系？

**耦合可以是常数，变化的是量子态。** 若初始态本身就是能量本征态，连位置概率密度都可以不变。我们用同一个哈密顿量、两个不同的初态来回答这个问题。

先约定：一个电子，两个正交局域轨道 A、B，原子位置固定，系统与外界隔离。 $`t>0`$ 是跳跃参数，单位 eV； $`\tau`$ 是过去的时间，单位可以取 fs。希腊字母 $`\tau`$ 读作 tau。不要把两者当成同一个变量。

## 一、定态方程不告诉我们初态是什么

```math
\hat H_2\psi=E\psi,\qquad
i\hbar\frac{\partial\Psi}{\partial\tau}=\hat H_2\Psi.
```

左边是定态方程，找出允许的本征能量 E 及本征态 $`\psi`$ 。右边是含时方程，给出从指定初始态出发的演化规律。 $`i^2=-1`$ ， $`\hbar`$ 是约化普朗克常数。大写 $`\Psi`$ 表示随时间演化的完整状态。两式用的是同一个双轨道哈密顿量。

我们把含时方程作为量子力学的基本规律。它不是从定态方程直接推出来的。反过来，当哈密顿量不随时间变化时，代入下列形式可以连接两者：

```math
\begin{aligned}
\Psi(\tau)&=f(\tau)\psi,\\
i\hbar\frac{df}{d\tau}\psi&=f(\tau)\hat H_2\psi=f(\tau)E\psi,\\
\frac{df}{d\tau}&=-\frac{iE}{\hbar}f,\qquad
f(\tau)=e^{-iE\tau/\hbar}.
\end{aligned}
```

$`\psi`$ 是某一个固定的本征态， $`f(0)=1`$ 。中间一行用到算符不作用在时间因子上。最后一行用 $`1/i=-i`$ ，指数函数求导会把指数里乘在时间前面的常数带下来，可以直接代回验证。这个方法给出单个本征态的演化，任意组合则要让每个本征态分别演化。

## 二、耦合进入的是振幅变化率

把任意态在两个固定轨道上展开：

```math
\Psi(\tau)=c_A(\tau)\phi_A+c_B(\tau)\phi_B.
```

$`c_A,c_B`$ 是随时间变化的复数振幅。只有系数依赖时间，所以左边的时间导数只作用于它们。右边用 [2.1 的基函数展开](01-projection.md#四为什么要写成矩阵)：

```math
\begin{aligned}
i\hbar\,\partial_\tau\Psi
&=i\hbar\dot c_A\phi_A+i\hbar\dot c_B\phi_B,\\
\hat H_2\Psi
&=(\varepsilon_Ac_A-tc_B)\phi_A
+(\varepsilon_Bc_B-tc_A)\phi_B .
\end{aligned}
```

系数上方的点表示对时间求导。 $`\varepsilon_A,\varepsilon_B`$ 是两个原位能量。把等式两边同一基函数的系数逐一对上：

```math
\boxed{\begin{aligned}
i\hbar\dot c_A&=\varepsilon_Ac_A-tc_B,\\
i\hbar\dot c_B&=\varepsilon_Bc_B-tc_A.
\end{aligned}}
```

先读第一行：A 的振幅怎么变，不仅取决于 A，也取决于 B。B 对这条方程的贡献是 $`-tc_B`$ 。这就是「哈密顿量把 B 耦合到 A」的动力学含义。若 t 为零，每个轨道只积累自己的相位，两个占据概率都保持不变。

### 刚开始只在 B，多久能在 A 测到电子

设 $`c_A(0)=0`$ ， $`c_B(0)=1`$ 。初始导数为：

```math
\dot c_A(0)=\frac{-t}{i\hbar}=\frac{it}{\hbar},
\qquad
\dot c_B(0)=\frac{\varepsilon_B}{i\hbar}=-\frac{i\varepsilon_B}{\hbar}.
```

$`t/\hbar`$ 的单位是时间的倒数，它给出初始 A **振幅**变化率的大小。还没有得到概率。

经过极短时间 $`\Delta\tau`$ ，用「新值约等于旧值加上初始斜率乘时间」：

```math
\begin{aligned}
c_A(\Delta\tau)&\approx 0+\frac{it}{\hbar}\Delta\tau,\\
c_B(\Delta\tau)&\approx 1-\frac{i\varepsilon_B}{\hbar}\Delta\tau,\\
P_A(\Delta\tau)&=|c_A(\Delta\tau)|^2
\approx\frac{t^2(\Delta\tau)^2}{\hbar^2}.
\end{aligned}
```

$`P_A`$ 是测到 A 轨道的概率。最后一行只取 A 概率的最低非零项。振幅从零开始按时间的一次方增长，概率最开始按二次方增长。**概率在出发那一刻的斜率恰好为零。** 不能把 $`t/\hbar`$ 直接当成每秒转移的概率。

<details>
<summary>为什么不能把上面 B 的一阶近似也直接平方，得到大于 1 的概率？</summary>

B 的振幅起点是 1。平方时，被略去的二阶振幅会与 1 相乘，正好也贡献一个二阶项。若要用 B 自己的振幅算到二阶，就必须先把振幅也算到二阶。A 的起点为 0，才可以从一阶振幅得到概率的最低非零项。下面的精确解满足概率和始终为 1。

</details>

## 初态一从 A 出发

下面取 $`\varepsilon_A=\varepsilon_B=\varepsilon`$ 。为对照目录中的表，起点改成 A。左右等价，所以从 B 出发只要把 A、B 的标签对换。我们现在不再做短时间近似。

### 第一步：把局域态改写成两个能量本征态

```math
\psi_+=\frac{\phi_A+\phi_B}{\sqrt2},\qquad
\psi_-=\frac{\phi_A-\phi_B}{\sqrt2}.
```

$`\psi_+`$ 对应低能级 $`E_+=\varepsilon-t`$ ， $`\psi_-`$ 对应高能级 $`E_-=\varepsilon+t`$ 。两式相加消去 B，相减消去 A：

```math
\phi_A=\frac{\psi_++\psi_-}{\sqrt2},\qquad
\phi_B=\frac{\psi_+-\psi_-}{\sqrt2}.
```

最开始只占据 A，其实是两个不同能量本征态的等幅叠加。这是理解后面振荡的关键。

### 第二步：让两个本征态分别演化

```math
\Psi(\tau)=\frac{1}{\sqrt2}
\left(e^{-iE_+\tau/\hbar}\psi_+
+e^{-iE_-\tau/\hbar}\psi_-\right).
```

两个指数是各自的时间相位。因为两个能量不同，它们的相位差会随时间改变。虽然两个本征态各自的权重没变，它们重新叠加时却会有不同的干涉。

### 第三步：换回 A、B，收集同类项

```math
\begin{aligned}
\Psi(\tau)
&=\tfrac12 e^{-iE_+\tau/\hbar}(\phi_A+\phi_B)
+\tfrac12 e^{-iE_-\tau/\hbar}(\phi_A-\phi_B),\\
c_A(\tau)&=\tfrac12(e^{-iE_+\tau/\hbar}+e^{-iE_-\tau/\hbar}),\\
c_B(\tau)&=\tfrac12(e^{-iE_+\tau/\hbar}-e^{-iE_-\tau/\hbar}).
\end{aligned}
```

第一行的 1/2 来自两个 $`1/\sqrt2`$ 相乘。A 取两项之和，B 取两项之差。把两种能量代入并提出共同相位，记 $`\theta=t\tau/\hbar`$ ：

```math
\begin{aligned}
c_A(\tau)&=e^{-i\varepsilon\tau/\hbar}\frac{e^{i\theta}+e^{-i\theta}}2
=e^{-i\varepsilon\tau/\hbar}\cos\theta,\\
c_B(\tau)&=e^{-i\varepsilon\tau/\hbar}\frac{e^{i\theta}-e^{-i\theta}}2
=i e^{-i\varepsilon\tau/\hbar}\sin\theta .
\end{aligned}
```

$`\theta`$ 是无量纲的角度。最后一步来自欧拉公式 $`e^{\pm i\theta}=\cos\theta\pm i\sin\theta`$ ：相加留下余弦，相减留下两倍的 i 乘正弦。

### 第四步：振幅取模平方

```math
\boxed{
P_A(\tau)=\cos^2\!\left(\frac{t\tau}{\hbar}\right),
\qquad P_B(\tau)=\sin^2\!\left(\frac{t\tau}{\hbar}\right)
}
```

共同相位和 i 的模都是 1，因此从概率中消失。 $`P_A+P_B=1`$ ，每个时刻都守恒。时间很短时 $`\sin\theta\approx\theta`$ ，又得到前面的二次方近似。若 t 为零，从 A 出发就始终留在 A。

## 初态二从成键态出发

现在保持所有参数不变，只把起点换成 $`\psi_+`$ 。这一次只有一个能量：

```math
\begin{aligned}
\Psi(\tau)&=e^{-iE_+\tau/\hbar}\frac{\phi_A+\phi_B}{\sqrt2},\\
P_A(\tau)&=P_B(\tau)=
\left|\frac{e^{-iE_+\tau/\hbar}}{\sqrt2}\right|^2=\frac12 .
\end{aligned}
```

两个轨道系数始终乘同一个相位，所以它们的相对相位不变，位置概率密度也不变。这个电子处于一个分布在两处的定态。不能把它解释成沿某条轨迹极快地跑来跑去。

**两行 50% 也不一定是同一种状态。** 从 A 出发，第一次各占一半时，去掉共同相位，状态是 $`(\phi_A+i\phi_B)/\sqrt2`$ 。成键态是 $`(\phi_A+\phi_B)/\sqrt2`$ 。差别就在那个 i。再等一会儿，前者继续向 B 转移，后者仍然各半。

## 五、把能级差换成飞秒

从 A 出发，B 第一次达到 100% 时，正弦的自变量等于 $`\pi/2`$ 。回到 A 的占据概率为 100% 时，自变量第一次达到 π：

```math
\tau_*=\frac{\pi\hbar}{2t}=\frac{\pi\hbar}{\Delta E},
\qquad T_P=\frac{\pi\hbar}{t}=\frac{2\pi\hbar}{\Delta E}.
```

$`\tau_*`$ 是首次完全转移时间， $`T_P`$ 是**概率**振荡周期。 $`\Delta E=2t`$ 是两个能级的间距。正弦本身的周期是 2π，平方后的周期是 π。**同一个能级分裂，也决定两个本征态积累相对相位的快慢。**

取 $`\hbar\approx0.658212`$ eV·fs， $`t=1`$ eV， $`\tau_*=\pi\times0.658212/2\approx1.034`$ fs。把各个时刻代入上面的概率公式：

| 时刻 | 时间（fs） | 从 A 出发测到 A | 从 A 出发测到 B | 从成键态出发测到 B |
|:---|---:|---:|---:|---:|
| 起点 | 0 | 100% | 0% | 50% |
| 四分之一周期 | 0.517 | 50% | 50% | 50% |
| 半周期 | 1.034 | 0% | 100% | 50% |
| 四分之三周期 | 1.551 | 50% | 50% | 50% |
| 一个周期 | 2.068 | 100% | 0% | 50% |

每一列表示相同制备、分别等待不同时间再测量的统计结果，不是对单个电子连续观测得到的轨迹。将 t 加倍，两个能级的间距加倍，第一种初态的振荡周期减半，第二种初态的两边概率仍然各半。

## 选读：如果两处原位能量不同

沿用 [2.2 的平均能量和半差](02-pair.md#五如果-a-和-b-不等价呢)。把共同能量移出，剩余矩阵叫 M：

```math
H_2=\bar\varepsilon I+M,\qquad
M=\begin{pmatrix}\delta&-t\\-t&-\delta\end{pmatrix},
\qquad M^2=(t^2+\delta^2)I.
```

$`I`$ 是单位矩阵， $`\delta=(\varepsilon_A-\varepsilon_B)/2`$ ， $`\bar\varepsilon`$ 是两者平均。直接乘一次 M，非对角项 $`-\delta t+t\delta`$ 抵消。记 $`D=\sqrt{t^2+\delta^2}>0`$ ，单位是能量。

写 $`c=e^{-i\bar\varepsilon\tau/\hbar}v`$ ，其中 c 是 A、B 两个系数组成的列。求导时共同相位带来的项刚好抵消共同能量，所以：

```math
i\hbar\dot v=Mv,\qquad
-\hbar^2\ddot v=M^2v=D^2v.
```

第二式是再求一次时间导数并代回第一式，双点表示二阶导数。B 分量满足简谐振动形式的方程。从 A 出发， $`v_B(0)=0`$ ， $`\dot v_B(0)=it/\hbar`$ 。令解为正弦与余弦的组合，初值使余弦项为零，初始导数决定正弦系数为 $`it/D`$ ：

```math
v_B(\tau)=i\frac{t}{D}\sin\frac{D\tau}{\hbar},
\qquad P_B(\tau)=\frac{t^2}{t^2+\delta^2}
\sin^2\frac{D\tau}{\hbar}.
```

公共相位不影响概率。若 $`\delta=t`$ ，最高只到 50%；若 $`\delta=0`$ ，回到前面的等价双站点。**耦合存在，不保证能完全转移。**

## 和导电有什么区别

封闭双站点中，从 A 转移到 B 再返回，一个周期净转移为零。实际直流导电需要研究许多电子、可占据的态以及外场下的净电荷输运。相干振荡也不同于[由热激活控制的随机跳跃](../05-hopping.md)。不能拿本节的周期倒数冒充材料的热激活跳跃速率。

**一句英文：** A constant coupling can produce oscillations, but an energy eigenstate has stationary occupation probabilities.

**核对出处：** [Feynman 第三卷第 8 章，式 8.35 至 8.39](https://www.feynmanlectures.caltech.edu/III_08.html) 给出振幅的演化方程，[第 9 章，式 9.1 至 9.9](https://www.feynmanlectures.caltech.edu/III_09.html) 讨论二态系统的定态组合。这里把耦合记作 t、时间记作 τ；短时展开、飞秒表和不等价位置的消元按本章模型计算。

[下一讲：从三个位置到一条长链](05-chain.md)
