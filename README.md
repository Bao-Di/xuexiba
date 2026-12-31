# 学习吧

**[第一章 · 从电子云到跳跃导电](#从哪里开始)** · **[第二章 · 从跳跃积分到能带](chapter-02/README.md)** · [BKBO 论文读图](06-bkbo.md)

**学习待办：** [BKBO 英文研讨会：8 小时准备 + 4 小时彩排](https://github.com/Bao-Di/xuexiba/issues/1) · [会后继续：从电子掺杂到超导与漫散射](https://github.com/Bao-Di/xuexiba/issues/2)

一个电子，两个原子核。两个核都在吸引它，为什么有的电子状态能让它们结合，有的却不能？再把两个原子换成一整排，电子如果只集中在其中一个附近，电流还过得去吗？

第一章从电子云讲到局域化和导电，用 BKBO 的漫散射图练习判断结构证据。第二章把相邻轨道的耦合写成一个数 t，算出能级分裂、占据概率和一维能带。学过高中物理和一点微积分就可以开始。

**复习：** [第一章十道口试题](review.md) · [第二章推导索引与八道口试题](chapter-02/review.md)

**两页笔记：** [从晶格畸变到布洛赫波（PDF）](chapter-02/distortion-to-bloch.pdf) · [LaTeX 源文件](chapter-02/distortion-to-bloch.tex)

## 从哪里开始

### 第一章：从电子云到跳跃导电

| 节 | 带着这个问题读 | 读完能解释的英文术语 |
|:---|:---|:---|
| [01 电子云与相位](01-wave.md) | 一个电子为什么能画成一片云？ | probability density, relative phase |
| [02 成键与反键](02-bond.md) | 用两个孤立轨道，怎么同时考虑两个核？ | LCAO, bonding, antibonding |
| [03 平均动能](03-energy.md) | 节面上密度为零，动能为什么仍可能更高？ | expectation value, kinetic energy |
| [04 局域化与物性](04-localization.md) | 电子越集中，能量就越低吗？光谱能测到什么？ | localization, FWHM, polaron |
| [04A 动能推导](04a-width-energy.md) | 电子云从 6 Å 缩到 3 Å，为什么动能变成四倍？ | normalization, kinetic energy |
| [05 导电与激活能](05-hopping.md) | 跳跃和能带导电有什么区别？怎样算能垒？ | hopping, band conduction, activation barrier |
| [06 论文读图](06-bkbo.md) | 氧原子移动了，能否断定电子局域化？ | diffuse scattering, structural correlations |

### 第二章：从跳跃积分到能带

**从最近的讨论继续：** [为什么要把重叠矩阵变成单位矩阵？](chapter-02/01b-overlap.md) 先用左右两格手算正交化，再看[为什么原来读到的是 x + yS，换基后却能直接读出 −t](chapter-02/01b-overlap.md#怎样读出跳跃积分)。想核对能级，读[怎样从波函数算出能量](chapter-02/01b-basis.md#五对应的能量究竟是怎么算出来的)。

[先看同一个耦合下的两种初态](chapter-02/README.md)。想知道 t 为什么既能给出能量差，又能决定时间尺度，可以先读 2.2 和 2.4。

| 节 | 带着这个问题读 | 读完能解释的英文术语 |
|:---|:---|:---|
| [2.1 轨道与投影](chapter-02/01-projection.md) | 重叠积分为零，跳跃积分为什么可以不为零？ | orthogonalization, hopping integral |
| [2.1A 选读：计算 t](chapter-02/01a-hydrogen.md) | 从两个氢 1s 轨道出发，能算回第一章的能级分裂吗？ | two-center integrals |
| [2.1B 对话复习：矩阵与换基](chapter-02/01b-basis.md) | 怎样从两个积分方程读出耦合，再算到 B 的占据概率？ | basis, matrix, occupation |
| [2.1C 选读：平均动能](chapter-02/01c-kinetic.md) | 为什么只看中点斜率不够？动能差等于两倍的 t 吗？ | kinetic energy, gradient |
| [2.2 两个位置](chapter-02/02-pair.md) | 为什么两个位置各占一半，能量却不一样？ | eigenstate, level splitting |
| [2.3 三个位置](chapter-02/03-three.md) | 为什么中间系数会是零？ | nonbonding orbital |
| [2.4 耦合与时间](chapter-02/04-time.md) | 耦合不变，电子的占据概率一定会振荡吗？ | time evolution, relative phase |
| [2.5 从 N 到能带](chapter-02/05-chain.md) | 为什么能级越来越密，带宽却有限？ | tight binding, dispersion, bandwidth |
| [2.5A 不同 k 的态为什么能相加](chapter-02/05a-bloch.md) | 每个 Bloch 态都均匀分布，怎样相加才能只留下 A？ | Bloch state, superposition, interference |

## 按问题复习

- **波矢与叠加：** [四个数和正负号从哪来](chapter-02/05a-bloch.md) · [相干叠加与随机抽取的区别](chapter-02/05a-bloch.md#两个-k-各占一半为什么不等于随机抽一个) · [用四个态还原 A 轨道](chapter-02/05a-bloch.md#五怎样只留下-a)
- **跳跃积分：** [t 是从 A 到 B 所需的时间吗？](chapter-02/review.md#t-是从-a-到-b-所需的时间吗) · [为什么这不是从成键态跳到反键态](chapter-02/review.md#从-a-到-b-是从成键态跳到反键态吗)
- **成键：** [为什么有加号和减号](02-bond.md#加号和减号是怎样出现的) → [重叠积分 S](02-bond.md#重叠积分-s) → [怎样比较能量](02-bond.md#到底能不能结合怎么看)
- **宽度和动能：** [动能积分从哪来](03-energy.md#为什么动能和波函数的变化有关) → [怎么量 L](04-localization.md#特征宽度-l-怎么量) → [一步步推导 1/L²](04a-width-energy.md) → [光谱能测到什么](04-localization.md#宽度和实际物性)
- **导电：** [局域和离域](04-localization.md#局域和离域究竟在比较什么) → [两个 hopping](05-hopping.md#两个-hopping-是一回事吗) → [实验激活能](05-hopping.md#实验里怎么得到激活能)
- **漫散射：** [电子云宽度和结构关联长度](04-localization.md#电子云和漫散射的宽度) → [BKBO 的两项实验能说明什么](06-bkbo.md#把证据连起来)

## 一分钟复习

| 你看到的量 | 它能回答什么 | 容易误读成什么 |
|:---|:---|:---|
| 电子云的浓淡 | 在哪一小块空间更容易测到电子 | 电子按怎样的轨迹运动 |
| 概率密度的半高全宽 | 在峰高一半处，分布横跨多远 | 电子无法越过的边界 |
| 同形缩放下的 1/L² 关系 | 宽度改变时，平均动能变为几倍 | 只看一张密度图就能算出动能 |
| 波函数的相对正负号 | 两部分在哪里增强或抵消 | 电子带正电还是负电 |
| 两种稳定状态的能量差 | 哪种状态在能量上更有利 | 从一种状态过渡到另一种有多快 |
| 路径上的能垒 | 在选定模型下，跳跃需要跨过多高的能量差 | 电子能带的带隙 |
| 结构关联长度 | 局部结构的关联能延伸多远 | 电子局域长度或超导相干长度 |

**两章里的“跳跃”有什么不同？** 第一章的[热激活跳跃](05-hopping.md)讨论经过晶格重排的转移路径，中间可能有能垒。第二章的[相干振荡](chapter-02/04-time.md)讨论孤立量子系统的相位演化，不需要假定电子每次都热激活。两者不能直接用同一个速率公式。

笔记用「教学算例」「模型计算」「论文观察」区分数字来源。各节末尾给出教材章节或论文图号，不把演示参数当成材料数据。距离常用 Å（ $`10^{-10}`$ m），能量常用 eV（电子伏特），1 eV = 1000 meV。
