---
title: 一维弦振动：微分方程、通解、边界条件、色散与驻波
aliases:
  - 弦振动
  - 一维波动方程
tags:
  - 波动方程
  - 色散
  - 驻波
  - 有限差分
created: 2026-12-22
category: physics
date: 2026-12-22
toy: ../../toys/physics/2026-12-22-string-vibration.html
source: https://chat.deepseek.com/share/wun3h9soozmpkrph6a
---

# 一维弦振动：微分方程、通解、边界条件、色散与驻波

> [!note] 关联 Toy
> 交互模拟页面：[Toy 01 一维弦振动](../../toys/physics/2026-12-22-string-vibration.html)。可切换本征模、折线、波包初值，调节波速 $c$、地基特征频率 $\omega_0$、阻尼率 $\gamma$ 与 CFL 数，同步观察模态谱和色散关系。

## 问题起点

均匀弦长 $L=1\ \mathrm{m}$，两端固定 $y=0$，张力 $T$ 与 foundation modulus $\kappa$ 给定。仿真把弦离散为 $n=10000$ 段，随机取少量节点指定位移、其余点线性插值作为初值，初始速度取零。计算中出现三个现象：显式格式报 CFL 不满足；波形保持折线、尖峰与平台，没有形成书上那种光滑余弦；相速度公式写成 $v_p=\omega/k$ 后，波数 $k$ 与代码里的 foundation modulus $k$ 重名。

下面按微分方程、通解、边界条件、色散、驻波的顺序把这条链条补齐，并给出折线初值的频域解释。

## 1. 微分方程

均匀柔顺弦平衡时沿 $x$ 轴拉直，张力 $T$，线密度 $\rho$。小振幅横振动下，微元 $dx$ 两端张力的横向合力为 $T y_{xx}\,dx$，微元质量为 $\rho\,dx$。由牛顿第二定律：

$$
\rho\,dx \cdot y_{tt} = T y_{xx}\,dx \quad \Rightarrow \quad y_{tt} = c^2 y_{xx},\qquad c=\sqrt{\frac{T}{\rho}}
$$

若弦置于弹性地基上，每单位长度再受恢复力 $-\kappa y$，并计入线性阻尼 $-\gamma\rho y_t$，方程扩展为：

$$
y_{tt} + \gamma y_t = c^2 y_{xx} - \omega_0^2 y,\qquad \omega_0^2 = \frac{\kappa}{\rho}
$$

| 符号     | 物理量与单位             | 作用                                                  |
| -------- | ------------------------ | ----------------------------------------------------- |
| $T$      | 张力，N                  | 提供横向恢复力，决定波速                              |
| $\rho$   | 线密度，kg/m             | 决定惯性，$c=\sqrt{T/\rho}$                           |
| $\kappa$ | foundation modulus，N/m² | 每单位长度恢复力 $-\kappa y$；$\kappa=0$ 退化为理想弦 |
| $\gamma$ | 阻尼率，s⁻¹              | 耗散能量，衰减振幅                                    |
| $k$      | 波数，rad/m              | $k=2\pi/\lambda$，描述空间相位密度                    |

## 2. 通解与波数 k

理想弦取 $\kappa=0,\ \gamma=0$，达朗贝尔通解为两个任意形状的行波之和：

$$
y(x,t) = f(x-ct) + g(x+ct)
$$

$f$ 以速度 $c$ 向右平移，$g$ 以速度 $c$ 向左平移，形状保持不变。取单色分量 $y=A\cos(kx-\omega t+\varphi)$ 代入方程，得到色散关系：

$$
\omega^2 = c^2 k^2,\qquad \omega = ck,\qquad k=\frac{2\pi}{\lambda},\qquad \omega = 2\pi f
$$

**波数 $k$** 是单位长度内的相位弧度数：$k=2\pi/\lambda$，波长越短，$k$ 越大。频率 $f$ 描述时间上的振荡快慢，$k$ 描述空间上的振荡快慢，两者通过 $\omega=ck$ 耦合。

> [!tip] 频率影响波长；无色散判据看相速度
> 理想弦上 $\lambda=c/f$：提高频率，波长按同一比例缩短。色散判据看相速度 $v_p=\omega/k$ 是否随频率改变。这里 $\omega/k=c$ 恒定，"频率改变 $\lambda$"与"速度依赖频率"是两件独立的事。

## 3. 边界条件与本征模

两端固定给出 Dirichlet 边界条件 $y(0,t)=y(L,t)=0$。令 $y=X(x)T(t)$ 分离变量，空间方程 $X''+k^2X=0$ 与两端为零共同筛出离散波数：

$$
k_n = \frac{n\pi}{L},\qquad X_n(x)=\sin\!\left(\frac{n\pi x}{L}\right),\qquad n = 1, 2, 3, \dots
$$

对应的固有频率由色散关系给出。理想弦上 $\omega_n=ck_n$，$f_n=nc/(2L)$，各阶成整数倍；加入地基项后 $\omega_n=\sqrt{c^2 k_n^2+\omega_0^2}$，整数倍关系被破坏。

任意满足边界条件的初始位移 $y(x,0)$ 与初速度 $y_t(x,0)$ 展开为正弦级数：

$$
y(x,t) = \sum_{n=1}^{\infty} \left[ A_n\cos(\omega_n t) + B_n\sin(\omega_n t) \right] \sin\!\left(\frac{n\pi x}{L}\right)
$$

其中，

$$
A_n = \frac{2}{L}\int_0^L y(x,0)\sin(k_n x)\,dx,\qquad B_n = \frac{2}{L\omega_n}\int_0^L y_t(x,0)\sin(k_n x)\,dx
$$

原模拟取 $y_t(x,0)=0$，故全部 $B_n=0$，所有模态从最大位移同时起振。

## 4. 色散

**色散**指相速度 $v_p=\omega/k$ 随频率（或波数）变化，使不同波长的分量以不同速度传播，叠加出的波形在行进中散开。波包包络的传播速度为群速度 $v_g=d\omega/dk$。

| 系统       | 色散关系                     | 相速度 / 群速度                                    | 结论                        |
| ---------- | ---------------------------- | -------------------------------------------------- | --------------------------- |
| 理想弦     | $\omega=ck$                  | $v_p=v_g=c$                                        | 无色散，波形整体平移        |
| 带地基的弦 | $\omega^2=c^2k^2+\omega_0^2$ | $v_p=\sqrt{c^2+\omega_0^2/k^2}$，$v_g=c^2k/\omega$ | 有色散，$v_g<v_p$，波包展宽 |
| 弯曲振动梁 | $\omega\propto k^2$          | $v_p\propto k$，$v_g=v_p/2$                        | 强色散                      |

地基项 $-\omega_0^2 y$ 是保守恢复力，不耗散能量，它改变频率与波数之间的映射。$\omega_0$ 较小时频移弱；把 $\omega_0$ 调大，可在 Toy 中看到高斯波包逐渐展开。

### 数值色散与 CFL 条件

显式 leapfrog 离散把时空导数换成中心差分，稳定性要求 $r=c\Delta t/\Delta x\le 1$。离散色散关系为：

$$
\sin\!\left(\frac{\omega\Delta t}{2}\right) = r \cdot \sin\!\left(\frac{k\Delta x}{2}\right)
$$

$r<1$ 时，离散波速依赖波数，产生数值色散。$r=1$ 时上式化为 $\omega\Delta t=k\Delta x$，数值格式在网格可达到的波数范围内精确无色散，波形按格逐点硬传播。

原对话取 $L=1\ \mathrm{m},\ n=10000,\ \Delta x=10^{-4}\ \mathrm{m},\ \Delta t=10^{-4}\ \mathrm{s},\ c=100\ \mathrm{m/s}$，得到 $r=100$，显式格式必然发散。由 $c=\sqrt{T/\rho}\le\Delta x/\Delta t$ 反推 $\rho\ge T(\Delta t/\Delta x)^2$，取 $\rho=1.01\,\rho_{\min}$ 后 $r\approx0.995$，计算才稳定。

## 5. 驻波

两列等幅、反向传播的行波叠加，利用和差化积：

$$
A\sin(kx-\omega t) + A\sin(kx+\omega t) = 2A\sin(kx)\cos(\omega t)
$$

空间包络 $2A\sin(kx)$ 固定不动，时间因子 $\cos(\omega t)$ 让各点同频振动，形成驻波。**节点**满足 $\sin(kx)=0$，**腹点**满足 $|\sin(kx)|=1$。固定端本身必须是节点，于是要求 $kL=n\pi$，回到第 3 节的离散本征波数。

基模 $n=1$ 的位移为 $y=A\sin(\pi x/L)\cos(\omega_1 t)$：空间形状是正弦，时间变化是余弦。书上画的"余弦波"通常指单一本征模的时间振荡，前提是初始位移恰好取成本征函数。

## 6. 折线初值为何没有形成光滑余弦

把上面几节合起来，逐条对应原模拟的现象：

1. **初值含大量高频**。随机取 2 个点做线性插值得到分段折线，折点处斜率跳变，二阶导数含奇性；其正弦级数系数按 $\mathcal{O}(1/n^2)$ 缓慢衰减，高频模态幅值不可忽略。Toy 中的模态谱可直接对比单模与折线的 $A_n$ 分布。
2. **理想弦无色散**。所有频率分量同速 $c$ 传播，折角不会因传播而变圆，只在两端反射后原样往复。
3. **CFL ≈ 0.995 时数值色散极弱**。格式接近 $r=1$ 的无色散极限，尖角按格硬传播。
4. **地基项改变色散，阻尼才耗散**。$\kappa$ 项让不同波长速度分离，不消耗能量；要让折线的高频成分衰减，需要阻尼项 $-\gamma y_t$。高频通常衰减更快，长时间后可看到低阶模态占优的外观。
5. **教科书余弦来自本征模初值**。把初值设为 $A\sin(n\pi x/L)$，模态谱只有一根非零柱，自然得到干净的驻波。

> [!example] 观察顺序
>
> 1. 选「基模 sin(πx/L)」看单一驻波与节点位置。
> 2. 换「折线」看模态谱展开与尖角往复。
> 3. 选「高斯波包」，把 $\omega_0$ 从 0 调至 $6\ \mathrm{rad/s}$，对比无色散平移与有色散展宽。
> 4. 加 $\gamma\approx0.6\ \mathrm{s^{-1}}$ 观察高频衰减。
> 5. 把 CFL 从 0.90 调到 1.00，观察数值色散趋近于零。

## 7. Toy 参数与校验口径

Toy 默认参数：$L=1\ \mathrm{m}$、$T=1000\ \mathrm{N}$、$N=240$ 段、$c=1.00\ \mathrm{m/s}$、$r=0.90$。对应 $\rho=1000\ \mathrm{kg/m}$、$\Delta t=3.75\ \mathrm{ms}$、$f_1=0.500\ \mathrm{Hz}$、$v_p(k_1)=v_g(k_1)=1.000\ \mathrm{m/s}$。

取基模初值 $A=0.32$，在 400 步内与解析解 $A\cos(\pi t)$ 对比，最大绝对误差 $1.88\times10^{-3}$，相对误差 $0.59\%$，与 leapfrog 的二阶时间离散误差一致。

本文公式、参数与符号口径与 [Toy 01](../../toys/physics/2026-12-22-string-vibration.html) 保持同步。

---

## 附录：色散原理与模拟

### $\omega_0$ 怎么冒出来

它来自**在理想弦方程里额外加的一项物理假设**：弦不只是在真空中靠张力绷紧，而是每一点还连着某种弹性地基（像弦铺在弹性膜上，或每个质量块下面有弹簧）。

理想弦：

$$
y_{tt}=c^2 y_{xx}
$$

加弹性地基后，单位长度多一个恢复力 $-\kappa y$（$\kappa$ 是 foundation modulus，N/m²），牛顿第二定律变成：

$$
\rho y_{tt}=T y_{xx}-\kappa y
$$

两边除以 $\rho$：

$$
y_{tt}=c^2 y_{xx}-\frac{\kappa}{\rho}y
$$

定义

$$
\omega_0^2=\frac{\kappa}{\rho}
$$

就得到

$$
y*{tt}=c^2 y\_{xx}-\omega_0^2 y
$$

所以 $\omega_0$ 不是从理想弦方程里“推导”出来的，而是**引入地基项 $\kappa$ 后自然出现的特征频率**，单位 rad/s。$\kappa=0$ 时 $\omega_0=0$，退回理想弦。

---

### 物理上的联系

对单色波 $y=A\cos(kx-\omega t)$ 代入：

$$
-\omega^2 = -c^2 k^2-\omega_0^2
$$

$$
\omega^2=c^2 k^2+\omega_0^2
$$

所以：

- **每个空间模式 $k$ 的频率被抬高**：$\omega=\sqrt{c^2k^2+\omega_0^2}$
- **相速度** $v_p=\omega/k=\sqrt{c^2+\omega_0^2/k^2}$，随 $k$ 变 → **有色散**
- **群速度** $v_g=d\omega/dk=c^2k/\omega<c$，波包比理想弦慢，且会展宽
- $\omega_0$ 是**截止频率**：$\omega<\omega_0$ 的扰动不能传播，只能指数衰减（倏逝）
- 它是**保守恢复力**，不耗散能量；要衰减振幅得另加阻尼 $\gamma$

直观：地基像把弦“拽回原位”的弹簧，短波（大 $k$）张力主导，接近理想弦；长波（小 $k$）地基主导，频率被 $\omega_0$ 托底，速度变慢。

---

### 程序模拟的影响

离散格式多一项：

```python
y_next[1:n] = (2*y_curr[1:n] - y_prev[1:n]
               + r2*(y_curr[2:n+1] - 2*y_curr[1:n] + y_curr[0:n-1])
               - (omega0**2)*dt**2 * y_curr[1:n])
```

其中

```python
omega0 = np.sqrt(kappa / rho)   # 或直接给 omega0
```

具体影响：

1. **每步多减 $\omega_0^2 \Delta t^2 y_i$**：把位移往零拉，等效于每个节点挂了一个小弹簧。
2. **稳定性更严**：总恢复力变大，CFL 条件变成
   $$
   c^2\left(\frac{\Delta t}{\Delta x}\right)^2+\frac{\omega_0^2\Delta t^2}{4}\le 1
   $$
   所以 $\omega_0$ 太大时即使 $r<1$ 也可能发散，需要减小 $\Delta t$。
3. **频率谱整体上移**：本征频率从 $\omega_n=ck_n$ 变成 $\omega_n=\sqrt{c^2k_n^2+\omega_0^2}$，各阶不再成整数倍。
4. **波形演化**：折线初值的高频分量（大 $k$）受 $\omega_0$ 影响小，低频分量被抬高、变慢，长时间后低频成分相对被“拖住”，波包展宽；但**不会自动变光滑**，因为 $\omega_0$ 不耗散能量，要光滑还得加阻尼 $\gamma$。
5. **$\omega_0=0$ 时**：这一项消失，程序退回你原来的理想弦模拟。

一句话：$\omega_0$ 是地基弹簧给弦加的“本地恢复频率”，在离散里就是每步多减一项 $\omega_0^2\Delta t^2 y$，它改色散、抬频率、加稳定性约束，但不衰减振幅。
